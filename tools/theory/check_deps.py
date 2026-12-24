#!/usr/bin/env python3
"""定理の依存の台帳（docs/theory/deps.yaml）の検査と図の生成（研究 #685、課題 10）。

    python tools/theory/check_deps.py                 # 検査（落ちれば終了の値 1）
    python tools/theory/check_deps.py --graph         # docs/theory/deps.md を作り直す
    python tools/theory/check_deps.py --stamp ID ...  # 名指した項の指紋を、今のノートの塊で書き直す（読み直した後だけ）
    python tools/theory/check_deps.py --impact ID     # ID に（間接も）依る項
    python tools/theory/check_deps.py --lists         # 根に届かない定理と、1 人・未証明の物に依る定理（落とさない一覧）

台帳は索引で、正本はノート。食い違えばノートが正しい。この道具は**台帳の中の辻褄**と
「指した塊が替わっていない事」だけを見る。**台帳に書かれていない仮定・例外・撤回は見つけない。**

水準（level）：lean / paper2（2 人以上の紙）/ paper1（1 人）/ num（計算機による値）/ assumed（仮定）/
open（未証明）/ def（定義・方式）。一列に並ぶ物ではないので、落とすのは 2 つだけ
（uses だけを見る。needs＝仮定は見ない）：
paper2 が paper1・open に（間接も）依る／lean が lean・def でない物に依る。
"""

from __future__ import annotations

import argparse
import hashlib
import re
import sys
from pathlib import Path

import yaml

ROOT = Path(__file__).resolve().parents[2]
REGISTRY = "docs/theory/deps.yaml"
GRAPH = "docs/theory/deps.md"

KINDS = ("theorem", "hypothesis", "definition")
LEVELS = ("lean", "paper2", "paper1", "num", "assumed", "open", "def")
STATES = ("active", "narrowed", "withdrawn")
AXES = {
    "viscosity": ("equal", "differ"),     # 2 相の粘性が同じ／違う
    "step": ("h2", "wide"),               # τ ≍ h²／広い刻み
    "time": ("finite", "long"),           # 有限の時間／長い時間
    "interface": ("moving", "static"),    # 動く界面／止まった界面
    "residual": ("zero", "present"),      # 反復・丸めの残差が 0 の時だけ／在っても成る
}
GENERAL = "一般の文"                              # 名にこの句が在る定理は、方式や問題に依らない文
FREE_TARGETS = ("induction", "construction")   # 帰納から／作りから
ID_RE = re.compile(r"^(?:T|H|C|D|P|X)\d*[A-Za-z]*\.[A-Za-z0-9_.']+$")


def load(root=ROOT):
    with open(Path(root) / REGISTRY, encoding="utf-8") as f:
        return yaml.safe_load(f)


def block(root, note_path, start):
    """start を含む行（ちょうど 1 行）から、次の空の行の手前まで。"""
    lines = (Path(root) / note_path).read_text(encoding="utf-8").split("\n")
    hits = [i for i, line in enumerate(lines) if start in line]
    if len(hits) != 1:
        raise LookupError("始まりの文字列が %d 行に在る（1 行だけの時に使える）：%s" % (len(hits), start))
    out = []
    for line in lines[hits[0]:]:
        if not line.strip():
            break
        out.append(line.rstrip())
    return "\n".join(out)


def fingerprint(text):
    return hashlib.sha256(text.encode("utf-8")).hexdigest()[:16]


def _scope(item):
    return item.get("scope") or {}


def _uses(item):
    return item.get("uses") or []


def _needs(item):
    return item.get("needs") or []


def _refs(item):
    """この項が指す ID（uses・needs・meets の中の ID）。"""
    out = [u.get("id") for u in _uses(item)] + list(_needs(item))
    for u in _uses(item):
        out += [v for v in (u.get("meets") or {}).values() if isinstance(v, str) and ID_RE.match(v)]
    return out


def closure(items, start, key):
    """start から key(item) をたどって届く ID の集合（start は含まない）。"""
    seen, stack = set(), [start]
    while stack:
        for ref in key(items[stack.pop()]):
            if ref in items and ref not in seen:
                seen.add(ref)
                stack.append(ref)
    return seen


def dependents(items, target):
    return sorted(i for i in items if target in closure(items, i, _refs))


def find_cycle(items):
    color, path = {}, []

    def visit(node):
        color[node] = 1
        path.append(node)
        for ref in _refs(items[node]):
            if ref not in items:
                continue
            if color.get(ref) == 1:
                return path[path.index(ref):] + [ref]
            if ref not in color:
                found = visit(ref)
                if found:
                    return found
        path.pop()
        color[node] = 2
        return None

    for node in items:
        if node not in color:
            found = visit(node)
            if found:
                return found
    return None


def check(registry, root=ROOT, hashes=True):
    """誤りの一覧 [(符号, ID, 文)]。符号 E1〜E8 は指示の検査の番号、SC は範囲の札、SH は形。"""
    errors = []
    add = lambda code, ident, msg: errors.append((code, ident, msg))
    notes = registry.get("notes") or {}
    rows = registry.get("items") or []
    items = {}
    for row in rows:
        ident = row.get("id")
        if not ident or not ID_RE.match(ident):
            add("SH", str(ident), "ID の形が違う")
            continue
        if ident in items:
            add("SH", ident, "同じ ID が 2 つ在る")
        items[ident] = row
    for ident, row in items.items():
        for field, allowed in (("kind", KINDS), ("level", LEVELS), ("state", STATES)):
            if row.get(field) not in allowed:
                add("SH", ident, "%s が許す語でない：%r" % (field, row.get(field)))
        for axis, value in _scope(row).items():
            if axis not in AXES or value not in AXES[axis]:
                add("SH", ident, "scope の札が許す物でない：%s=%s" % (axis, value))
        if not row.get("at") and not row.get("post"):
            add("SH", ident, "原文の場所（at か post）が無い")
        # E1
        for ref in _refs(row):
            if ref not in items:
                add("E1", ident, "無い ID を指す：%s" % ref)
    # E2
    cycle = find_cycle(items)
    if cycle:
        add("E2", cycle[0], "循環：%s" % " → ".join(cycle))
    for ident, row in items.items():
        for use in _uses(row):
            dep = items.get(use.get("id"))
            if dep is None:
                continue
            meets = use.get("meets") or {}
            # E3・E4：引いた定理の仮定と例外の行き先
            for code, field, word in (("E3", "hyps", "仮定"), ("E4", "exceptions", "例外")):
                for key in (dep.get(field) or {}):
                    value = meets.get(key)
                    if not (isinstance(value, str) and value.strip()):
                        add(code, ident, "引いた %s の%s %s の行き先が無い" % (use["id"], word, key))
            known = set(dep.get("hyps") or {}) | set(dep.get("exceptions") or {})
            for key in meets:
                if key not in known and not key.startswith("scope."):
                    add("SH", ident, "meets の鍵 %s は %s の仮定・例外に無い" % (key, use["id"]))
            # 範囲の札：狭い定理を、行き先なしで引かない
            for axis, value in _scope(dep).items():
                if (axis, value) == ("residual", "present"):   # 在っても成る文は、引く側を狭めない
                    continue
                if _scope(row).get(axis) != value and not str(meets.get("scope." + axis, "")).strip():
                    add("SC", ident, "%s は %s=%s の時だけ。引く側（%s）に、その条件の行き先が無い"
                        % (use["id"], axis, value, _scope(row).get(axis, "限りなし")))
            # 残差つきの定理が引く項は、残差の札か行き先が要る（zero の札は、上の行が落とす）
            if (_scope(row).get("residual") == "present" and "residual" not in _scope(dep)
                    and not str(meets.get("scope.residual", "")).strip()):
                add("SC", ident, "引く側は残差つき。%s に残差の札も、その条件の行き先も無い" % use["id"])
    if cycle:
        return errors          # 閉路が在ると、下の「たどる」検査は読めない
    # E5・E8
    used = lambda row: [u.get("id") for u in _uses(row)]
    for ident, row in items.items():
        if row.get("state") == "withdrawn":
            continue
        for ref in sorted(closure(items, ident, _refs)):
            if items[ref].get("state") == "withdrawn":
                add("E5", ident, "取り下げた物に依る：%s" % ref)
        below = sorted(closure(items, ident, used))
        if row.get("level") == "paper2":
            bad = [d for d in below if items[d].get("level") in ("paper1", "open")]
            if bad:
                add("E8", ident, "paper2 と書いた定理が、1 人・未証明の物に依る：%s" % "、".join(bad))
        if row.get("level") == "lean":
            bad = [d for d in below if items[d].get("level") not in ("lean", "def")]
            if bad:
                add("E8", ident, "lean と書いた定理が、Lean の外の物に依る：%s" % "、".join(bad))
    # E6
    if hashes:
        changed = []
        for ident, row in items.items():
            for spot in row.get("at") or []:
                try:
                    now = fingerprint(block(root, notes[spot["note"]], spot["start"]))
                except (KeyError, LookupError, OSError) as e:
                    add("E6", ident, "原文の塊が読めない：%s" % e)
                    continue
                if now != spot.get("sha"):
                    changed.append(ident)
                    add("E6", ident, "原文の塊が替わった（note %s「%s」）：読み直して --stamp" % (spot["note"], spot["start"]))
        for ident in dict.fromkeys(changed):
            again = dependents(items, ident)
            if again:
                add("E6", ident, "これに依るので再確認：%s" % "、".join(again))
    return errors


def impact(registry):
    """検査 7：未証明・1 人・仮定のうち仮のままの物から、どの定理に届くか（落とさない一覧）。"""
    items = {r["id"]: r for r in registry.get("items") or []}
    out = {}
    for ident, row in items.items():
        if row.get("level") in ("open", "paper1"):
            out[ident] = dependents(items, ident)
    return out


def root_reach(registry):
    """定理ごとに、（間接も）どの根に届くか：[(ID, 届く根の組の名)]。

    根の組は roots の physics（物理の定義）・ccd（方式の基本の式）と、ほかの定義の項（kind: definition。
    弱形式・方式の定義）。届くとは、台帳の uses・needs・meets をたどって着く事だけで、証明が実際に使う事ではない。"""
    items = {r["id"]: r for r in registry.get("items") or []}
    named = {key: set((registry.get("roots") or {}).get(key) or []) for key in ("physics", "ccd")}
    named["definition"] = {i for i, r in items.items() if r.get("kind") == "definition"} - named["physics"] - named["ccd"]
    out = []
    for ident, row in items.items():
        if row.get("kind") == "theorem" and row.get("state") != "withdrawn":
            below = closure(items, ident, _refs)
            out.append((ident, [key for key, group in named.items() if group & below]))
    return out


def weak_support(registry):
    """水準が 1 人（paper1）・未証明（open）の項に依る定理：[(ID, 水準, 直に依る物, 間接に依る物, E8 が見ない道だけの物)]。

    E8 は uses だけをたどる。仮定（needs）や行き先（meets）を通る物は E8 では落ちないので、別に示す。"""
    items = {r["id"]: r for r in registry.get("items") or []}
    weak = {i for i, r in items.items() if r.get("level") in ("paper1", "open")}
    out = []
    for ident, row in items.items():
        if row.get("kind") != "theorem" or row.get("state") == "withdrawn":
            continue
        reach = closure(items, ident, _refs) & weak
        if reach:
            direct = reach & set(_refs(row))
            by_uses = closure(items, ident, lambda r: [u.get("id") for u in _uses(r)])
            out.append((ident, row.get("level"), sorted(direct), sorted(reach - direct), sorted(reach - by_uses)))
    return out


def lists(registry):
    """落とさない一覧 2 つの行。"""
    label = {"physics": "物理", "ccd": "CCD の基本の式", "definition": "ほかの定義"}
    items = {r["id"]: r for r in registry.get("items") or []}
    if find_cycle(items):
        return ["循環が在るので、たどれない。先に検査の誤り E2 を直す"]
    final = set((registry.get("roots") or {}).get("final") or [])
    reach = root_reach(registry)
    mark = lambda ident: ident + ("〔最終〕" if ident in final else "")
    out = ["## 1. 根に届くか（定理 %d）" % len(reach), ""]
    general = lambda ident: GENERAL in items[ident].get("name", "")
    short = lambda text: text if len(text) <= 60 else text[:60] + "…"
    for title, wanted in (("どの根にも届かない、方式・問題についての文（見る所）", lambda i, got: not got and not general(i)),
                          ("物理の定義に届かない（ほかの根には届く）", lambda i, got: got and "physics" not in got),
                          ("方式の側（CCD の基本の式・ほかの定義）に届かない（物理には届く）", lambda i, got: got == ["physics"])):
        rows = [(i, got) for i, got in reach if wanted(i, got)]
        out.append("### %s：%d" % (title, len(rows)))
        out += ["- %s %s%s" % (mark(i), short(items[i].get("name", "")),
                               "（届く根：%s）" % "・".join(label[k] for k in got) if got else "") for i, got in rows]
        out.append("")
    rows = [i for i, got in reach if not got and general(i)]
    out += ["### どの根にも届かない、名に「%s」と在る物（届かないのが普通）：%d" % (GENERAL, len(rows)), "、".join(rows) or "—", ""]
    weak = weak_support(registry)
    out += ["## 2. 1 人・未証明の項に依る定理：%d" % len(weak), "",
            "| 定理 | 水準 | 直に | 間接に | うち E8 が見ない道（仮定・行き先）だけの物 |", "| --- | --- | --- | --- | --- |"]
    show = lambda ids: "、".join("%s(%s)" % (i, items[i].get("level")) for i in ids) or "—"
    out += ["| %s | %s | %s | %s | %s |" % (mark(i), level, show(a), show(b), "、".join(c) or "—") for i, level, a, b, c in weak]
    out += ["", "一覧だけで、誤りではない。純粋な代数・解析の補題は、根に届かないのが正しい事が在る。"
            "台帳に書かれていない依り方は、ここにも出ない。"]
    return out


def _node(ident):
    return "n_" + re.sub(r"[^A-Za-z0-9]", "_", ident)


def _mermaid(items, chosen, title):
    lines = ["## " + title, "", "```mermaid", "flowchart LR"]
    for ident in sorted(chosen):
        row = items[ident]
        mark = {"open": ":::open", "paper1": ":::one", "assumed": ":::hyp", "lean": ":::lean"}.get(row.get("level"), "")
        lines.append(' %s["%s<br/>%s"]%s' % (_node(ident), ident, row.get("name", "").replace('"', "'"), mark))
    drawn = set()
    for ident in sorted(chosen):
        row = items[ident]
        for ref in _refs(row):
            if ref in chosen and (ref, ident) not in drawn:
                drawn.add((ref, ident))
                lines.append(" %s --> %s" % (_node(ref), _node(ident)))
    lines += [" classDef open fill:#f8d0d0,color:#000", " classDef one fill:#fff3c4,color:#000",
              " classDef hyp fill:#e0e0e0,color:#000", " classDef lean fill:#d5f0d5,color:#000", "```", ""]
    return lines


def render(registry):
    """図 4 つと、定理ごとの仮定の一覧（台帳だけから作る。手で書かない）。"""
    items = {r["id"]: r for r in registry.get("items") or []}
    edges = _refs
    roots = registry.get("roots") or {}
    out = ["# 定理の依存（道具が作る。手で直さない）", "",
           "元は [deps.yaml](deps.yaml)。作り直し：`python tools/theory/check_deps.py --graph`。"
           "赤＝未証明、黄＝1 人、灰＝仮定、緑＝Lean。**台帳に無い仮定・例外は、ここにも出ない。**", ""]
    for key, title in (("physics", "物理の方程式から"), ("ccd", "CCD の基本の式から")):
        seeds = [i for i in roots.get(key) or [] if i in items]
        chosen = set(seeds)
        for seed in seeds:
            chosen.update(dependents(items, seed))
        out += _mermaid(items, chosen, title)
    final = [i for i in roots.get("final") or [] if i in items]
    chosen = set(final)
    for seed in final:
        chosen |= closure(items, seed, edges)
    out += _mermaid(items, chosen, "最終の定理から逆向き")
    reach = impact(registry)
    chosen = set(reach)
    for targets in reach.values():
        chosen.update(targets)
    out += _mermaid(items, chosen, "未解決（未証明・1 人）の影響の範囲")
    out += ["## 1 人・未証明の物に届く定理（落とさない一覧。仮定の下の数えを通る物も）", "",
            "| 物 | 水準 | これに（間接も）依る定理 |", "| --- | --- | --- |"]
    for ident, targets in sorted(reach.items()):
        names = [t for t in targets if items[t].get("kind") == "theorem"]
        out.append("| %s %s | %s | %s |" % (ident, items[ident].get("name", ""), items[ident].get("level"),
                                          "、".join(names) or "—"))
    out.append("")
    out += ["## 定理ごとの仮定", "", "| ID | 名 | 水準 | 要る仮定（間接も） | 定数の依存 | 実装との対応 |", "| --- | --- | --- | --- | --- | --- |"]
    for ident in sorted(items):
        row = items[ident]
        if row.get("kind") != "theorem":
            continue
        hyps = sorted(i for i in closure(items, ident, edges) if items[i].get("kind") == "hypothesis")
        out.append("| %s | %s | %s%s | %s | %s | %s |" % (
            ident, row.get("name", ""), row.get("level"),
            "" if row.get("state") == "active" else "（%s）" % row.get("state"),
            "、".join(hyps) or "—", row.get("const") or "未登録", row.get("impl") or "未登録"))
    return "\n".join(out) + "\n"


def stamp(root, idents):
    """名指した項の at の sha を書き直す（台帳の字の形は保つ：sha の行だけを替える）。"""
    path = Path(root) / REGISTRY
    text = path.read_text(encoding="utf-8")
    registry = yaml.safe_load(text)
    notes = registry["notes"]
    items = {r["id"]: r for r in registry["items"]}
    lines = text.split("\n")
    for ident in idents:
        row = items[ident]
        head = next(i for i, line in enumerate(lines) if re.match(r"\s*- id:\s*%s\s*$" % re.escape(ident), line))
        tail = next((i for i in range(head + 1, len(lines)) if re.match(r"\s*- id:\s", lines[i])), len(lines))
        slots = [i for i in range(head, tail) if "sha:" in lines[i]]
        spots = row.get("at") or []
        if len(slots) != len(spots):
            raise SystemExit("%s：sha の行の数と at の数が違う（at は 1 つを 1 行で書く）" % ident)
        for i, spot in zip(slots, spots):
            new = fingerprint(block(root, notes[spot["note"]], spot["start"]))
            lines[i] = re.sub(r'sha:\s*"[0-9a-f]*"', 'sha: "%s"' % new, lines[i])
    path.write_text("\n".join(lines), encoding="utf-8")


def main(argv=None):
    ap = argparse.ArgumentParser(description="定理の依存の台帳の検査")
    ap.add_argument("--root", default=str(ROOT))
    group = ap.add_mutually_exclusive_group()
    group.add_argument("--graph", action="store_true")
    group.add_argument("--stamp", nargs="+", metavar="ID")
    group.add_argument("--impact", metavar="ID")
    group.add_argument("--lists", action="store_true")
    args = ap.parse_args(argv)
    if args.stamp:
        stamp(args.root, args.stamp)
        return 0
    registry = load(args.root)
    if args.graph:
        (Path(args.root) / GRAPH).write_text(render(registry), encoding="utf-8")
        return 0
    if args.impact:
        items = {r["id"]: r for r in registry["items"]}
        print("\n".join(dependents(items, args.impact)))
        return 0
    if args.lists:
        print("\n".join(lists(registry)))
        return 0
    errors = check(registry, args.root)
    target = Path(args.root) / GRAPH
    if not errors and (not target.exists() or target.read_text(encoding="utf-8") != render(registry)):
        errors.append(("GR", "-", "deps.md が台帳と合わない：--graph で作り直す"))
    for code, ident, msg in errors:
        print("%s %s: %s" % (code, ident, msg))
    for ident, targets in impact(registry).items():
        print("影響（落とさない）%s → %s" % (ident, "、".join(targets) or "（依る項なし）"))
    print("項 %d、誤り %d" % (len(registry.get("items") or []), len(errors)))
    return 1 if errors else 0


if __name__ == "__main__":
    sys.exit(main())
