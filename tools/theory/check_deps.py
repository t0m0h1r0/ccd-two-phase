#!/usr/bin/env python3
"""定理の依存の台帳（docs/theory/deps.yaml）の検査と図の生成（研究 #685、課題 10）。

    python tools/theory/check_deps.py                 # 検査（落ちれば終了の値 1）
    python tools/theory/check_deps.py --graph         # docs/theory/deps.md を作り直す
    python tools/theory/check_deps.py --stamp ID ...  # 名指した項の指紋を、今のノートの塊で書き直す（読み直した後だけ）
    python tools/theory/check_deps.py --impact ID     # ID に（間接も）依る項
    python tools/theory/check_deps.py --lists         # 根に届かない定理と、1 人・未証明の物に依る定理（落とさない一覧）
    python tools/theory/check_deps.py --public        # 公開用の全体図と表を docs/crest_theorems.md の印の間へ書く
    python tools/theory/check_deps.py --public --check  # 箱の表の検査と、文書の図が台帳と合うかの検査（落ちれば 1）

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
REPAIR_WORD = "直している途中"
REPAIR_WITHOUT_IMPL = ("T.L842",)    # impl の字は替えない約束なので、impl に無いまま repair を持つ項（定理 L：#892）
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
        # 札が直している途中の印（任意の欄 repair：訳と番号）。impl に「直している途中」と在る active な項と 1 対 1
        if "repair" in row and not (isinstance(row["repair"], str) and row["repair"].strip()):
            add("SH", ident, "repair は、訳と番号の字（空でない）")
        if row.get("state") == "active":
            says = REPAIR_WORD in str(row.get("impl") or "")
            if says and not row.get("repair"):
                add("RP", ident, "impl に「%s」と在るのに repair が無い" % REPAIR_WORD)
            if row.get("repair") and not says and ident not in REPAIR_WITHOUT_IMPL:
                add("RP", ident, "repair が在るのに impl に「%s」が無い（impl に無い時の例外は REPAIR_WITHOUT_IMPL）" % REPAIR_WORD)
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


# ---- 公開用の全体図（箱の表 docs/theory/public_map.yaml ＋ 台帳。状態は道具が台帳から決める） ----

PUBLIC_MAP = "docs/theory/public_map.yaml"
PUBLIC_DOC = "docs/crest_theorems.md"
PUBLIC_BEGIN, PUBLIC_END = "<!-- public-map:begin -->", "<!-- public-map:end -->"
MAX_BOXES = 25
ROWS = {1: "基本方程式と CCD", 2: "1 歩の作り", 3: "支える部品", 4: "収束の定理", 5: "言える事"}
# 状態の 5 つ。数が小さいほど弱い。箱の状態は、束ねた ID の一番弱い物。
PUBLIC_STATES = (("working", "直している途中"), ("base", "土台が直している途中"), ("one", "1 人が確認"),
                 ("two", "2 人が確認"), ("def", "定義・仮定"))
STATE_WORD = dict(PUBLIC_STATES)
STATE_RANK = {key: n for n, (key, _) in enumerate(PUBLIC_STATES)}


def item_state(items, ident):
    """項 1 つの公開用の状態。台帳の repair が在る active な項、または水準 open→直している途中／paper1・num→1 人／lean・paper2→2 人／
    def・assumed→定義・仮定。さらに、uses・needs・meets をたどって『直している途中』の項に届く項は、
    自分が良くても『土台が直している途中』（届く先が取り下げの項だと E5 が先に落とす）。"""
    level = items[ident].get("level")
    if items[ident].get("repair") and items[ident].get("state") == "active":
        return "working"
    own = {"open": "working", "paper1": "one", "num": "one", "lean": "two", "paper2": "two",
           "def": "def", "assumed": "def"}[level]
    if own != "working" and any(items[d].get("level") == "open" or (items[d].get("repair") and items[d].get("state") == "active")
                                for d in closure(items, ident, _refs)):
        return "base"
    return own


def box_state(items, ids):
    """箱の状態：束ねた ID の一番弱い状態。ただし水準 num（計算機による値）の項の『1 人』は、
    同じ箱に 2 人以上の項（lean・paper2）が在れば数えない（箱の表の決め）。"""
    states = {i: item_state(items, i) for i in ids}
    if any(v == "two" for v in states.values()):
        states = {i: v for i, v in states.items() if not (v == "one" and items[i].get("level") == "num")}
    return min(states.values(), key=STATE_RANK.get)


def norm_boxes(pmap):
    """箱の表の読み替え：key／id、row（1〜5）／stage（stages の id。side の段は side=True）を同じ形にする。
    戻り値：(箱の一覧, 段の名の表 {row: 名})。"""
    stages = (pmap or {}).get("stages") or []
    titles, order, side_ids = dict(ROWS), {}, set()
    if stages:
        titles, n = {}, 0
        for st in stages:
            if st.get("side"):
                side_ids.add(st["id"])
            else:
                n += 1
                order[st["id"]] = n
                titles[n] = st["name"]
    out = []
    for b in (pmap or {}).get("boxes") or []:
        b = dict(b)
        b["key"] = b.get("key") or b.get("id")
        stage = b.get("stage")
        if stage is not None and "row" not in b:
            if stage in side_ids:
                b["side"] = True
                b["row"] = max(titles) if titles else 1
            else:
                b["row"] = order.get(stage)
        out.append(b)
    return out, titles


def _fold(items, boxes):
    """台帳の依りを箱へ畳む：箱 → 依る先の箱の一覧。箱の中の依りは消し、重なりは 1 本、
    推移の余り（A→B→C が在る時の A→C）は落とす。循環が在る時は落とさず、そのまま返す。"""
    owner = {i: b["key"] for b in boxes for i in b.get("ids") or [] if i in items}
    deps = {b["key"]: set() for b in boxes}
    for i, k in owner.items():
        for ref in _refs(items[i]):
            if ref in owner and owner[ref] != k:
                deps[k].add(owner[ref])
    plain = {k: sorted(v) for k, v in deps.items()}
    probe = {k: {"uses": [{"id": x} for x in v]} for k, v in plain.items()}
    if find_cycle(probe):
        return plain
    reach = {k: closure(probe, k, _refs) for k in plain}
    return {k: sorted(x for x in v if not any(x in reach[y] for y in v if y != x)) for k, v in plain.items()}


def check_public(registry, pmap):
    """箱の表の誤り [(符号, 箱, 文)] と、注意 [文]。PM：形・ID・数・重なり・取り下げ・矢印の循環。
    注意（落とさない）：どの箱にも入らない定理。公開の図は要約なので、全部の定理を入れる事は求めない。"""
    items = {r["id"]: r for r in registry.get("items") or []}
    boxes, titles = norm_boxes(pmap)
    errors, seen, keys = [], {}, set()
    add = lambda box, msg: errors.append(("PM", str(box), msg))
    if len(boxes) > MAX_BOXES:
        add("-", "箱が %d 個（%d 個まで）" % (len(boxes), MAX_BOXES))
    for b in boxes:
        key = b.get("key")
        if not key or key in keys:
            add(key, "key が無い・重なっている")
        keys.add(key)
        if not b.get("name"):
            add(key, "name が無い")
        if b.get("row") not in titles:
            add(key, "row（stage）が段の表に無い：%r" % (b.get("row"),))
        if not isinstance(b.get("side", False), bool):
            add(key, "side は true か false")
        if not b.get("ids"):
            add(key, "ids が空")
        for i in b.get("ids") or []:
            if i not in items:
                add(key, "台帳に無い ID：%s" % i)
                continue
            if items[i].get("state") == "withdrawn":
                add(key, "取り下げた項を束ねている：%s" % i)
            if i in seen:
                add(key, "ID %s が 2 つの箱（%s と %s）に在る" % (i, seen[i], key))
            seen[i] = key
    notes = []
    missing = sorted(i for i, r in items.items()
                     if r.get("kind") == "theorem" and r.get("state") != "withdrawn" and i not in seen)
    if missing:
        notes.append("どの箱にも入らない定理 %d：%s" % (len(missing), "、".join(missing)))
    if not errors:
        plain = _fold(items, boxes)
        if find_cycle({k: {"uses": [{"id": x} for x in v]} for k, v in plain.items()}):
            add("-", "箱の矢印が循環する（束ね方を替える）")
    return errors, notes


def mermaid_text(text):
    """引用符の中に置く字：二重引用符・山括弧・&・#・改行は別の字に替える（描画が壊れる字）。"""
    return (str(text).replace('"', "'").replace("<", "＜").replace(">", "＞").replace("&", "＆")
            .replace("#", "＃").replace("\n", " ").strip())


def render_public(registry, pmap):
    """Mermaid の図と、「短い名｜台帳の ID｜状態」の表（台帳と箱の表だけから作る）。"""
    items = {r["id"]: r for r in registry.get("items") or []}
    boxes, titles = norm_boxes(pmap)
    state = {b["key"]: box_state(items, b["ids"]) for b in boxes}
    node = lambda key: "b_" + re.sub(r"[^A-Za-z0-9]", "_", key)
    line = lambda b: '  %s["%s<br/>〔%s〕"]:::%s' % (node(b["key"]), mermaid_text(b["name"]),
                                                  STATE_WORD[state[b["key"]]], state[b["key"]])
    out = ["```mermaid", "flowchart TB"]
    for row, title in titles.items():
        main = [b for b in boxes if b["row"] == row and not b.get("side")]
        if main:
            out += [' subgraph R%d["%s"]' % (row, title), "  direction LR"] + [line(b) for b in main] + [" end"]
    side = [b for b in boxes if b.get("side")]
    if side:
        out += [' subgraph SIDE["横"]', "  direction TB"] + [line(b) for b in side] + [" end"]
    deps = _fold(items, boxes)
    rows = sorted(titles)
    row_of = {b["key"]: b["row"] for b in boxes}
    name_of = {b["key"]: b["name"] for b in boxes}
    kept, dropped = {}, {}
    for k in sorted(deps):
        for d in deps[k]:
            # 「定義・仮定」の箱から出る矢印は、段の並び（最初の段 → 次の段）の物だけ図に残す。ほかは表の列へ
            if state[d] != "def" or (len(rows) > 1 and row_of[d] == rows[0] and row_of[k] == rows[1]):
                kept.setdefault(k, []).append(d)
            else:
                dropped.setdefault(k, []).append(d)
    for k in sorted(kept):
        for d in kept[k]:
            out.append(" %s --> %s" % (node(d), node(k)))     # 矢印は、依られる側から依る側へ
    out += [" classDef working fill:#f8d0d0,color:#000", " classDef base fill:#fde0c0,color:#000",
            " classDef one fill:#fff3c4,color:#000", " classDef two fill:#d5f0d5,color:#000",
            " classDef def fill:#e0e0e0,color:#000", "```", "",
            "| 短い名 | 台帳の ID | 状態 | 依る定義・仮定 |", "| --- | --- | --- | --- |"]
    owner = {i: b["key"] for b in boxes for i in b["ids"] if i in items}
    reached = {}
    for b in boxes:
        got = set()
        for i in b["ids"]:
            if i in items:
                got |= {owner[r] for r in set(_refs(items[i])) | closure(items, i, _refs) if r in owner}
        reached[b["key"]] = [d for d in (x["key"] for x in boxes) if d in got and d != b["key"] and state[d] == "def"]
    for row in titles:
        for b in sorted((b for b in boxes if b["row"] == row), key=lambda b: (bool(b.get("side")), b["key"])):
            out.append("| %s | <sub>%s</sub> | %s | %s |" % (
                b["name"], "、".join(b["ids"]), STATE_WORD[state[b["key"]]],
                "、".join(name_of[d] for d in reached[b["key"]]) or "—"))
    out += ["", "図では、「定義・仮定」の箱から出る矢印のうち、基本方程式と CCD から 1 歩の作りへの物だけを残した。"
            "依る「定義・仮定」の箱は、表の「依る定義・仮定」の列に全部書いた（部品を通して届く物も、台帳の依りをたどって出した）。"]
    return "\n".join(out) + "\n"


def public_block(text):
    """文書の印の間の字（印が無ければ None）。"""
    if PUBLIC_BEGIN not in text or PUBLIC_END not in text:
        return None
    return text.split(PUBLIC_BEGIN, 1)[1].split(PUBLIC_END, 1)[0]


def public(root, check_only, map_path=None):
    """--public／--public --check。戻り値は終了の値。"""
    root = Path(root)
    registry = load(root)
    mp = root / (map_path or PUBLIC_MAP)
    if not mp.exists():
        print("PM -: 箱の表が無い：%s" % (map_path or PUBLIC_MAP))
        return 1
    pmap = yaml.safe_load(mp.read_text(encoding="utf-8")) or {}
    errors, notes = check_public(registry, pmap)
    for code, box, msg in errors:
        print("%s %s: %s" % (code, box, msg))
    for note in notes:
        print("注意（落とさない）%s" % note)
    if errors:
        return 1
    want = "\n" + render_public(registry, pmap)
    doc = root / PUBLIC_DOC
    if not doc.exists():
        if check_only:
            print("文書 %s が無いので、図の照合は飛ばした" % PUBLIC_DOC)
        else:
            print(want)
        return 0
    text = doc.read_text(encoding="utf-8")
    have = public_block(text)
    if have is None:
        print("GR -: %s に %s … %s の印が無い" % (PUBLIC_DOC, PUBLIC_BEGIN, PUBLIC_END))
        return 1
    if check_only:
        if have != want:
            print("GR -: %s の公開の図が台帳と合わない：--public で作り直す" % PUBLIC_DOC)
            return 1
        return 0
    head, rest = text.split(PUBLIC_BEGIN, 1)
    tail = rest.split(PUBLIC_END, 1)[1]
    doc.write_text(head + PUBLIC_BEGIN + want + PUBLIC_END + tail, encoding="utf-8")
    return 0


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
    group.add_argument("--public", action="store_true")
    ap.add_argument("--check", action="store_true", help="--public と一緒に：書かずに食い違いだけ見る")
    ap.add_argument("--map", default=None, help="箱の表（既定 %s）" % PUBLIC_MAP)
    args = ap.parse_args(argv)
    if args.public:
        return public(args.root, args.check, args.map)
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
