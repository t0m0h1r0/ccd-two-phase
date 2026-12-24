#!/usr/bin/env python3
"""ノートの「ある量は効かない・入らない・使わない」と言い切る文を、量ごとに並べる（研究 #685、改善 8029186498）。

    python tools/theory/list_negations.py                          # 186・187 の全部
    python tools/theory/list_negations.py --reads 'ξ_t' 'κ_n'       # その量（と同じ組の別名）の文だけ
    python tools/theory/list_negations.py --changed OLD.md NEW.md   # NEW で足された文の量に当たる、OLD の否定の文

**一覧だけで、落とさない（終了の値はいつも 0）。** 語で拾うので、拾い漏れと余分が在る：
否定の語を使わない文（「間隔に積もるだけ」など）と、この表に無い別名の量は出ない。「一覧に無い」は「無い」の証拠にならない。
"""

from __future__ import annotations

import argparse
import re
import sys
import unicodedata
from collections import OrderedDict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
NOTES = ("docs/notes/186_crest_mathematical_system.md", "docs/notes/187_crest_convergence_theorem.md")

# 否定の語。「〜ない」の全部ではなく、量の効きを消す言い方だけ
WORDS = re.compile(r"入らな|入らず|入れな|使わな|使わず|用いな|効かな|効かず|要らな|要らず|不要|余る|余り、|現れな|現れず|出てこな|出ない"
                   r"|読まな|読まず|依らな|依らず|関係な|関係しな|無関係|影響しな|影響な|替えな|無視でき|打ち消|消える|消え、|落ちる分は無|数えな|数えて(?:い)?な"
                   r"|残らな|残らず|付かな|足さな|掛からな|積もらな")

# 同じ物の別名。名 → その組に入れる綴り（ノートの字のまま）。新しい量は、ここに 1 行足す
GROUPS = OrderedDict([
    ("接線の動き・接線の残差", ("接線の残差", "接線の外れ", "接線の分", "接線の累積", "接線の動き", "σ_n·t", "ξ_t", "ξ̄_t", "ξ·t", "S_t", "間隔の偏り",
                      "節点の間隔", "番号・間隔")),
    ("法線のずれ ν", ("法線のずれ", "ξ·n", "∂_sν", "ν̄")),
    ("曲線の式の残差 σ", ("曲線の式の残", "σ_n", "s_n")),
    ("段の残差 ρ・η・q", ("段の残", "段の線形", "ρ_n", "η_n", "‖q‖")),
    ("終わりの射影の残り q′", ("射影の残", "q′")),
    ("拘束の外れ κ_n", ("拘束の外れ", "κ_n")),
    ("面積の直し λ・α", ("面積の直し", "面積の残", "λd", "α_n")),
    ("写像の残り ω", ("写像の残", "写像の止め", "ω_n")),
    ("Θ の隙間 g・j", ("Θ", "g_n", "j_n", "帯の端")),
    ("求積", ("求積",)),
    ("継ぎ目 ε_n", ("継ぎ目", "ε_n")),
    ("すべり・跳び β", ("すべり", "跳び", "β")),
    ("圧力・乗数", ("圧力", "乗数", "π̂")),
    ("時間の打ち切り", ("打ち切り", "τ²")),
    ("曲率 κ の誤差", ("曲率",)),
    # ここから C 8029375678
    ("射影の散逸 ζ′", ("射影の散逸", "ζ′", "D_num")),
    ("取り替え d_n", ("取り替え", "d_n", "表の替わり")),
    ("運動量の残り G", ("G_{n+1}", "[ρa]")),
    ("面積・並進", ("面積", "平行移動", "並進", "∮ν")),
    ("曲線のずれ・帯", ("曲線のずれ", "ε^e", "ε^s", "界面の帯")),
    ("主の誤差の相手", ("τ²W", "τ²Ξ", "(W, Ξ)", "𝒫S")),
    ("丸め・反復", ("丸め", "反復")),
])
SPLIT = re.compile(r"(?<=。)")
MATH = re.compile(r"`([^`]+)`")


def norm(text):
    return unicodedata.normalize("NFC", text)


def sentences(path):
    """(行, 節, 文, 量を読む範囲)。句点で分ける。表の行では、量と否定が別の升に在るので、量は行の全体から読む。"""
    section, fence = "", False
    for number, line in enumerate(norm(Path(path).read_text(encoding="utf-8")).split("\n"), 1):
        if line.startswith("```"):
            fence = not fence
        if fence or not line.strip():
            continue
        if line.startswith("#"):
            section = line.lstrip("# ").split("〔")[0][:40]
            continue
        for part in SPLIT.split(line):
            if part and part.strip():
                yield number, section, part.strip(), line if line.lstrip().startswith("|") else part


def groups_of(text):
    return [name for name, keys in GROUPS.items() if any(norm(k) in text for k in keys)]


def negations(path):
    for number, section, text, scope in sentences(path):
        words = sorted(set(WORDS.findall(text)))
        if words:
            yield dict(path=Path(path).name, line=number, section=section, words=words, text=text,
                       groups=groups_of(scope), symbols=MATH.findall(scope))


def pick(rows, reads):
    """reads の量と同じ組の文、または同じ綴りの式を含む文。"""
    want = {g for r in reads for g in groups_of(norm(r))}
    raw = [norm(r) for r in reads]
    return [r for r in rows if want & set(r["groups"]) or any(q in s for q in raw for s in r["symbols"])]


def show(rows, out=None, width=220):
    out = out or sys.stdout
    table = OrderedDict((name, []) for name in GROUPS)
    table["（組に入らない）"] = []
    for row in rows:
        for name in row["groups"] or ["（組に入らない）"]:
            table[name].append(row)
    for name, items in table.items():
        if not items:
            continue
        print("\n## %s：%d 文" % (name, len(items)), file=out)
        for r in items:
            text = r["text"] if len(r["text"]) <= width else r["text"][:width] + "…"
            print("- %s:%d〔%s〕%s ← %s" % (r["path"], r["line"], r["section"], text, "・".join(r["words"])), file=out)
    print("\n否定の文 %d（組に入らない %d）。語で拾った一覧で、漏れと余分が在る。落とさない。"
          % (len(rows), len(table["（組に入らない）"])), file=out)


def main(argv=None):
    ap = argparse.ArgumentParser(description="ノートの否定の文の、量ごとの一覧（落とさない）")
    ap.add_argument("--notes", nargs="+", default=[str(ROOT / n) for n in NOTES])
    ap.add_argument("--reads", nargs="+", metavar="量", help="新しい補題が読む量。その量の否定の文だけを出す")
    ap.add_argument("--changed", nargs=2, metavar=("OLD", "NEW"), help="NEW で足された文が読む量の、OLD の否定の文")
    args = ap.parse_args(argv)
    if args.changed:
        old, new = args.changed
        before = {t for _, _, t, _ in sentences(old)}
        added = [s for _, _, t, s in sentences(new) if t not in before]
        want = {g for s in added for g in groups_of(s)}
        rows = [r for r in negations(old) if want & set(r["groups"])]
        print("足された文 %d、そこで読む量の組：%s" % (len(added), "、".join(sorted(want)) or "無し"))
    else:
        rows = [r for path in args.notes for r in negations(path)]
        if args.reads:
            rows = pick(rows, args.reads)
    show(rows)
    return 0


if __name__ == "__main__":
    sys.exit(main())
