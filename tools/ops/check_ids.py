#!/usr/bin/env python3
"""ID の対応表と、台帳・ノートの中の ID の点検（研究 #873）。中身の正しさは見ない。

    python tools/ops/check_ids.py 対応表.md                                   # 対応表だけ
    python tools/ops/check_ids.py 対応表.md --ledger docs/theory/deps.yaml     # 置き換えの前：表にまだ無い台帳の項も並べる
    python tools/ops/check_ids.py 対応表.md --ledger … --done ノート.md …       # 置き換えの後：旧い ID が残れば落ちる

対応表は、見出しに「新しい ID」「日本語の短い名」「今の記号」を含む列が在る表（1 つのファイルに 2 つ以上でもよい）。
`…/種類.語` の親は、ファイルの中の「`…/` は `親/`」の字から取る。

落ちる物：形（`種類.語`、親の下は 1 段）／語の数字・4 語以上／同じ ID が 2 行／親が表に無い／名前が無い・同じ名前が 2 つ／
同じ旧い台帳の ID が 2 行／**語が同じで種類だけ違う ID**／（台帳）表に無い新しい ID・台帳に無い表の ID・名前の無い項／（ノート）台帳に無い ID・親を省いた ID・（--done）旧い台帳の ID。
並べるだけの物：種類が違い語の一部が同じ組、10〜20 字から外れる名前、表にまだ無い旧い台帳の ID。
"""

from __future__ import annotations

import argparse
import collections
import re
import sys
from pathlib import Path

KINDS = ("Def", "Asm", "Thm", "Lem", "Prop", "Cor", "Test")
PART = r"(?:%s)\.[A-Za-z0-9_]+" % "|".join(KINDS)
FORM = re.compile(r"(?:%s)\.(?:[A-Z][a-z]+){1,3}(?:/(?:%s)\.(?:[A-Z][a-z]+){1,3})?" % ("|".join(KINDS), "|".join(KINDS)))
TOKEN = re.compile(r"(?<![A-Za-z0-9_./])%s(?:/[A-Za-z0-9_]+(?:\.[A-Za-z0-9_]+)*)*" % PART)      # 親の下が旧い字（/R3）でも拾う
OLD = re.compile(r"(?:T|H|C|D|P|X)\d*[A-Za-z]*\.[A-Za-z0-9_.']+")     # check_deps.py の旧い形
LEFT = re.compile(r"(?<![A-Za-z0-9_./])[THCDPX]\.[A-Za-z0-9_]+(?:\.[A-Za-z0-9_]+)*")      # ノートに残った旧い台帳の ID（頭は 1 字）
NAMES = (10, 20)

last = lambda ident: ident.split("/")[-1]
kind = lambda ident: last(ident).split(".")[0]
word = lambda ident: last(ident).split(".", 1)[-1]
words = lambda ident: set(re.findall(r"[A-Z][a-z]+", word(ident)))


def cells(line):
    return [c.strip() for c in re.split(r"(?<!\\)\|", line.strip())[1:-1]]


def read_map(text):
    """対応表の行：[dict(line, id, name, old)]。old は「今の記号」の欄の中の、旧い台帳の ID。"""
    m = re.search(r"`…/` は `([^`]+)/`", text)
    parent, rows, col = (m[1] if m else None), [], None
    for i, line in enumerate(text.split("\n"), 1):
        if not line.lstrip().startswith("|"):
            col = None
            continue
        c = cells(line)
        if col is None:
            find = lambda key: next((k for k, x in enumerate(c) if key in x), None)
            col = dict(id=find("新しい ID"), name=find("日本語の短い名"), old=find("今の記号"))
            continue
        if None in col.values() or all(re.fullmatch(r":?-+:?", x) for x in c):
            continue
        get = lambda key: c[col[key]] if col[key] < len(c) else ""
        ident = get("id").strip("`* ")
        if ident.startswith("…/") and parent:
            ident = parent + ident[1:]
        rows.append(dict(line=i, id=ident, name=get("name").strip("`* "),
                         old=[x for x in re.findall(r"`([^`]+)`", get("old")) if OLD.fullmatch(x)]))
    return rows


def repeated(pairs):
    seen = collections.defaultdict(list)
    for key, where in pairs:
        seen[key].append(where)
    return {k: v for k, v in seen.items() if len(v) > 1}


def check_map(rows):
    bad, note = [], []
    if not rows:
        return ["対応表の行が 1 つも読めない（見出しに「新しい ID」「日本語の短い名」「今の記号」が要る）"], note
    ids = list(dict.fromkeys(r["id"] for r in rows))
    for r in rows:
        if not FORM.fullmatch(r["id"]):
            bad.append("形：%d 行め `%s`（`種類.語`、語は頭が大文字の英語 1〜3 語、数字なし、親の下は 1 段）" % (r["line"], r["id"]))
        elif "/" in r["id"] and r["id"].split("/")[0] not in ids:
            bad.append("親が表に無い：%d 行め `%s`" % (r["line"], r["id"]))
        if r["name"] in ("", "—", "-"):
            bad.append("名前が無い：%d 行め `%s`" % (r["line"], r["id"]))
    for key, title in (("id", "同じ ID "), ("name", "同じ名前")):
        for k, v in repeated((r[key], r["line"]) for r in rows if r[key]).items():
            bad.append("%sが 2 行以上：%s（%s 行め）" % (title, k, "・".join(map(str, v))))
    for k, v in repeated((o, r["id"]) for r in rows for o in dict.fromkeys(r["old"])).items():
        bad.append("旧い ID `%s` が 2 つ以上の行に在る：%s" % (k, "・".join("`%s`" % x for x in v)))
    for title, out in (("%d 字より短い" % NAMES[0], lambda n: 0 < n < NAMES[0]), ("%d 字を超える" % NAMES[1], lambda n: n > NAMES[1])):
        hit = ["%s（`%s`）" % (r["name"], r["id"]) for r in rows if out(len(r["name"]))]
        if hit:
            note.append("%s名前 %d：%s" % (title, len(hit), "・".join(hit)))
    good = [i for i in ids if FORM.fullmatch(i)]
    same = collections.defaultdict(list)
    for i in good:
        same[word(i)].append(i)
    for w, group in same.items():
        if len({kind(i) for i in group}) > 1:
            bad.append("語が同じで種類だけ違う：%s" % "・".join("`%s`" % i for i in group))
    for n, a in enumerate(good):
        for b in good[n + 1:]:
            both = words(a) & words(b)
            if 2 * len(both) >= max(len(words(a)), len(words(b))) and kind(a) != kind(b) and word(a) != word(b):
                note.append("種類が違い、語の一部（%s）が同じ：`%s`・`%s`" % ("・".join(sorted(both)), a, b))
    return bad, note


def check_ledger(rows, items, done):
    bad, note = [], []
    ids, old = {r["id"] for r in rows}, {o for r in rows for o in r["old"]}
    have = [str(x.get("id")) for x in items]
    for x in items:
        i = str(x.get("id"))
        if not str(x.get("name") or "").strip():
            bad.append("台帳の項に名前が無い：`%s`" % i)
        if i in ids:
            continue
        if TOKEN.fullmatch(i):
            bad.append("台帳の ID が対応表に無い：`%s`" % i)
        elif done:
            bad.append("旧い ID が台帳に残っている：`%s`" % i)
        elif i not in old:
            note.append("対応表にまだ無い台帳の項：`%s` %s" % (i, x.get("name")))
    for k, v in repeated((i, 1) for i in have).items():
        bad.append("台帳に同じ ID が %d つ：`%s`" % (len(v), k))
    if done:
        bad += ["対応表の ID が台帳に無い：`%s`" % i for i in sorted(ids - set(have))]
    return bad, note


def check_note(name, text, known, done):
    out = []
    for i, line in enumerate(text.split("\n"), 1):
        for m in TOKEN.finditer(line):
            if m[0] not in known:
                out.append("台帳に無い ID：%s の %d 行め `%s`" % (name, i, m[0]))
        for m in LEFT.finditer(line) if done else ():
            out.append("旧い ID がノートに残っている：%s の %d 行め `%s`" % (name, i, m[0]))
        for m in re.finditer(r"…/%s" % PART, line):
            out.append("親を省いた ID（照らせない）：%s の %d 行め `%s`" % (name, i, m[0]))
    return out


def main(argv=None):
    ap = argparse.ArgumentParser(description="ID の対応表と、台帳・ノートの ID の点検")
    ap.add_argument("map")
    ap.add_argument("notes", nargs="*")
    ap.add_argument("--ledger")
    ap.add_argument("--done", action="store_true", help="置き換えの後（旧い ID が残れば落ちる）")
    args = ap.parse_args(argv)
    if (args.done or args.notes) and not args.ledger:
        ap.error("--done とノートの点検には --ledger が要る")
    rows = read_map(Path(args.map).read_text(encoding="utf-8"))
    bad, note = check_map(rows)
    if args.ledger:
        import yaml
        items = yaml.safe_load(Path(args.ledger).read_text(encoding="utf-8"))["items"]
        b, n = check_ledger(rows, items, args.done)
        bad, note = bad + b, note + n
        known = {str(x.get("id")) for x in items}
        for p in args.notes:
            bad += check_note(Path(p).name, Path(p).read_text(encoding="utf-8"), known, args.done)
    print("\n".join(["誤り %s" % x for x in bad] + ["一覧 %s" % x for x in note]))
    print("対応表 %d 行、誤り %d、一覧（落とさない）%d" % (len(rows), len(bad), len(note)))
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
