"""design/842_limits_crosscheck.md の「所」の欄の確かめ。

表の `ノート:行「鍵の字」` を全部拾い、名指した版の docs/notes のその行に
鍵の字が在る事を 1 つずつ確かめる。字の中身の正しさは確かめない。
計算は無い（git show と文字の一致だけ）。

使い方（リポジトリの根で）:
    python design/checks/842_limits_anchors.py [版]
版を省くと、文の頭の「読んだ版：main `xxxxxxxx`」を使う。
道具の行: --tools（わざと違う字・違う行を入れて、落ちる事を見る）
"""
import re
import subprocess
import sys

DOC = "design/842_limits_crosscheck.md"
NOTES = {
    "186": "docs/notes/186_crest_mathematical_system.md",
    "187": "docs/notes/187_crest_convergence_theorem.md",
    "190": "docs/notes/190_crest_scheme_definition.md",
    "191": "docs/notes/191_crest_theorem_table.md",
    "192": "docs/notes/192_local_balance_theorem.md",
}
ANCHOR = re.compile(r"(18[67]|19[012]):(\d+)「([^」]+)」")


def note_lines(rev, key, cache={}):
    if (rev, key) not in cache:
        out = subprocess.run(
            ["git", "show", f"{rev}:{NOTES[key]}"],
            check=True, capture_output=True, text=True,
        ).stdout
        cache[(rev, key)] = out.split("\n")
    return cache[(rev, key)]


def check(rev, anchors):
    bad = []
    for key, line, word in anchors:
        lines = note_lines(rev, key)
        n = int(line)
        if n < 1 or n > len(lines) or word not in lines[n - 1]:
            bad.append((key, line, word))
    return bad


def main():
    args = [a for a in sys.argv[1:] if a != "--tools"]
    text = open(DOC, encoding="utf-8").read()
    if args:
        rev = args[0]
    else:
        m = re.search(r"読んだ版：main `([0-9a-f]{8,40})`", text)
        assert m, "文の頭に版が無い"
        rev = m.group(1)
    anchors = ANCHOR.findall(text)
    assert len(anchors) >= 80, f"拾った所が少ない: {len(anchors)}"

    if "--tools" in sys.argv:
        # T1: 違う字は落ちる  T2: 1 行ずれは落ちる  T3: 範囲の外の行は落ちる
        k, ln, w = anchors[0]
        t1 = check(rev, [(k, ln, w + "（無い字）")])
        t2 = check(rev, [(k, str(int(ln) + 1), w)])
        t3 = check(rev, [(k, "999999", w)])
        t4 = check(rev, [(k, ln, w)])
        ok = bool(t1) and bool(t2) and bool(t3) and not t4
        print(f"T1 違う字で落ちる: {bool(t1)}  T2 行ずれで落ちる: {bool(t2)}  "
              f"T3 範囲の外で落ちる: {bool(t3)}  T4 正しい所は通る: {not t4}")
        print("tools:", "all OK" if ok else "NG")
        sys.exit(0 if ok else 1)

    bad = check(rev, anchors)
    per = {}
    for key, _, _ in anchors:
        per[key] = per.get(key, 0) + 1
    print(f"版 {rev}  所の数 {len(anchors)}  ノートごと {sorted(per.items())}")
    for key, line, word in bad:
        print(f"NG {key}:{line}「{word}」")
    print("anchors:", "all OK" if not bad else f"NG {len(bad)}")
    sys.exit(0 if not bad else 1)


if __name__ == "__main__":
    main()
