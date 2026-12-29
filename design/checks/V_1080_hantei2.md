副：V-1080d（V 検証。#1080 の版 1 → 版 2 の字の照らし。1 人）
枝：v/1080-hantei
先に見た物：T 理論の紙の版 1 `3db8619e16b4e165f3db2db373de8e0de56e5ec1` と版 2 `2f1b7007778a2851c3b7d4caabd94b6fd36143b2`、判定の紙 `design/checks/V_1080_hantei.md` @ `736fdcd4183233757b2b45f8984b00f33c6f6ba5`。問いの紙、V 検証の独立の答え、票と投稿は開いていない。

# #1080 の T 理論の紙の、版 1 → 版 2 の差の照らし（重さ「中」、字の照らし）

## 1. 判定

**成る。Critical 0、Major 0、Minor 2。** Minor は 2 つとも、版 2 が写した判定の紙の字から来る（写し誤りではない）。内容の引き直しはしていない。

## 2. 結果

1. **全文の一致**：版 1 に、判定の紙の 4 節の 20 組、次に 7 節の 15 組を順に当てた（(4c′) は (4c) の後）。35 組とも、当てる時に当たる所は 1 か所だけ。当たらない物・2 か所に当たる物は無い。(4c′) は版 1 には無く、(4c) を当てた後の字に 1 か所。
2. **版 2 との差**：当てた後と版 2 の違いは、**1 行目と 5 行目だけ**。ほかの行は字まで一致。
   - 1 行目：版の字（版 1 → 版 2 と、直しの出所）。
   - 5 行目（先に見た物）：版の字ではないが、頭の中の来歴の直し。判定の紙の 35 組の外。「V 検証のこの票の紙は、版 1 を出すまで開いていない（版 2 で、独立の答えと判定の字を足した）」。中身の当否は確かめていない。
3. **当てた後の壊れ**：台本で、20 字を超える行の重複、表の列数（縦棒の数）、行ごとの逆引用符・括弧・太字の対を見て、出た物は無い。版 2 を頭から通して読み、途切れと式・項の番号の食い違いは見つけなかった。仮定の並び（1 行目の結論、(2d)、気づき 4、7 節）で (離)(往) が片方だけの所も無い（1 節の表の (往) だけの行は、下の側の話で、足りない字ではない）。

## 3. 指摘と、替える字（元は版 2 の字で、各 1 か所）

- **Minor 1（指す向きが逆）**：2 節の (局 K) の行が「下の χ の行」と言うが、χ の行は同じ 2 節の**上**（置き）に在る。出所は判定の紙の (1b)。
  元：`数え（下の χ の行）に使う。`
  新：`数え（上の χ の行）に使う。`
- **Minor 2（往復の和の書き落とし）**：1 節の「芯」は「残りは……誤差（散逸・捨てた分・曲線）」だけ、と言い切り、同じ項の後ろで往復の和が残ると言う。1 節の表は「と『往復の和』だけ」と書いている。出所は判定の紙の (1i)。
  元：`（散逸・捨てた分・曲線）」だけ。1 つの角を`
  新：`（散逸・捨てた分・曲線）」と、往復の和だけ。1 つの角を`

参考（件数に入れない）：(往) の仮定の行、(1b) の足しの行、(3a) の足しの文は、式が逆引用符で囲まれていない（判定の紙の字のまま）。表示の上の壊れは、字の上では見つけなかった（画面での表示は見ていない）。

## 4. 判定の紙を機械で当てる時の読み（自分で決めた物）

判定の紙の囲みには、字のままでは引けない所が在る。次の読みで 35 組が当たった。

- 一重の逆引用符で囲んだ字の中に逆引用符が在る所（(1e) など）は、外側の 1 組だけを外す。
- 二重の囲みは、内側の両端の空白を 1 つずつ外す（片側だけの空白が在る所は、Markdown の規則のままだと版 1 に当たらない）。
- (1f) の新は、囲みの外の「（P″ ＝……）」まで含めて、版 1 の囲みごと置き換える。
- (1b) は「改行して次の 2 行」を足し、(4c) は 2 行を前に足して元の字を続ける。

## 5. 版、確かめた所、言えない事

- 読んだ版：上の 3 つの commit。
- 自分で確かめた：全文の一致と差（台本）、2 節 3 の機械の項目（台本）、指摘の 2 か所（目）。読んだだけ：版 2 の文の通し読み、判定の紙。
- 言えない事：判定の字そのものと版 2 の内容の当否（引き直していない）。1 行目の投稿の番号 2 つと、5 行目の来歴。画面での表示。「壊れが無い」は、上の台本の項目と通し読み 1 回の範囲。
- 独立でない所：判定の紙と同じ V 検証の役の照らし。
- 計算の台帳：名は `V-1080d-*`。実行はどれも短い字の処理だが、**申告したコア時間の合計が、票の上限 0.1 を超えた**（台本の直しで 6 回流し直し、申告は計約 0.13）。

## 6. 台本と命令

版 1・版 2・判定の紙を `git show <版>:<path>` で作業用の場所の `v1.md`・`v2.md`・`h.md` に取り、次を台帳の `run` で流す（`python -I -B apply.py <場所>`）。下は最後に流した形。

```python
import sys, re, difflib
d = sys.argv[1]
r = lambda n: open(f"{d}/{n}", encoding="utf-8").read()
v1, v2, h = r("v1.md"), r("v2.md"), r("h.md")
s4 = h[h.index("\n## 4. "):h.index("\n## 5. ")]
s7 = h[h.index("\n## 7. "):]

def unq(x):
    x = x.strip(" 　\n")
    n = 2 if x.startswith("``") and x.endswith("``") else 1
    assert x.startswith("`" * n) and x.endswith("`" * n), x
    x = x[n:-n]
    if n == 2:  # padding space next to an inner backtick (either side)
        if x.startswith(" "): x = x[1:]
        if x.endswith(" "): x = x[:-1]
    return x

def items(sec, name):
    L = sec.split("\n")
    res, lab = [], "?"
    for i, l in enumerate(L):
        m = re.search(r"元(?:（4 節の \(4c\) の「新」の 2 行目の中）)?：(?=`)", l)
        for q in re.finditer(r"\((?:[1-7][a-r]′?|m7)\)|^[1-6]\. \*\*", l[:m.start()] if m else l):
            lab = q.group()
        if not m: continue
        rest = l[m.end():]
        if "新：" in rest:
            o, n = rest.split("新：", 1); j = i
        else:
            o = rest; j = i + 1
            assert L[j].lstrip().startswith("新："), L[j]
            n = L[j].lstrip()[2:]
        old = unq(o)
        if n.startswith("次の 2 行を前に足し"):
            new = unq(L[j+1]) + "\n" + unq(L[j+2]) + "\n" + old
        elif "改行して次の 2 行" in n:
            new = "\n".join([unq(n.split(" 改行して")[0]), unq(L[j+1]), unq(L[j+2])])
        elif n.startswith("`‖q₂ − P″q₁‖"):
            old, new = "`" + old + "`", n.strip()
        else:
            new = unq(n)
        res.append((f"{name}:{lab}", old, new, 0, 0))
    return res

a4, a7 = items(s4, "4節"), items(s7, "7節")
print("items", len(a4), len(a7))
cur, bad = v1, []
for lab, old, new, used, total in a4 + a7:
    c = cur.count(old); c1 = v1.count(old)
    print(f"{lab}\tv1={c1}\tat_apply={c}\tspans_used={used}/{total}\told={len(old)}\tnew={len(new)}")
    if c != 1: bad.append((lab, c, old))
    if c >= 1: cur = cur.replace(old, new, 1)
print("BAD", bad)
open(f"{d}/applied.md", "w", encoding="utf-8").write(cur)
print("identical", cur == v2)
sys.stdout.writelines(difflib.unified_diff(cur.splitlines(True), v2.splitlines(True), "applied", "v2", n=0))

# structure checks on v2
L = v2.split("\n")
dup = {}
for i, l in enumerate(L, 1):
    if len(l) > 20 and not l.startswith("|--"):
        dup.setdefault(l, []).append(i)
print("duplines", [v for v in dup.values() if len(v) > 1])
prev = None
for i, l in enumerate(L, 1):
    if l.startswith("|"):
        n = len(re.findall(r"(?<!\\)\|", l))
        if prev and n != prev: print("table col mismatch", i, n, prev)
        prev = n
    else: prev = None
    if l.count("`") % 2: print("odd backtick", i)
    for o, c in ("（）", "()", "「」", "[]", "{}", "〔〕"):
        if l.count(o) != l.count(c): print("paren", i, o, l.count(o), l.count(c))
    if l.count("**") % 2: print("odd bold", i)
for w in ["往復", "ζ′", "ζ̂′", "χ", "(往)", "(離)", "食い違う（角", "τh²", "散逸"]:
    print(w, [(i, l.count(w)) for i, l in enumerate(L, 1) if w in l])
```
