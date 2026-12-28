import difflib, re, subprocess, sys

W = sys.argv[1]
OLD, NEW = "41c83a92f73a2932e521b8f260586c0a64e33264", "afa2c8b12647d639945d90722d71ff13b49e1007"


def show(spec):
    return subprocess.check_output(["git", "-C", W, "show", spec]).decode()


old = show(OLD + ":design/checks/1029_kappa.md")
new = show(NEW + ":design/checks/1029_kappa.md")
v = show("a946b6e2eb95454f190f27f0948cdf0339bf8be9:design/checks/V_1029.md")
sec = v[v.index("\n## 指摘"):v.index("\n## 足した問い")]
parts = re.split(r"\n(?=### |\d\. )", sec)


def part(head):
    return [p for p in parts if p.startswith(head)][0]


def quotes(p):
    out, cur = [], []
    for line in p.split("\n") + [""]:
        s = line.strip()
        if s.startswith(">"):
            cur.append(s[1:].strip())
        elif cur:
            out.append("\n".join(cur).strip().strip("`") if len(cur) == 1 and cur[0].startswith("`|") else "\n".join(cur))
            cur = []
    return out


def inline(p):
    # 「直す字…：」の次の行にある `…` の 1 行
    lines = [l.strip() for l in p.split("\n")]
    return [l[1:-1] for l in lines if l.startswith("`") and l.endswith("`")]


M = quotes(part("### Major 1"))
m1 = quotes(part("1. "))
fix = {
    "Maj-row": M[0].strip("`"),
    "Maj-bullet": M[1].strip("`"),
    "Maj-split": M[2].strip("`"),
    "Maj-post": M[3].strip("`"),
    "m1": m1[0].strip("`").split("（続きは今の字）")[0].rstrip(" …").rstrip(),
}
for n in range(2, 8):
    fix["m%d" % n] = quotes(part("%d. " % n))[0].strip("`")


def bare(s):
    return s.replace("`", "")


print("== 1. 直す字（囲みの ` を除いて照らす） ==")
for k, f in fix.items():
    if k == "Maj-post":
        continue
    g = f.rstrip()
    if k == "m1":
        g = g[: g.rindex("Φ^{−++}(τ, x_n) =") + len("Φ^{−++}(τ, x_n) =")]
    n = bare(new).count(bare(g))
    exact = new.count(g)
    print(k, "len", len(g), "bare", n, "exact", exact)


def line_of(text, start):
    return [l for l in text.split("\n") if l.startswith(start)][0]


def rep(t, a, b):
    assert t.count(a) == 1, (a, t.count(a))
    return t.replace(a, b)


def span(t, a, b):
    i = t.index(a)
    return t[i:t.index(b, i)]


# 直す字だけを旧版に当てた「あるべき版」
e = old
r = line_of(e, "| 位置の分 |")
e = rep(e, r + "\n", r + "\n" + fix["Maj-row"] + "\n")
e = rep(e, line_of(e, "- `τ ≍ h²` で κ_y"), fix["Maj-bullet"])
e = rep(e, span(e, "だから大きさは、2 つ目の分け", "`F_û(z)"), fix["Maj-split"])
i = e.index("(5) *替わる歩*")
j = e.index("Φ^{−++}(τ, x_n) =", i) - 1  # 直前の ` は残す
f1 = fix["m1"][: fix["m1"].rindex("Φ^{−++}(τ, x_n) =")].rstrip("` ")
e = e[:i] + f1 + e[j:]
p = line_of(e, "**置き**：表の印を")
e = rep(e, p, p + fix["m2"])
e = rep(e, "(H1)(H2)：#1033 の 3 節。", fix["m3"])
r = line_of(e, "| (H3) 跳びの行の階数")
c = r.split("|")
c[3] = c[3].rstrip() + "。" + fix["m4"] + " "
e = rep(e, r, "|".join(c))
e = rep(e, "0 でなくすのは外力の分", "0 でなくすのは外力の分。" + fix["m5"].rstrip("。"))
e = rep(e, span(e, "r^前・r^後 は、#1034", "**見つけた分が"), fix["m6"] + "。")  # 消した旧い文の句点は残す
e = rep(e, span(e, "位置の分・Q・Q_M・B・則の外れの項は全部 0 で", "Θ が在っても"), fix["m7"])

for label, a, b in (("囲みを除く", bare(e), bare(new)), ("囲みも含む", e, new)):
    print("== 2. あるべき版との残りの差：" + label + " ==")
    al, bl = a.split("\n"), b.split("\n")
    for tag, i1, i2, j1, j2 in difflib.SequenceMatcher(None, al, bl, False).get_opcodes():
        if tag == "equal":
            continue
        x, y = "\n".join(al[i1:i2]), "\n".join(bl[j1:j2])
        for t, a1, a2, b1, b2 in difflib.SequenceMatcher(None, x, y, False).get_opcodes():
            if t != "equal":
                print("新 %d 行" % (j1 + 1), t, repr(x[a1:a2]), "->", repr(y[b1:b2]), "| 前後:", repr(y[max(0, b1 - 15):b2 + 15]))

body = subprocess.check_output(["gh", "api", "repos/t0m0h1r0/ccd-two-phase/issues/comments/8155058085", "--jq", ".body"]).decode()
print("== 3. 投稿の行 ==")
print("bare", bare(body).count(bare(fix["Maj-post"])), "exact", body.count(fix["Maj-post"]))
for l in body.split("\n"):
    if l.startswith("| 1 いつ"):
        print(repr(l))
print(repr(fix["Maj-post"]))
