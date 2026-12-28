"""#965 の B1 の読み：keiki.jsonl から、固定の表 V_965_kotei.md（e105f79a）の 4.2〜4.4 の表を作る。
  b1_yomi.py 置き場（b1.sh の 965_b1） 出力の場所 --hyo 表の版（40 字）     本の読み。開く前に require_open(表の版, "965-B1")
  b1_yomi.py 置き場 出力の場所 --tameshi                                  この置き場の _out/ の中の作り物だけ
mon.py が 1 格子でも出口 1 なら（走りが止まった時を含む）、3 格子とも値を開かない（P 統括の決め 8137439548。表の 4.1 節の順 3 の「残りの格子は書く」は使わない）。
出力：出力の場所/yomi.json・yomi.md。画面には written だけ。合否の線は無い。"""
import hashlib, json, math, os, sys
sys.dont_write_bytecode = True; HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); import hiraku
NEAR = 1e-13      # mon.py の線（固定の表で固定）
R0 = .26
# 4.3 節の「見込みの上の端」（N = 24・36・48）
B1 = (4.3e-14, 9.6e-14, 1.7e-13); B3 = (1.9e-13, 4.4e-13, 7.8e-13); B4 = (9.5e-14, 2.1e-13, 3.8e-13); B56 = (5.6e-13, 1.3e-12, 2.2e-12)
B7A = (2.3e-9, 4.5e-10, 1.4e-10); B7B = (9.2e-14, 2.1e-13, 3.7e-13); B89 = (1e-12, 1e-12, 1e-12); B10 = (.0096, .091, .41)
FOOT = "3 格子・置き方 1 つ・密度比 100 の値。`ω`・`ω′` は評価し直し、`ε` は Newton 1 回分の**見積もり**で、上界でない。丸めより下は読まない。"
def unreadable(q):
    """反復の印（it）から、Θ の中の量が読めない歩か。mon.py の ⑧ と同じ規則"""
    for p in "LH":
        i = q["it"][p]; marks = i["one_pts"] + i["one_curve"] + i["offset"]; nr = i["near"]
        if not all(v[0] for v in marks) or (nr["calls"] and not nr["last_max"] <= NEAR): return True
    return False
def read_grid(f, N, M, code):
    """1 格子の keiki.jsonl → 行の一覧。M は歩の数（試しでは None）"""
    L = [json.loads(l) for l in open(f)]; head, S = L[0]["head"], L[1:]
    if head["N"] != N or [q["k"] for q in S] != list(range(1, len(S) + 1)) or not S or (M and len(S) != M): raise SystemExit(f"b1_yomi: N = {N}: head or step numbers")
    off = [q["k"] for q in S if unreadable(q)]
    if bool(off) != (code == 3): raise SystemExit(f"b1_yomi: N = {N}: the marks in keiki.jsonl and the exit number of mon.py disagree")
    empty = [q["k"] for q in S if not all(q["theta_pts"][p] for p in "LH")]; tau = head["tau"]; j = list(hiraku.GRIDS).index(N); lim = .1/N**4
    one = lambda c, fld=None: math.fsum((q[c][fld] if fld else q[c])[p][0] for q in S for p in "LH")      # [n, m] の n を、相と歩で足す
    many = lambda c: math.fsum(v[0] for q in S for p in "LH" for v in q[c][p])                            # 回ごとの [n, m] の n を、回・相・歩で足す
    rows = []
    def add(name, col, value, bound=None, word=True, th=False, bound_text=None):
        if not (th and off) and not math.isfinite(value): raise SystemExit(f"b1_yomi: N = {N}: a sum is not finite ({name})")
        r = dict(row=name, column=col, value=value, per_lim=value/lim, bound=bound_text or bound, word="", steps=[])
        if th and off: r.update(value=None, per_lim=None, word="読めない", steps=off)
        else:
            w = []
            if word:
                if value == 0: w.append("この評価で 0")
                elif bound is not None: w.append("見込みの大きさの内" if value <= bound else f"見込みより大きい（上の端の {value/bound:.3g} 倍）")
            if col != "hat" and value > lim: w.append("目安 .1h⁴ を超えた")
            r["word"] = "／".join(w)
        rows.append(r); return value
    half = add("B-1 ω 半歩", "run", one("half", "run"), B1[j]); add("B-1 ω 半歩", "hat", one("half", "hat"), word=False)
    full = add("B-2 ω 全歩", "run", one("full", "run"), B1[j]); add("B-2 ω 全歩", "hat", one("full", "hat"), word=False)
    b3 = add("B-3 ω Θ の中", "—", many("theta_pts"), B3[j], th=True)
    add("B-4 ω^Γ", "run", one("gamma", "run"), B4[j]); add("B-4 ω^Γ", "hat", one("gamma", "hat"), word=False)
    b5 = add("B-5 ω′", "—", many("theta_curve"), word=False, th=True); b6 = add("B-6 ε", "—", many("eps"), word=False, th=True)
    g = max(math.sqrt(q["len"][p]/(2*math.pi*R0)) for q in S for p in "LH")
    a = add("B-7 (a) j_stop", "—", one("j_stop"), B7A[j]*g, th=True); b = add("B-7 (b) eps_last", "—", one("eps_last"), B7B[j], th=True)
    for i, name in ((0, "B-8 ϖ 法線"), (1, "B-9 ϖ 接線")):
        add(name, "run", math.fsum(q["varpi"]["run"][i] for q in S), B89[j]); add(name, "hat", math.fsum(q["varpi"]["hat"][i] for q in S), word=False)
    z = [q["z_mid"][0] + q["z_end"][0] + (q["z_0"][0] if q["k"] == 1 else 0.) for q in S]
    add("B-10 S(z)（併記。足さない）", "—", math.sqrt(math.fsum(v*v for v in z)/tau) + math.fsum(z), word=False, bound_text=f"公開済み {B10[j]}×.1h⁴")
    add("和 ω（B-1＋B-2＋B-3）", "run", half + full + b3, word=False, th=True)
    add("和 ω^Θ（B-5＋B-6）", "—", b5 + b6, B56[j], th=True)
    add("和 j^止（B-7 の (a)＋(b)）", "—", a + b, word=False, th=True)
    return dict(N=N, M=len(S), tenth_h4=lim, g=g, mon_exit=code, unreadable_steps=off, empty_theta_steps=empty, rows=rows, sha256=hashlib.sha256(open(f, "rb").read()).hexdigest(), head_sha256={k: head.get("sha256", {}).get(k) for k in ("r2move.py", "r3g.py", "fastpy.py")})
def markdown(o):
    f = lambda v: "—" if v is None else v if isinstance(v, str) else f"{v:.3g}"
    t = ["# #965 B1 の読み（固定の表 4.2〜4.4 節）", "", f"表の版：{o['hyo']}" if o["hyo"] else "**試し（自作の作り物）。本の値ではない。**", "", FOOT, ""]
    for q in o["grids"]:
        t += [f"## 格子 {q['N']}（{q['M']} 歩、mon.py の出口 {q['mon_exit']}、`.1h⁴` ＝ {q['tenth_h4']:.3g}）", "", f"重ね直しが 0 回の歩の数：{len(q['empty_theta_steps'])}。届かない歩の数：{len(q['unreadable_steps'])}。", "", "| 行 | 列 | 値 | `.1h⁴` の何倍 | 見込みの上の端 | 語 | 読めない歩 |", "| --- | --- | --- | --- | --- | --- | --- |"]
        t += [f"| {r['row']} | {r['column']} | {f(r['value'])} | {f(r['per_lim'])} | {f(r['bound'])} | {r['word']} | {' '.join(map(str, r['steps']))} |" for r in q["rows"]] + [""]
    return "\n".join(t) + "\n"
def main(a):
    a = list(a); toy = "--tameshi" in a; a = [w for w in a if w != "--tameshi"]; hyo = None
    if "--hyo" in a and a.index("--hyo") + 1 < len(a): i = a.index("--hyo"); hyo = a[i + 1]; del a[i:i + 2]
    if len(a) != 2 or toy == bool(hyo): raise SystemExit(__doc__)
    okiba, out = os.path.abspath(a[0]), a[1]; files = {N: os.path.join(okiba, "out", f"b{N}", "keiki.jsonl") for N in hiraku.GRIDS}
    if toy:
        if not hiraku.mine([okiba, os.path.join(okiba, "exit.tsv"), *files.values()]): raise SystemExit("b1_yomi: --tameshi is for made-up files under _out only; NOT OPENED")
    else: hiraku.permit(hyo, "965-B1")      # 何を開くより前
    codes = hiraku.check_b1(okiba, not toy)      # 3 格子とも通らなければ、ここで終わる
    o = dict(hyo=hyo, grids=[read_grid(files[N], N, None if toy else M, codes[N]) for N, M in hiraku.GRIDS.items()])
    os.makedirs(out, exist_ok=True)
    with open(os.path.join(out, "yomi.json"), "x") as f: json.dump(o, f, ensure_ascii=False, indent=1, allow_nan=False)
    with open(os.path.join(out, "yomi.md"), "x") as f: f.write(markdown(o))
    print("written")
if __name__ == "__main__": main(sys.argv[1:])
