"""#1044 の判別の試験：残した状態 s_002 から 3 歩目を 1 度だけ始め、重ね直しの写し Θ の反復の列（相ごと・写しごと）だけを書く。線と読みは SHIKEN.md。theta1044.sh から流す。
theta1044.py OUT/名 状態のファイル --hyou 表の版（40 字の SHA）
順：①この台本と SHIKEN.md が、表の版の commit の字と同じか ②main の許しの行（tools/ops/open_gate.py） ③状態を読む ④Θ の手前まで 1 度 ⑤標本の数ごと・相ごとに Θ の列 ⑥歩を終えずに止まる。
歩の台本と停止の線（stop.py の線と、写し 6 回まで）は替えない。替えるのは、像の曲線の標本の数（r3r_d.NTH）だけ。出すのは、線・列・語だけ。例外の時は型の名だけ。"""
import sys, os, math, subprocess
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(HERE + "/../../.."); FILES = ("theta1044.py", "theta1044.sh", "SHIKEN.md"); KUMI = "1044-theta"
TAISHO, TOMARI = "MA_h_36_1", "MA_h_36_2"; K = 2                                   # 状態の歩。計算するのは K + 1 = 3 歩目
KIROKU = dict(L=[5.69e-07, 6.42e-13], H=[4.58e-07, 4.45e-13]); TOMATTA, KAI = 1.23e-11, 6      # kekka.md 2 節の表（開いた欄）
AU, HAN, HAYAI, FUE = .01, .5, 2, 1.5                                                # 線：合う幅、半分、底に着く写しの回数、増えたと言う比
class Owari(Exception): pass
def git(*a): return subprocess.run(["git", "-C", ROOT, *a], capture_output=True, env=dict(os.environ, GIT_OPTIONAL_LOCKS="0"))
def onaji(hyou):
    """表の版が 40 字の SHA で、この 3 つのファイルがその版の字と同じか"""
    if len(hyou) != 40 or set(hyou) - set("0123456789abcdef"): return False
    for f in FILES:
        r = git("show", f"{hyou}:design/checks/1044_tomari/{f}")
        if r.returncode or r.stdout != open(f"{HERE}/{f}", "rb").read(): return False
    return True
def retsu(stop, call):
    """call（写し 1 本）の列。線に届かずに止まった時も、stop.py が残した列を取る（線も回数も替えない）"""
    try: call()
    except RuntimeError as e:
        if not str(e).startswith("stop line not reached: theta "): raise
    return [float(v) for v in stop.LOG["theta_it"][-1]]
def ippo(Q, stop, f, ms):
    """{標本の数: {相: 列}}。Θ の手前までは 1 度だけ。歩は終えない"""
    import numpy as np
    D, T3 = Q.D, Q.T3; q = np.load(f); P, y, cells = Q.RM.space(q["c1"]), q["y1"], q["cells"]; stop.LOG.clear(); D.RESID.clear(); P, y, cells = Q.home(P, y, cells); Q.CELLS[:] = cells
    D.ZEX.update(z=Q.z0 + K*Q.TAU*complex(*Q.U) - complex(*cells)/Q.N, t=K*Q.TAU); D.STAGE.update(t=(K + .5)*Q.TAU, z=D.ZEX["z"], save=""); o = {}; moto, nth = T3.fit_theta, T3.NTH
    def hakaru(Sm, ph, ym, c0, c1, tau, X, Z):      # 点の組は列に入らないので、1 点だけを通す
        for m in ms: T3.NTH = m*Q.NC; o[m] = {p: retsu(stop, lambda: moto(Sm, p, ym, c0, c1, tau, X[:1], Z[:1])) for p in "LH"}
        raise Owari
    T3.fit_theta = hakaru
    try: T3.step(P, y, Q.A0, K*Q.TAU)
    except Owari: pass
    finally: T3.fit_theta, T3.NTH = moto, nth
    return o
au = lambda x, w: math.isfinite(x) and abs(x/w - 1) <= AU
def taisho(o):
    """対照：記録の列と合うか"""
    a = o[64]; return all(len(a[p]) == len(KIROKU[p]) and all(map(au, a[p], KIROKU[p])) for p in "LH")
def katachi(r):
    b = min(r[1:]); i = r.index(b)
    if all(y <= HAN*x for x, y in zip(r, r[1:])): return "毎回 1/2 以下に減り続けた", b, i
    if i > HAYAI: return "どれにも当たらない", b, i
    return ("1 度下がってから増えた" if r[-1] >= FUE*b else "底に張り付いた"), b, i
def yomu(o, t):
    """止まった本の語。SHIKEN.md 3 節の順"""
    a = o[64]; p = next((p for p in "LH" if not a[p][-1] <= t), None)
    if p is None or len(a[p]) != KAI + 1 or not au(a[p][-1], TOMATTA): return "①へ戻る（64 点で、記録の止まり方が再び出ない）。ほかの行は読まない"
    if not all(math.isfinite(x) for m in o for q in o[m].values() for x in q): return "⑤ 分けられない（有限でない数）"
    k, b, i = katachi(a[p]); c, d = o[128][p], o[256][p]; bc, bd = min(c[1:]), min(d[1:]); tc, td = c[-1] <= t, d[-1] <= t; s = f"相 {p}、64 点の列は「{k}」、底の比 128/64 = {bc/b:.3f}・256/64 = {bd/b:.3f}、線に届いたか 128 点 {tc}・256 点 {td}"
    if k.startswith("毎回"): return "② 減り続ける途中（" + s + "）"
    if i <= HAYAI and td and bc <= HAN*b and (tc or bd <= HAN*bc): return "標本の底（" + s + "）"
    if i <= HAYAI and not tc and not td and all(HAN <= q/b <= 1/HAN for q in (bc, bd)): return "標本の底ではない（" + s + "）"
    return "⑤ 分けられない（どの形にも当たらない：" + s + "）"
def main(out, f, hyou):
    name = os.path.basename(out.rstrip("/"))
    if not onaji(hyou): print("止めた：表の版と、台本か紙の字が違う"); return 3
    sys.path.insert(0, ROOT); from tools.ops.open_gate import require_open; require_open(hyou, KUMI); sys.path.remove(ROOT)      # 許しの行が無ければ、ここで終わる
    try:
        sys.path.insert(0, os.environ["KI"] + "/design/checks/980_dai"); import run980 as Q, stop, numpy as np
        np.seterr(all="ignore"); Q.prepare(name); assert Q.T3.NTH == 64*Q.NC; o = ippo(Q, stop, f, (64,) if name == TAISHO else (64, 128, 256)); t = stop.line("theta")
        print(f"{name} 3 歩目 線 {t:.4e}")
        for m in o: [print(f"  {m} 点 {p}：" + " ".join(f"{x:.4e}" for x in o[m][p])) for p in "LH"]
        if name == TAISHO: ok = taisho(o); print("対照：" + ("合う" if ok else "合わない。ほかの行は読まない（止まった本は流さない）")); return 0 if ok else 4
        if name == TOMARI: print("語：" + yomu(o, t))
        return 0
    except BaseException as e: print(f"止めた：{type(e).__name__}（中身は出さない）"); return 3
if __name__ == "__main__":
    a = sys.argv[1:]
    if len(a) != 4 or a[2] != "--hyou": print("使い方：theta1044.py OUT/名 状態のファイル --hyou 表の版"); sys.exit(2)
    sys.exit(main(a[0], a[1], a[3]))
