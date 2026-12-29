"""D(t) の部分（d_g7a.py。791bedce の物と同じ字）の試し。作った状態だけ（格子 24 と 36 の状態を数個）。使う数は試しの中で決めた物。
  tameshi_d_g7a.py         ：手の答えと比べる、セルのずらし、外れの形
  tameshi_d_g7a.py --terasu ：走りと同じ組み方の空間（crest/step の RM.space ＋ fastA、格子 24）と、点・節点の番号・点での速度を比べる（環境変数 N NC を自分で置く）"""
import os, sys, time, tempfile, shutil, numpy as np; HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
TERASU = "--terasu" in sys.argv
if TERASU: os.environ.update(N="24", NC="16", RHO="1e-3", RV="1", M="320", NTH="4096", CASE="tgs", WT="mass", PAD="1", NGQ="12", NGCT="24", XCROSS="1", R2DROPN="1", FINALPROJ="ne", R2ETA="0", SHIFT="0")
import d_g7a as DG
from t4 import pphi
kazu = [0, 0]
def tsuji(na, ok, *w): kazu[0 if ok else 1] += 1; print("通る" if ok else "外れ", na, *w, flush=True)
def en(N, f=lambda t: 0*t, ctr=.5 + .5j, Rr=.26):
    n = 2*N//3; t = 2*np.pi*np.arange(n)/n; return np.linalg.solve(np.stack([pphi(np.arange(n)*1. - m, n) for m in range(n)], 1), ctr + (Rr + f(t))*np.exp(1j*t))
def kakari(c, N, uL, uH, extra=0.):
    """相ごとに一様な速度（L は流れの関数を 1 次に、H は定数で）＋ 両相の滑らかな流れの関数 extra sin(2 pi x) sin(2 pi y)"""
    K = DG.Kuukan(c, N); y = np.zeros(K.ndof); g = np.arange(N)/N; X, Y = np.meshgrid(g, g, indexing="ij")
    for p, u in (("L", uL), ("H", (0, 0))): l = K.lut[p]; m = l >= 0; y[K.off[p] + l[m]] = (N*0 + 1)*(u[0]*Y - u[1]*X + extra*np.sin(2*np.pi*X)*np.sin(2*np.pi*Y))[m]
    y[-2:] = uH; return y, K
def zurasu(c, y, K, d, N):
    """同じ状態を、セルの整数 d だけ左・下へ"""
    Q = DG.Kuukan(c - complex(*d)/N, N); o = np.zeros(Q.ndof); o[-2:] = y[-2:]
    for p in "LH":
        a = np.roll(K.lut[p], (-d[0], -d[1]), (0, 1)); m = Q.lut[p] >= 0; assert (a[m] >= 0).all() and Q.ndof == K.ndof; o[Q.off[p] + Q.lut[p][m]] = y[K.off[p] + a[m]]
    return c - complex(*d)/N, o, np.array(d)
def main():
    rho, ga, Rr, z = dict(L=1e-3, H=1.), .1, .26, np.zeros(2, int); N = 24
    c0 = en(N); y0, K0 = kakari(c0, N, (1.2, .6), (1.2, .6)); A = DG.Nashi(c0, y0, z, N); SL, SH = (A.K.pts[p][2].sum() for p in "LH")
    tsuji("面積（点の重みの和）", abs(SL/np.pi/Rr**2 - 1) < 1e-5 and abs(SL + SH - 1) < 1e-12, f"{SL/np.pi/Rr**2 - 1:.1e}")
    tsuji("一様な速度の再現", all(max(abs(A.p[p][5][0] - 1.2).max(), abs(A.p[p][5][1] - .6).max()) < 1e-12 for p in "LH"))
    d, s, l = DG.D(A, c0, y0, z, rho, ga, Rr); tsuji("同じ状態なら 0", abs(d) < 1e-24)
    y1, _ = kakari(c0, N, (1.2 + 3e-3, .6), (1.2, .6 - 2e-3)); d, s, l = DG.D(A, c0, y1, z, rho, ga, Rr); w = .5*(1e-3*9e-6*SL + 4e-6*SH); tsuji("一様な差の面の分（手の答え）", abs(d/w - 1) < 1e-9 and abs(l) < 1e-20, f"{d/w - 1:.1e}")
    for m, e in ((2, 1e-4), (3, 1e-4), (1, 1e-4)):
        c1 = en(N, lambda t: e*np.cos(m*t + .3)); y1, K1 = kakari(c1, N, (1.2, .6), (1.2, .6)); d, s, l = DG.D(A, c1, y1, z, rho, ga, Rr); w = ga/2*e*e*np.pi*(m*m - 1)/Rr; q = ga/2*e*e*np.pi/Rr
        tsuji(f"ゆがみ {m} つ山の線の分（手の答え）", abs(l - w) < 8e-3*max(w, q), f"差 {(l - w)/max(w, q):.1e}")
    c1 = en(N, lambda t: 1e-3*np.cos(2*t)); y1, K1 = kakari(c1, N, (1.21, .6), (1.2, .59), 1e-4); d = DG.D(A, c1, y1, z, rho, ga, Rr)[0]
    for k in ((3, 1), (-2, 4)): e = DG.D(A, *zurasu(c1, y1, K1, k, N), rho, ga, Rr)[0]; tsuji(f"乱れつきだけ cells = {k}：D は同じ", abs(e/d - 1) < 1e-11, f"{e/d - 1:.1e}")
    a = zurasu(c0, y0, K0, (3, 1), N); e = DG.D(DG.Nashi(*a, N), c1, y1, z, rho, ga, Rr)[0]; tsuji("無しだけ cells = (3, 1)：D は同じ", abs(e/d - 1) < 1e-9, f"{e/d - 1:.1e}")
    q = list(zurasu(c1, y1, K1, (1, 0), N)); q[2] = z
    try: e = DG.D(A, *q, rho, ga, Rr)[0]; tsuji("cells を書かないと、D が合う幅 1e-3 の 100 倍より替わる（効く事）", abs(e/d - 1) > .1, f"{e/d:.1e} 倍")
    except DG.Kake as x: tsuji("cells を書かないと出せない（効く事）", True, x)
    try: DG.D(A, c1, y1[:-1], z, rho, ga, Rr); tsuji("係数が 1 つ足りない", False)
    except DG.Kake: tsuji("係数が 1 つ足りない → 欠け", True)
    T = tempfile.mkdtemp(prefix="tmp_d_", dir=HERE)
    try:
        def oku(n, k, c, y, m): os.makedirs(f"{T}/{n}", exist_ok=True); np.savez(f"{T}/{n}/s_{k:03d}.npz", c1=c, y1=y, cells=m)
        for k in range(3): oku("nise_P0", k, c0, y0, z); oku("nise_PS", k, c1, y1*(1 + k), z); oku("nise_PL", k, c1, y1, z)
        os.remove(f"{T}/nise_PL/s_001.npz"); oku("nise_PN", 0, c1, np.r_[np.nan, y1[1:]], z); oku("nise_PK", 0, c1, y1, z); open(f"{T}/nise_PK/s_001.npz", "wb").write(b"PK\x03\x04kowareta"); r = lambda **k: DG.retsu(f"{T}/nise_P0", {n: f"{T}/nise_{n}" for n in ("PS", "PL", "PN", "PK")}, N, 2, rho, ga, Rr, **k); o = r()
        tsuji("並び：そろった走りだけ 3 歩", len(o["PS"]) == 3 and abs(o["PS"][0]/d - 1) < 1e-12 and o["PS"][2] > o["PS"][1]); tsuji("状態が欠けた → 欠け", isinstance(o["PL"], DG.Kake)); tsuji("状態に NaN → 有限でない", isinstance(o["PN"], DG.HiYuugen)); tsuji("状態が壊れた → 欠け", isinstance(o["PK"], DG.Kake))
        os.remove(f"{T}/nise_P0/s_002.npz"); o = r(); tsuji("無しの状態が欠けた → 比べる走りの欠け", isinstance(o["PS"], DG.Kake))
    finally: shutil.rmtree(T)
    for N in (24, 36):
        c0, c1 = en(N), en(N, lambda t: 1e-3*np.cos(2*t)); y0, y1 = kakari(c0, N, (1.2, .6), (1.2, .6))[0], kakari(c1, N, (1.2, .6), (1.2, .6))[0]; t = time.process_time(); A = DG.Nashi(c0, y0, z, N); a = time.process_time(); DG.D(A, c1, y1, z, rho, ga, Rr); print(f"秒（格子 {N}、CPU）：無しの状態 1 つ {a - t:.2f}、乱れつき 1 つ {time.process_time() - a:.2f}")
def terasu():
    import fastA, r3t as T, r3o2 as D; RM, T3, N = D.RM, D.T3, 24; rng = np.random.default_rng(980)
    for i, c in enumerate((en(N), en(N, lambda t: 2e-3*np.cos(3*t + .4), .5131 + .4873j))):
        S = RM.space(c)["S"]; K = DG.Kuukan(c, N); tsuji(f"形 {i}：点・重みがビットで同じ", all(np.array_equal(a, b) for p in "LH" for a, b in zip(S.pts[p], K.pts[p]))); tsuji(f"形 {i}：節点の番号・始まり・数が同じ", K.ndof == S.ndof and all(np.array_equal(S.lut[p], K.lut[p]) and S.off[p] == K.off[p] for p in "LH"))
        y = rng.standard_normal(S.ndof); A = DG.Nashi(c, y, np.zeros(2, int), N); e = max(np.abs(np.array(T3.vel(S, p, y, *K.pts[p][:2])[:2]) - np.array(A.p[p][5])).max()/np.abs(np.array(A.p[p][5])).max() for p in "LH"); tsuji(f"形 {i}：点での速度が同じ", e < 1e-13, f"{e:.1e}")
if __name__ == "__main__": terasu() if TERASU else main(); print(f"試し：通る {kazu[0]}、外れ {kazu[1]}"); sys.exit(bool(kazu[1]))
