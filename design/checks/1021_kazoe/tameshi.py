"""道具の試し（作り物だけ。票の F~ - F は作らず、出さない）。tameshi.py 作業の場所
1 閉じた式：別の円（中心 .45, .57、半径 .2）で、U を scipy の常微分方程式の解と、t = 0 の F を Bessel の式と、t > 0 の F を倍精度の線積分と比べる。
2 seki.py と yomu.py：F の中の値に決めた外れを足した作り物の荷重で、決めた q が出る。どの照らしも、壊した作り物で外れる。値のファイルは外れた時に出ない。
3 語の表：作った q̲・q̄ で、どの行にも当たる。"""
import sys, os, json, copy, math, numpy as np
from fractions import Fraction as Fr
from scipy.integrate import solve_ivp
import kukan as I, seki, yomu
from kukan import mid, rad, q
W = sys.argv[1]; os.makedirs(W, exist_ok=True); bad = []
def say(n, v): print(n, "通った" if v else "落ちた", flush=True); bad.extend([] if v else [n])
cx, cy, r = .45, .57, .2; S = I.Setting(64, 60, 200, Fr("0.45"), Fr("0.57"), Fr("0.2")); K = 2*np.pi; c = 2*.01*K*K; t = .06; n = 64; th = 2*np.pi*np.arange(n)/n; x0, y0 = cx + r*np.cos(th), cy + r*np.sin(th)
sol = solve_ivp(lambda _, p: np.r_[np.sin(K*p[:n])*np.cos(K*p[n:]), -np.cos(K*p[:n])*np.sin(K*p[n:])], (0, (1 - np.exp(-c*t))/c), np.r_[x0, y0], method="DOP853", rtol=1e-13, atol=1e-14).y[:, -1]; x, y = sol[:n], sol[n:]
v = S.vel(Fr("0.06"), range(64)); u1, u2 = np.array([float(mid(a)) for a, _ in v]), np.array([float(mid(b)) for _, b in v]); say("U と常微分方程式", max(np.abs(u1 - np.sin(K*x)*np.cos(K*y)).max(), np.abs(u2 + np.cos(K*x)*np.sin(K*y)).max()) < 1e-11)
k = np.fft.fftfreq(n, 1/n); k[n//2] = 0; dz = np.fft.ifft(1j*k*np.fft.fft(x + 1j*y)); Q = np.exp(-2*c*t)/4*(np.cos(2*K*x) + np.cos(2*K*y))*.99; F = [float(mid(a)) for a in S.F(Fr("0.06"), 64)]; say("F と倍精度の線積分", max(abs((Q*dz.imag).sum()*2*np.pi/n - F[0]), abs((-Q*dz.real).sum()*2*np.pi/n - F[1])) < 1e-9)
S2 = I.Setting(256, 60, 200, Fr("0.45"), Fr("0.57"), Fr("0.2")); say("F(0) と Bessel", all(b.overlaps(f) and float(rad(f)) < 1e-19 for b, f in zip((I.bessel(Fr("0.45"), Fr("0.2")), I.bessel(Fr("0.57"), Fr("0.2"))), S2.F(Fr(0), 256))))
say("上への丸め", all(I.upr(f) >= f and I.upr(f) - f <= f/2**98 for f in (Fr(1, 3), Fr(10**40, 7), Fr(1, 10**40 + 1)))); say("半径の受け渡し", all(rad(I.arb(0, q(f).upper())) >= f for f in (Fr(1, 3), Fr(1, 7*10**30), Fr("0.7"))) and I.lo(q(Fr(1, 3))) <= Fr(1, 3) <= I.hi(q(Fr(1, 3)))); say("10 進の丸め", (yomu.dec(Fr(1, 3), True), yomu.dec(Fr(1, 3), False), yomu.dec(Fr(9999999), True)) == ("3.33334e-01", "3.33333e-01", "1.00000e+07"))
# 作り物の荷重
tab = seki.table(1024, 60, 200); ERR = Fr(1, 2**30); raw = {}; h_ = lambda v: float(v).hex()
for N in seki.GRIDS:
    M = I.MS[N]; tau = .075/M; wL = .01/1.01; wH = 1 - wL; st = []; d = [mid(I.bessel(a + Fr(1, 10**8)) - I.bessel(a)) for a in (I.CX, I.CY)]
    for kk in range(M):
        tt = seki.exact_t(N, kk); td = kk*tau + tau/2; Ft = [Fr(float(mid(f) + ERR)) for f in tab.F(tt, 256)]; e = dict(k=kk, t=h_(td), amp=h_(np.exp(-2*.01*(2*np.pi)**2*td)), nq=6444, finite=True, Ft=[seki.s_(a) for a in Ft], S="3/10", H=[h_(wH*float(a)) for a in Ft])
        if kk in (0, M - 1): vv = tab.vel(tt, range(1024)); e["uv"] = [[h_(mid(a[i])) for a in vv] for i in (0, 1)]
        st.append(e)
    raw[N] = dict(N=N, M=M, head_ok=True, tau=h_(tau), wL=h_(wL), wH=h_(wH), numpy="2.5.5", scipy="1.18.1", threads=["2"]*3, ev=True, mid="old", env=dict(seki.WANT, N=str(N), M=str(M), NC=str(2*N//3), NTH=str(64*(2*N//3))), control=[seki.s_(a) for a in d], steps=st)
F_ = seki.I.Setting.F; memo = {}; seki.I.Setting.F = lambda s, t, n: memo.setdefault((id(s), t, n), None) or memo.__setitem__((id(s), t, n), F_(s, t, n)) or memo[id(s), t, n]; vel_ = seki.I.Setting.vel; mv = {}; seki.I.Setting.vel = lambda s, t, idx: mv.setdefault((id(s), t, len(idx)), None) or mv.__setitem__((id(s), t, len(idx)), vel_(s, t, idx)) or mv[id(s), t, len(idx)]
La = I.lam(I.basis(seki.STEP)); print("Λ の上界", yomu.dec(La[0], True), "、係数の和（節点と冪の全部）", La[1], La[2], "、積", yomu.dec(La[1]*La[2], True)); B = I.basis(seki.STEP); say("基底の和が 1", [sum(r) for r in B] == [1, 0, 0, 0, 0, 0]); say("Λ・35.1 の照らし", La[0] <= Fr("1.5") and La[1] <= Fr("4.25") and La[2] <= Fr("8.25") and La[1]*La[2] <= Fr("35.1"))
good = W + "/good"; os.makedirs(good + "/raw", exist_ok=True); [os.remove(f"{good}/atai_{N}.json") for N in seki.GRIDS if os.path.exists(f"{good}/atai_{N}.json")]
ok, res = seki.main(good, raw=raw, src_ok=True); say("作り物は全部の照らしを通る", ok)
rd = yomu.main(good) if ok else {}
for N, a in rd.items():
    d = json.load(open(f"{good}/atai_{N}.json")); w = 2*Fr("0.075")*ERR; o = a["sums"]; say(f"格子 {N} の外れの和が決めた数", abs(o["dF"] - w) < w/10**6 and o["E"] < Fr(1, 10**20) and o["up"] == o["dF"] + o["E"] + o["dH"] + o["dL"] and a["q_up"] == o["up"]*N**4*10)
def broken(name, want, f):
    r = {N: copy.deepcopy(raw[N]) for N in seki.GRIDS}; s = f(r); b = W + "/broken"; os.makedirs(b, exist_ok=True); ok, res = seki.main(b, raw=r, src_ok=s is not False); say(f"壊した物（{name}）で {want} が外れ、値は出ない", not ok and any(c.get(want) is False for c in res.values()) and not os.listdir(b))
put = lambda *p: (lambda r: [None, (lambda d: d.__setitem__(p[-2], p[-1]))(__import__("functools").reduce(lambda a, b: a[b], p[:-2], r))][0])
broken("版", "1", put(24, "numpy", "2.5.4")); broken("台本の SHA", "1", lambda r: False); broken("スレッド", "1", put(36, "threads", ["1"]*3)); broken("環境", "1", put(48, "env", "SHIFT", ".3"))
broken("歩の数", "2", lambda r: r[36]["steps"].pop() and None); broken("点の数", "2", put(48, "steps", 5, "nq", 6445)); broken("有限", "2", put(24, "steps", 3, "finite", False)); broken("有限でない H", "2", put(24, "steps", 3, "H", ["nan", "0x0p0"]))
broken("時刻", "4", put(24, "steps", 3, "t", h_(.0109375000000001))); broken("振幅", "4", put(36, "steps", 3, "amp", h_(.99))); broken("追った点", "4", put(48, "steps", 95, "uv", 1, 700, h_(.1)))
broken("大きい外れ", "5", put(24, "steps", 9, "Ft", ["1/10", "1/10"])); broken("対照 y", "6", put(36, "control", 1, "1/100000000")); broken("相 H の列", "7", put(48, "steps", 9, "H", [h_(0.), h_(0.)]))
b1 = I.bessel; I.bessel = lambda c, *a, **k: b1(c + Fr(1, 10**15), *a, **k); broken("円の中心", "3", lambda r: None); I.bessel = b1
s = lambda lo, hi: yomu.row2(Fr(lo), Fr(hi)); say("順 2 の行", [s("0.001", "0.002"), s("0.001", "0.0062"), s("0.009", "0.0101"), s("0.02", "0.021"), s("0.999", "1.001"), s("2", "2.001"), s("0.5", "0.51")] == [False, True, True, False, True, False, True])
print("道具の試し：" + ("全部通った" if not bad else "落ちた " + "、".join(bad))); sys.exit(1 if bad else 0)
