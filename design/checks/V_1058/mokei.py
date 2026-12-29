"""V 検証の独立の模型（#1058 の問い 1・2）。theta.py の Curve・offset・one をそのまま呼び、c1 は半径 R の円の近くの解析の曲線、像 Z も解析の曲線で作る。
使い方：python -I -B mokei.py <theta.py の在るディレクトリ> <出力.json>。標本 M = 64、R = .25、W = .08、スレッド 1。走りの記録は読まない。"""
import sys, json, types, importlib.util, numpy as np
class Cv:                                             # c1：角 s の関数 f(s, d)。助変数 sigma = s Nc/(2 pi)
    def __init__(s, f, n=8): s.f, s.n = f, n
    def __len__(s): return s.n
def evalz(c, sig, d=0): k = 2*np.pi/c.n; return c.f(np.asarray(sig, float)*k, d)*k**d
stub = types.ModuleType("curve"); stub.evalz = evalz; sys.modules["curve"] = stub
sp = importlib.util.spec_from_file_location("theta", sys.argv[1] + "/theta.py"); T = importlib.util.module_from_spec(sp); sp.loader.exec_module(T)
M, R, W = 64, .25, .08; G_ = 2*np.pi*R; hs = G_/M; sgn = (-1.0)**np.arange(M)
smp = lambda d: (np.arange(M) + d)*2*np.pi/M
def polar(e, de):                                     # c1 = (R + e(s)) e^{is}
    return Cv(lambda s, d: (R + e(s))*np.exp(1j*s) if d == 0 else (de(s) + 1j*(R + e(s)))*np.exp(1j*s))
def diag(G, e):
    ds = np.abs(G.d1); eb = (e*ds).sum()/ds.sum(); c = (sgn*(e - eb)*ds).mean(); return float(np.abs(e).max()), float(eb), float(c/ds.mean())
def run(Z, c, delta, K):
    """写し K 回。返す物：回ごとの (max|e|, 平均, ĉ) と、標本の列、始めの c_P。"""
    G = T.Curve(Z(smp(delta))); cP = abs(G.F[M//2]); out, zs = [], [G.z]
    for k in range(K + 1):
        e = T.offset(G, c); out.append(diag(G, e))
        if k == K: break
        G = T.Curve(T.one(G, e, W, G.z)); zs.append(G.z)
    return np.array(out), zs, float(cP)
def root(f, a=0., b=1., n=45):
    fa, fb = f(a), f(b)
    if fa*fb > 0: return None
    for _ in range(n):
        m = (a + b)/2; fm = f(m)
        if fa*fm <= 0: b, fb = m, fm
        else: a, fa = m, fm
    return (a + b)/2
circ = lambda s: R*np.exp(1j*s); zero = lambda s: 0*s; O = {}
# T1：1b の形（番号を 1 つずらすと別の写し）。隙間 b + a cos(Ms/2)、b = 3a
a = 1e-7; e = lambda s: 3*a + a*np.cos(M/2*s); de = lambda s: -a*M/2*np.sin(M/2*s); c = polar(e, de)
O["T1"] = {str(d): (run(circ, c, d, 6)[0]/a).tolist() for d in (0, 1)}
# T2：A cos(Ms)。c_0 = 0 がどの δ でも、隙間は動かない
A = 1e-7; c = polar(lambda s: A*np.cos(M*s) + 1e-4*A*np.cos(3*s), lambda s: -A*M*np.sin(M*s) - 3e-4*A*np.sin(3*s))  # 1e-4 の分は、隙間が丸めまで一様だと theta.py 10 行が空の最大で止まるため（1 回目の流しで見つけた）
O["T2"] = {str(d): (run(circ, c, d, 6)[0]/A).tolist() for d in (0, .1, .25)}
# T3：a cos 5s + a cos(27s + φ)：c_0 = 0 がどの δ でも、c_1 = ½κa² cos(πδ + φ) R
a = 1e-4; ph = .7; c = polar(lambda s: a*np.cos(5*s) + a*np.cos(27*s + ph), lambda s: -5*a*np.sin(5*s) - 27*a*np.sin(27*s + ph)); O["T3"] = []
for d in (0, .25, .5, .75, 1): r = run(circ, c, d, 3)[0]; O["T3"].append(dict(delta=d, chat=r[:, 2].tolist(), form=float(.5/R*a*a*np.cos(np.pi*d + ph)), mean=r[:, 1].tolist()))
# T4：どの δ でも届かない。A cos(Ms) + a cos(Ms/2)、A = 13ℓ、a = 2ℓ
l = 1e-8; c = polar(lambda s: 13*l*np.cos(M*s) + 2*l*np.cos(M/2*s), lambda s: -13*l*M*np.sin(M*s) - l*M*np.sin(M/2*s))
O["T4_min_over_delta_k"] = min(float(run(circ, c, d, 6)[0][:, 0].min()/l) for d in np.linspace(0, 1, 101))
# 折れの在る像：c1 ＝円、Z = c1 − e n。核 K の 2 階の跳びは 1
def B3(x): return x**3 - 1.5*x*x + .5*x
def E2(x): return x*x - x
Kf = lambda s: -(2*np.pi)**2*B3(np.mod(s/(2*np.pi), 1))/6
def image(aj, sj, V=0., q=3, p0=.4):
    """弧長の 2 階の跳び aj・角 sj の折れと、滑らかな V cos(qs + p0)。面積を円に合わせる定数を足す。"""
    f = lambda s: sum(x*R*R*Kf(s - y) for x, y in zip(aj, sj)) + V*np.cos(q*s + p0)
    s = (np.arange(1 << 17) + .5)*2*np.pi/(1 << 17); v = f(s); b = 0.
    for _ in range(6): b = float(((v + b)**2).mean()/(2*R) - v.mean())
    return lambda s: (R - f(s) - b)*np.exp(1j*s)
c1 = polar(zero, zero)
def forms(aj, sj, d):
    y = d - np.asarray(sj)*M/(2*np.pi); n = np.floor(y); x = y - n; aj = np.asarray(aj)
    return float(hs**3/(4*G_)*((-1.0)**n*aj*E2(x)).sum()), float(-hs**3/(6*G_)*(aj*B3(x)).sum())
# T5：同じ折れ 2 つが 5 h_s 離れる：c_0 の 1 次の分はどの δ でも 0、平均は残る
aj, sj = [1e-3, 1e-3], [1.0, 1.0 + 5*2*np.pi/M]; Z = image(aj, sj); O["T5"] = []
for d in (.1, .3, .5, .7, .9): r = run(Z, c1, d, 6)[0]; O["T5"].append(dict(delta=d, rec=r[:, 0].tolist(), mean=r[:, 1].tolist(), chat=r[:, 2].tolist(), form_c=forms(aj, sj, d)[0], form_mu=forms(aj, sj, d)[1]))
# T6：乱数の折れ 8 つ、滑らかな隙間 V = .02・.5 h_s
O["T6"] = []
for seed in (1, 2, 3):
    g = np.random.default_rng(seed); aj = 1e-2*g.uniform(-1, 1, 8); sj = 2*np.pi*g.random(8)
    for vr in (.02, .5):
        Z = image(aj, sj, vr*hs); f = lambda k: lambda d: run(Z, c1, d, k)[0][k, 2]; o = dict(seed=seed, V_over_hs=vr); D = np.linspace(0, 1, 9)
        rr = [run(Z, c1, d, 6) for d in D]; r1 = run(Z, c1, 1., 1); r0 = run(Z, c1, 0., 1)
        o["chat_delta_k"] = [[float(x) for x in r[0][:, 2]] for r in rr]; o["mean_delta_k"] = [[float(x) for x in r[0][:, 1]] for r in rr]; o["max_delta_k"] = [[float(x) for x in r[0][:, 0]] for r in rr]; o["cP"] = [r[2] for r in rr]
        o["form_c"] = [forms(aj, sj, d)[0] for d in D]; o["form_mu"] = [forms(aj, sj, d)[1] for d in D]
        o["anti"] = [float(r0[0][k, 2] + r1[0][k, 2]) for k in (0, 1)]; o["moved_diff"] = [float(np.abs(r1[1][k] - np.roll(r0[1][k], -1)).max()) for k in (0, 1)]
        for k in (0, 2):
            d = root(f(k)); o[f"root{k}"] = d
            if d is not None: r = run(Z, c1, d, 6)[0]; o[f"at_root{k}"] = dict(chat=r[:, 2].tolist(), mean=r[:, 1].tolist(), max=r[:, 0].tolist())
        O["T6"].append(o)
# T7：4 つ折りの対称の像（鏡と点の対称、M/2 は偶数）：δ = ½ で c_k = 0 が全部
sj = [.3, np.pi - .3, np.pi + .3, 2*np.pi - .3]; Zk = lambda aj: image(aj, sj, .5*hs, 2, 0.)
# 偶の関数の 2 階の跳びは、鏡の相手の所で符号が逆
Z = Zk([3e-3, -3e-3, 3e-3, -3e-3]); O["T7"] = {str(d): run(Z, c1, d, 6)[0][:, 2].tolist() for d in (0., .25, .5)}
json.dump(O, open(sys.argv[2], "w"), indent=1); print("ok")
