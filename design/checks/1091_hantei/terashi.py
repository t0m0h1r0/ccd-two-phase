"""#1091 の表の照らし：折れの 1 次の式だけの作り物（CREST の走り・状態は使わない）。
折れ n 個（位置は一様、跳びは正規）から、点の数 m の平均 mu と一番上の成分 chi（符号つき）を作り、T の版 1・V の答え・新しい表の行を数える。Q = 0、丸め 0。
見込み（流す前）：①mu_m = mu_2m + chi_2m が丸めまで成る ②T の版 1 は、点の数だけが訳でも「試験 2 へ → 点で下がらず…」に落ちる組が在る（折れ 2 つの手の例は必ず）
③新しい表では、それが 1 % より少ない ④一定の平均だけの組は、3 つとも「下がらない」に入る。"""
import json, sys, numpy as np
r = np.random.default_rng(1091); B3 = lambda x: x**3 - 1.5*x*x + .5*x; E2 = lambda x: x*x - x
def comp(p, a, f):
    """p：256 点の番号で測った折れの位置、f = m/256"""
    q = p*f; i = np.ceil(q); x = i - q; s = 1 - 2*(i % 2); return -(a*B3(x)).sum(-1)/6/f**3, (s*a*E2(x)).sum(-1)/4/f**3
def S(mu, c, k=6): return np.abs(mu - k*c) + np.abs(c)
def T1(v):
    s, t, u = (S(*q) for q in v); return np.select([(t <= s/2) & (u <= s/8), (t > s/2) & (u > s/2)], ["point", "flat"], "none")
def V1(v, l):
    (m0, c0), (m1, c1), (m2, c2) = [(abs(a), abs(b)) for a, b in v]; w = 7*c0 >= m0; d = [np.where(w, c, m) for m, c in ((m0, c0), (m1, c1), (m2, c2))]; a, b = d[1]/d[0], d[2]/d[0]
    return np.select([(b <= 1/8) & (m2 <= np.maximum(l/2, m0/8)), (a >= .5) & (a <= 2) & (b >= .5) & (b <= 2)], ["point", "flat"], "none")
def NEW(v):
    (m0, c0), (m1, c1), (m2, c2) = [(abs(a), abs(b)) for a, b in v]; H = np.maximum(m0, 7*c0)
    return np.select([(m2 <= H/8) & (c2 <= np.maximum(c0/8, m0/2)), (m0 > H/2) & (m1 > H/2) & (m2 > H/2)], ["point", "flat"], "none")
cnt = lambda q: {k: round(float((q == k).mean()), 4) for k in ("point", "none", "flat")}
def run(v, l):
    x = np.min([S(*v[0], k) for k in range(1, 7)], 0); j = x > l; v = [(a[j], b[j]) for a, b in v]; w = 7*abs(v[0][1]) < abs(v[0][0]); o = dict(n=int(j.sum()), T1=cnt(T1(v)), V1=cnt(V1(v, l)), new=cnt(NEW(v)), share_mu_main=round(float(w.mean()), 4))
    if w.sum() > 50: u = [(a[w], b[w]) for a, b in v]; o["mu_main"] = dict(T1=cnt(T1(u)), V1=cnt(V1(u, l)), new=cnt(NEW(u)))
    return o
out = {}; p = np.array([[10 - .2, 21 - .2]]); a = np.ones((1, 2)); v = [comp(p, a, f) for f in (1, 2, 4)]; out["two_folds"] = dict(mu=[float(q[0][0]) for q in v], chi=[float(q[1][0]) for q in v], S=[float(S(*q)[0]) for q in v], T1=str(T1(v)[0]), V1=str(V1(v, 1e-3)[0]), new=str(NEW(v)[0]))
K, n = 200000, 100; p = r.random((K, n))*6144; a = r.standard_normal((K, n)); v = [comp(p, a, f) for f in (1, 2, 4)]; out["identity"] = float(max(np.abs(v[0][0] - v[1][0] - v[1][1]).max(), np.abs(v[1][0] - v[2][0] - v[2][1]).max())); x = np.min([S(*v[0], k) for k in range(1, 7)], 0)
for q in (.5, .9, .99): out[f"points_only_stop{1 - q:.2f}"] = run(v, np.quantile(x, q))
l = np.quantile(x, .5); g = 5*l
out["constant_mean_only"] = run([(np.full(10, g), np.zeros(10))]*3, l)
for f in (.1, .3): out[f"constant_{f}_of_7chi_added"] = run([(q[0] + f*7*np.abs(v[0][1]), q[1]) for q in v], l)
z = [(r.standard_normal(K), r.standard_normal(K)) for _ in range(3)]; out["independent_noise"] = run(z, 1.); z = [(q[0], 0*q[1]) for q in z]; out["independent_noise_mean_only"] = run(z, 1.)
json.dump(out, open(sys.argv[1], "w"), indent=1); print(json.dumps(out, indent=1))
