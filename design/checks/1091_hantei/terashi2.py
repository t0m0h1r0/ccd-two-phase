"""terashi.py の続き（事後：1 回目の数を見て、新しい表の「点の数の側」の行をきつくした後の照らし）。
足した物：NEW2（下の行の字のとおり）と、256 点の一番上の成分が消える組（同じ跳びの折れ 2 つを、奇数個の標本だけ離して置く。50 対）。
見込み（流す前）：独立の揺れが「点の数の側」に入る割合は 5 % より下。対の組で、T の版 1 は「下がらない」に多く落ち、NEW2 は 0 に近い代わりに「どれでもない」が 2〜4 割。"""
import sys, json, numpy as np; sys.argv = ["terashi.py", "/dev/null"] + sys.argv[1:]
import os; HERE = os.path.dirname(os.path.abspath(__file__)); src = open(HERE + "/terashi.py").read().split("out = {}")[0]; exec(src)
def NEW2(v):
    (m0, c0), (m1, c1), (m2, c2) = [(abs(a), abs(b)) for a, b in v]; H, G = np.maximum(m0, 7*c0), np.maximum(m0, c0)
    return np.select([(m1 <= G/2) & (m2 <= G/8) & (c1 <= np.maximum(c0/2, 2*m0)) & (c2 <= np.maximum(c0/8, m0/2)), (m0 > H/2) & (m1 > H/2) & (m2 > H/2)], ["point", "flat"], "none")
def run2(v, l):
    x = np.min([S(*v[0], k) for k in range(1, 7)], 0); j = x > l; v = [(a[j], b[j]) for a, b in v]; return dict(n=int(j.sum()), T1=cnt(T1(v)), V1=cnt(V1(v, l)), new1=cnt(NEW(v)), new2=cnt(NEW2(v)), share_mu_main=round(float((7*abs(v[0][1]) < abs(v[0][0])).mean()), 4))
out = {}; p = np.array([[10 - .2, 21 - .2]]); v = [comp(p, np.ones((1, 2)), f) for f in (1, 2, 4)]; out["two_folds"] = str(NEW2(v)[0])
K, n = 200000, 100; p = r.random((K, n))*6144; a = r.standard_normal((K, n)); v = [comp(p, a, f) for f in (1, 2, 4)]; x = np.min([S(*v[0], k) for k in range(1, 7)], 0); l = np.quantile(x, .5); out["points_only"] = run2(v, l)
for f in (.03, .1, .3): out[f"constant_{f}_of_7chi_added"] = run2([(q[0] + f*7*np.abs(v[0][1]), q[1]) for q in v], l)
q = r.random((K, 50))*6144; b = r.standard_normal((K, 50)); p = np.hstack([q, q + 2*r.integers(1, 200, (K, 50)) + 1]); a = np.hstack([b, b]); v = [comp(p, a, f) for f in (1, 2, 4)]; x = np.min([S(*v[0], k) for k in range(1, 7)], 0)
for z in (.5, .9): out[f"pairs_stop{1 - z:.1f}"] = run2(v, np.quantile(x, z))
out["constant_mean_only"] = run2([(np.full(10, 5.), np.zeros(10))]*3, 1.)
z = [(r.standard_normal(K), r.standard_normal(K)) for _ in range(3)]; out["independent_noise"] = run2(z, 1.); out["independent_noise_mean_only"] = run2([(q[0], 0*q[1]) for q in z], 1.)
json.dump(out, open(sys.argv[2], "w"), indent=1); print(json.dumps(out))
