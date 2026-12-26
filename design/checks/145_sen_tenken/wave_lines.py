"""lines of the wave (plan 2: slope >= 1.8 twice, at N = 48 d_omega <= .16 %, d_beta <= .7 %) against made results.  a(t) = Re exp(-i pi/4 + s t), 30 times, spacing .0125."""
import numpy as np
S = -3.5132324 + 9.7341223j; t = .0125*np.arange(1, 31); f = lambda s: np.exp(-1j*np.pi/4 + s*t).real; a = f(S); E = lambda b: float(np.sqrt(((b - a)**2).mean()/(a**2).mean())); H = np.array([24, 36, 48])
def words(s):
    e = [E(f(x)) for x in s]; sl = [np.log(e[i]/e[i+1])/np.log(H[i+1]/H[i]) for i in (0, 1)]; q = s[2]; return e, sl, abs(q.imag/S.imag - 1), abs(q.real/S.real - 1)
ok = lambda s: (lambda w: min(w[1]) >= 1.8 and w[2] <= .0016 and w[3] <= .007)(words(s)); W = {"density 100": -3.46486 + 9.70222j, "no box": -3.51207 + 9.72575j, "density 1e6": -3.51868 + 9.73766j, "density 1": -1.51213 + 7.06175j, "no viscosity": 11.6796j}
print("midpoint rule alone, E:", ["%.1e" % E(f(np.log((1 + S*u/2)/(1 - S*u/2))/u)) for u in 1.8/H**2])
for k, s in W.items(): e, sl, dw, db = words([s]*3); print(f"{k:13s} E {e[2]:.2e} d_omega {dw:.3%} d_beta {db:.3%} inside the size lines {dw <= .0016 and db <= .007}")
# a method that converges with order p to a WRONG s: s_N = s_wrong + c h^p, c scanned over the complex plane
rng = np.random.default_rng(1); n = 60000
for k in ("density 100", "no box", "density 1e6"):
    for p in (2, 4):
        r = 10**rng.uniform(-4, 1, n)*np.exp(2j*np.pi*rng.uniform(size=n)); hit = [c for c in r if ok([W[k] + c*(24/x)**p for x in H])]; sl = [c for c in r if min(words([W[k] + c*(24/x)**p for x in H])[1]) >= 1.8]; print(f"wrong limit {k}, order {p}: both lines pass {len(hit)}/{n}; slopes alone pass {len(sl)}/{n}; smallest |c| that passes the slopes {min(map(abs, sl)) if sl else None}", "E_48 there %.3g" % (min(words([W[k] + c*(24/x)**p for x in H])[0][2] for c in sl) if sl else 0))
# a right method of order p whose error constant changes from grid to grid by a factor in [1-v, 1+v] (cut-cell position)
for p in (2, 3, 4):
    for v in (.05, .1, .2, .4): k = 1 + v*rng.uniform(-1, 1, (n, 3)); e = k*(24/H)**p; s1, s2 = np.log(e[:, 0]/e[:, 1])/np.log(1.5), np.log(e[:, 1]/e[:, 2])/np.log(4/3); s3 = np.log(e[:, 0]/e[:, 2])/np.log(2); print(f"right order {p}, constant +-{v:.0%}: both neighbours >= 1.8 in {np.mean((s1 >= 1.8) & (s2 >= 1.8)):.1%}; 24->48 slope >= 1.8 in {np.mean(s3 >= 1.8):.1%}")
for v in (.05, .1, .2, .4): k = 1 + v*rng.uniform(-1, 1, (n, 3)); e = k*(24/H)**1.; s1, s2 = np.log(e[:, 0]/e[:, 1])/np.log(1.5), np.log(e[:, 1]/e[:, 2])/np.log(4/3); print(f"order 1, constant +-{v:.0%}: passes {np.mean((s1 >= 1.8) & (s2 >= 1.8)):.2%}")
# least squares sensitivity: error of size E in a -> error of s (worst direction)
D = np.stack([(np.exp(-1j*np.pi/4 + S*t)).real, -(np.exp(-1j*np.pi/4 + S*t)).imag, (t*np.exp(-1j*np.pi/4 + S*t)).real, -(t*np.exp(-1j*np.pi/4 + S*t)).imag], 1); G = np.linalg.pinv(D); no = np.sqrt((a**2).sum()); print("amplification: decay %.1f, frequency %.1f" % (np.linalg.norm(G[2])*no/abs(S.real), np.linalg.norm(G[3])*no/S.imag))
print("zero at t = %.4f, far turning point at t = %.4f" % (.75*np.pi/S.imag, (np.pi - np.arctan(-S.real/S.imag) + np.pi/4)/S.imag))
