"""#944 version 3.  (1) tables of |R(lam tau)|^n from the published eigenvalues of #954 (six json files, argument DIR); no run state is read.
(2) a small random model for the definition of the hard part of the start.  usage: v3.py DIR"""
import sys, json
import numpy as np
D = sys.argv[1]; T = .075; NU = .1; MS = (12, 24, 48, 96)
R = lambda z: (1 - z/2)/(1 + z/2)
J = {k: json.load(open(f"{D}/{k}.json")) for k in ("24_base", "24_half", "36_base", "36_half", "48_base", "48_half")}
print("== lam_max h^2/nu and tau at z = 2 (steps to T)")
for k, d in J.items():
    lam = d["base"]["lam_all"]; N = d["grid"]; print(k, "%.1f" % lam, "lam h2/nu %.1f" % (lam/N**2/NU), "steps for z<2: %.0f" % (lam*T/2), "steps for z<1: %.0f" % (lam*T))
for k in ("48_base", "48_half"):
    d = J[k]["base"]; top = [t["lam"] for t in d["top10"]]
    print("==", k, "top10 min lam %.1f" % min(top))
    for name, lam in (("max", top[0]), ("10th", min(top)), ("uniform", 2*np.pi**2*48**2*NU)):
        g = {(M, j): abs(R(lam*T/M))**(M*j//3) for M in MS for j in (1, 2, 3)}
        for M in MS: print(name, M, "z %.2f" % (lam*T/M), "R %.4f" % R(lam*T/M), " ".join("%.3g" % g[M, j] for j in (1, 2, 3)))
        for j in (1, 2, 3):      # even step counts: signs are +
            w = [g[M, j] - g[2*M, j] for M in (12, 24, 48)]; print(name, f"weights {j}T/3", " ".join("%.3g" % v for v in w), "ratios %.3g %.3g" % (w[0]/w[1], w[1]/w[2]))
        if name == "max":
            for M in MS: print("   one kick after 13 steps %.3f ; 1/(1-R) %.3f" % (abs(R(lam*T/M))**13, 1/(1 - R(lam*T/M))))
    ref = d["all"]["table"]; print("max |table - record|", max(abs(ref[str(M)][f"{j}T/3"] - abs(R(top[0]*T/M))**(M*j//3)) for M in MS for j in (1, 2, 3)))
z = 2*(1 + 1e-3**(1/16))/(1 - 1e-3**(1/16)); print("== z with R^16 = 1e-3: %.2f ; ratio to the uniform value at 48 steps %.2f ; small-z side %.3f" % (z, z/(2*np.pi**2*NU*48**2*T/48), 4/z))
print("== model: subspace Z of R^P, u fixed or moving in time, y0 = mass projection")
rng = np.random.default_rng(944); P, n = 60, 24
lamP = np.geomspace(1, 4e4, P); Q0 = np.linalg.qr(rng.normal(size=(P, P)))[0]; A = Q0 @ np.diag(lamP) @ Q0.T
B = np.linalg.qr(rng.normal(size=(P, n)))[0]; w, V = np.linalg.eigh(B.T @ A @ B); Phi = B @ V          # orthonormal eigenvectors in Z
u0, u1 = Q0[:, :6] @ rng.normal(size=6), Q0[:, :6] @ rng.normal(size=6)
def run(u, du, tau, m):
    y = Phi.T @ u(0.)
    for k in range(m):
        t = (k + .5)*tau; f = Phi.T @ (du(t) + A @ u(t)); ym = (y + tau/2*f)/(1 + tau/2*w); y = 2*ym - y
    return y
u, du = (lambda t: u0), (lambda t: 0*u0); naive = Phi.T @ (Phi @ (Phi.T @ u0) - u0); c = Phi.T @ u0 - (Phi.T @ (A @ u0))/w
print("naive coefficients <phi, P u - u>: max %.1e ; c = <phi, P u - Ritz u>: max %.3g" % (abs(naive).max(), abs(c).max()))
for m in (4, 8, 16):
    y = run(u, du, .025/m, m); print("fixed u, steps", m, "max |y_n - Ritz - R^n c| %.1e" % abs(y - (Phi.T @ (A @ u0))/w - R(w*.025/m)**m*c).max())
u, du = (lambda t: u0*np.cos(3*t) + u1*np.sin(3*t)), (lambda t: 3*(u1*np.cos(3*t) - u0*np.sin(3*t)))
c = Phi.T @ u(0.) - (Phi.T @ (A @ u(0.)))/w; hard = w*.025/16 > 2
for m in (4, 8):
    d = run(u, du, .025/m, m) - run(u, du, .025/2/m, 2*m); p = (R(w*.025/m)**m - R(w*.0125/m)**(2*m))*c
    print("moving u, steps", m, "|difference| hard %.3g ; |difference - prediction| hard %.3g ; count %d" % (np.linalg.norm(d[hard]), np.linalg.norm((d - p)[hard]), hard.sum()))
d0 = rng.normal(size=P); x = d0.copy(); worst = 0.
for k in range(200):       # changing subspaces: the homogeneous step never grows in the mass norm
    Bm, B1 = (np.linalg.qr(rng.normal(size=(P, n)))[0] for _ in "ab"); tau = 10**rng.uniform(-5, -1); xm = Bm @ np.linalg.solve(np.eye(n) + tau/2*Bm.T @ A @ Bm, Bm.T @ x); y = B1 @ (B1.T @ (2*xm - x))
    worst = max(worst, np.linalg.norm(y)/np.linalg.norm(x)); x = y if np.linalg.norm(y) > 1e-6 else rng.normal(size=P)
print("largest growth of one homogeneous step with changing subspaces %.3f" % worst)
