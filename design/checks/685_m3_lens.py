"""#685 #725：円の先端の内側（閉じた先端の小片 2 つ・辺 1 本）。685_m3_short_edge.py と同じ模型。高さ δ=d−x²/(2R)、d=εh、先端は ±s、s²=2Rd。ζ は小片ごとに ±1／1 次 x/h。p＝辺の力÷辺の長さ。"""
import numpy as np
def p_of(eps, zeta, h=1/32, R=0.25, mu=1.0):
    d = eps*h; s = np.sqrt(2*R*d); k = 24*mu/h; g, w = np.polynomial.legendre.leggauss(8); u = (g+1)/2; w = w/2
    K = np.zeros((3, 3)); f = np.zeros(3); loc = []
    for i, (a, b) in enumerate(((-s, 0.0), (0.0, s))):
        L = b-a; t = a+L*u; N = np.array([1-u, u]); dN = np.array([-1.0, 1.0])/L; dl = d-t*t/(2*R)
        Ke = L*((N*(k*w)) @ N.T) + np.outer(dN, dN)*L*np.sum(w*4*mu*dl); fe = L*(N @ (w*zeta(t, h))); K[i:i+2, i:i+2] += Ke; f[i:i+2] += fe; loc.append((Ke, fe))
    a = np.linalg.solve(K, f); return abs(loc[1][1][0] - loc[1][0][0] @ a[1:3])/d
for name, z in (("小片ごと ±1", lambda t, h: np.sign(t)), ("1 次 x/h", lambda t, h: t/h)):
    print(name, " ".join("ε=%.0e: %.3e" % (e, p_of(e, z)) for e in (1e-2, 1e-3, 1e-4, 1e-5, 1e-6)))
