"""#1060 判定の補助。T の模型（版 4132ea1b の 1060_mokei.py）の部品を使い、紙が数で照らしていない 2 つを見る。
(a) Theta を 1 回で止める時の (イ1)(イ2) の分（紙の 3.4 節の「見」）  (b) (ア) の半歩の隙間に残る平均（紙の 6 節）
使い方：python V_1060_hantei.py <1060_mokei.py の道>"""
import sys, types, numpy as np
src = open(sys.argv[1]).read().split('if __name__ == "__main__":')[0]; T = types.ModuleType("m"); exec(src, T.__dict__); P, Th = T.P, T.Th
def onerep(name, s, x):
    f, _ = s.formula(x); one = f["N1"] - f["N2"]                       # = P((G[(k g^2 - 平均)/2].grad)y)
    for md, base, sg in (("I1", f["I12"], .25), ("I2", f["I22"], -.25)):
        tau = (.04, .02, .01, .005); v = T.rich([(s.step(x, t, md, 1) - s.exact(x, t))/t**2 for t in tau]); g = base + sg*one
        print(name, md, "nrep 1  num", np.round(v, 6), " eq", np.round(g, 6), " max diff %.1e" % np.abs(v - g).max())
s0 = T.G([{(1, 1): 1.}, T.IZ6], [0, 0], [0, 0], [0, 0], 0.); onerep("G0", s0, np.array([1., 0, 0])); onerep("G", T.gen(), T.xg)
# (b)：円（半径 1）、c' = y = s(x, -y)。c~ = (1 + a)x, (1 - a)y、a = (tau/2)s。像は陰の中点の楕円。c~ まで Gamma* の法線に沿って測る
def gap(z, n, a):
    A, B = 1 + a, 1 - a; e = np.zeros(len(z))
    for _ in range(30): q = z + e*n; F = (q.real/A)**2 + (q.imag/B)**2 - 1; e = e - F/(2*(q.real*n.real/A**2 + q.imag*n.imag/B**2))
    return e
for a in (.04, .02, .01):
    g = (1 + a/2)/(1 - a/2); z = g*np.cos(P) + 1j*np.sin(P)/g; rec = []
    for _ in range(7): G = Th(z, None); e = gap(z, G.n, a); rec.append(np.abs(e).max()); z = T.mid(z, Th(z, e))
    print("mean gap a = %.2f  max|e| by repeat" % a, " ".join("%.3e" % r for r in rec), "| eq a^2/2 = %.3e" % (a*a/2))
