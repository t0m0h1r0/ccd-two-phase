"""#980 模型の式と、箱の解・ちょうどの曲線の照らし合わせ。"""
import sys, os, resource
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import importlib
X = importlib.import_module('980_omoi_chi'); S = X.S; R, MU, GA = X.R, X.MU, X.GA

# 1. M を増した時の界面の残り（固有の形の山も増す）
E0 = S.Eig
S.Eig = lambda a, b, M=19, **k: E0(a, b, M=35, **k)
for M in (20, 24, 28, 32, 36): X.hako(.02, M, N=128)
S.Eig = E0

# 2. 小さい eps で、箱の解の中の重調和の係数と B の式
eps, t, th0 = 1e-4, .05, .2
e = S.Eig(1., 1e-3, M=19); sig = e.find(); F = X.Field(e, th0)
S.Eig = lambda *a, **k: E0(1., 1e-3, M=19, mean=k.get('mean', 'a'))
c = X.hako(eps, 16, t=t, N=96)
E = np.exp(-1j * np.pi / 4 + sig * t); th = X.th; Rr = np.array(R)
z = (F.zeta(th) * E).real
V = z * (F.psi('L', Rr, th, 1) * E).real; J = z * ((F.psi('H', Rr, th, 3) - F.psi('L', Rr, th, 3)) * E).real
Vm, Jm = X.FF(V), X.FF(J)
print("   B の式と箱の解（cos, sin の係数、eps^2 で割った値）")
for k in (2, 4, 6):
    B = Jm[k] * R**2 / (8 * k) + (k - 1) * Vm[k] / 2
    ib = 2 + 4 * (k - 1)      # cos: r^k, r^{k+2}, sin: r^k, r^{k+2}
    print(f"   k={k}: 式 {2*B.real:.6e} {-2*B.imag:.6e}  箱 {c[ib+1]/eps**2:.6e} {c[ib+3]/eps**2:.6e}")
print(f"   k=0: 式 {(Jm[0]*R**2/4).real:.6e}  箱 {c[1]/eps**2:.6e}")

# 3. 荷重の 2 次の分（w の圧力と |u|^2 を除く）：ちょうどの曲線と
eps = 1e-3; z1, z2 = (F.zeta(th, 1) * E).real, (F.zeta(th, 2) * E).real
def Fex(eps):
    q = R * R + 2 * R * eps * z; r = np.sqrt(q); r1 = R * eps * z1 / r; r2 = (R * eps * z2 - r1**2) / r
    kap = (r * r + 2 * r1**2 - r * r2) / (r * r + r1**2)**1.5
    p = eps * ((F.pr('L', r, th, 0) - F.pr('H', r, th, 0)) * E).real
    return GA * (kap - 1 / R) - p
f2 = (Fex(eps) + Fex(-eps)) / 2 / eps**2; f1 = (Fex(eps) - Fex(-eps)) / 2 / eps
dpr = ((F.pr('L', Rr, th, 1) - F.pr('H', Rr, th, 1)) * E).real
mo = 1.5 * GA / R**3 * (z * z + z1**2 + 2 * z * z2) - z * dpr
print(f"   荷重：1 次の残り/2 次 {abs(f1).max()/abs(f2).max():.1e}、2 次の式との差 {abs(f2-mo).max()/abs(f2).max():.1e}")

# 4. 向き TH0 への依り方
for a in (0., .4): print(f"[重い中 (a) TH0={a}]"); X.model(1., 1e-3, ('kou',), th0=a)
u = resource.getrusage(resource.RUSAGE_SELF); print(f"   この走りの計算 {(u.ru_utime+u.ru_stime)/3600:.5f} コア時間")
