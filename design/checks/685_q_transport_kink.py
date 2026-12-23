"""#685 (Q) 案 A の 1 次元の照らし。v＝ψ'、ψ＝Σc_j φ̃(x/h−j)（C² 5 次・1 節点 1 自由度）。点は旧い格子のセルの Gauss、運んだ点 x+D(x)、D=κh²(1+0.5 sin2πx)。
E(v)=Q(g·v(x+D))−∫。帯の内の差は「隣の 5 次式との差」(s² から始まる) を直に積むので丸めで潰れない（Gauss 点が帯の外に在る前提）。
双対ノルム：L²（‖v‖）と H¹（‖v'‖）を、g の次数ごとに。周期（相の内側）と、界面で切った区間（外の節点は内の 6 点から 5 次で延長）。"""
import numpy as np
P = np.array([[1/90,-1/20,11/120,-31/360,1/24,-1/120],[2/9,-2/5,2/15,13/72,-1/6,1/24],[8/15,0,-9/20,-1/36,1/4,-1/12],
     [2/9,2/5,2/15,-5/36,-1/6,1/12],[1/90,1/20,11/120,5/72,1/24,-1/24],[0,0,0,1/360,0,1/120]])   # φ̃(x−a), a=−2..3
PN = np.polynomial.polynomial
g_gl, w_gl = np.polynomial.legendre.leggauss(12); s01 = (g_gl+1)/2; w01 = w_gl/2
def run(N, kappa, g, cut):
    h = 1/N
    ncell = N if cut is None else cut
    nodes = range(N) if cut is None else range(-2, ncell+3)
    idx = {j: k for k, j in enumerate(nodes)}; n = len(idx)
    # セル K の v の係数行列 (6 単項 -> 節点)
    V = []
    for K in range(ncell):
        C = np.zeros((6, n))
        for a in range(6):
            j = K + a - 2; j = j % N if cut is None else j
            C[:, idx[j]] += P[a]
        V.append(np.array([PN.polyder(C[:, i]) for i in range(n)]).T / h)   # 5×n
    M = sum(h*sum(w*np.outer(PN.polyval(s, v), PN.polyval(s, v)) for s, w in zip(s01, w01)) for v in V)
    S = sum(h*sum(w*np.outer(d, d) for s, w in zip(s01, w01) for d in [PN.polyval(s, PN.polyder(v))/h]) for v in V)
    E = np.zeros(n)
    D = lambda x: kappa*h*h*(1+0.5*np.sin(2*np.pi*x))
    faces = range(N) if cut is None else range(1, ncell)
    for F in faces:                                    # 面 X=F h：左 F−1、右 F
        L, R = V[(F-1) % ncell], V[F % ncell]
        Ls = np.array([PN.polyval(1.0, PN.polyder(L, m)) for m in range(5)]); Rs = np.array([PN.polyval(0.0, PN.polyder(R, m)) for m in range(5)])
        J = (Rs - Ls) / np.array([1,1,2,6,24])[:, None]; J[:2] = 0      # 右−左の Taylor（値と 1 階は連続）
        d = D(F*h)/h
        for s, w in zip(s01, w01):                     # 左のセルの x=X−d h+ s d h が右へ入る
            x = F*h - d*h*(1-s); t = (x + D(x))/h - F
            E -= w*d*h*g(x)*PN.polyval(t, J)
    if cut is None:
        T = np.eye(n)
    else:
        inner = [j for j in range(0, ncell+1)]; T = np.zeros((n, len(inner)))
        for j, k in idx.items():
            if j in inner: T[k, inner.index(j)] = 1; continue
            st = inner[:6] if j < 0 else inner[-6:]
            for a in st:
                T[k, inner.index(a)] = np.prod([(j-b)/(a-b) for b in st if b != a])
    M, S, E = T.T@M@T, T.T@S@T, T.T@E
    out = []
    for G in (M, S):
        lam, U = np.linalg.eigh(G); keep = lam > lam[-1]*1e-12
        out.append(np.sqrt(np.sum((U[:, keep].T@E)**2/lam[keep])))
    return out
for name, g in (("g=1", lambda x: 1.0), ("g=exp(cos2πx)", lambda x: np.exp(np.cos(2*np.pi*x)))):
    for dom in ("周期", "界面で切る"):
        prev = None; print(name, dom, " N : |E|*(L2) |E|*(H1)  傾き")
        for N in (16, 32, 64, 128):
            r = run(N, 1/12, g, None if dom == "周期" else N//2)
            sl = "" if prev is None else "  %.2f %.2f" % tuple(np.log2(np.array(prev)/np.array(r)))
            print("  %4d  %.3e %.3e%s" % (N, *r, sl)); prev = r
# 式の照らし（既知の答）：N=8・D=5e-4（一定）・g=cos2πx で、Q−∫（∫ は分け目 Xk−D で割った細かい積分）と −(D³/6)Σg(Xk−D/4)[v'']
def brute(N=8, D=5e-4):
    h = 1/N; c = np.random.default_rng(0).standard_normal(N); g = lambda x: np.cos(2*np.pi*x)
    def dv(K, s, m): return sum(c[(K+a-2) % N]*PN.polyval(s, PN.polyder(P[a], 1+m)) for a in range(6))/h**(1+m)
    def v(x):
        K = np.floor(x/h).astype(int); s = x/h - K
        return np.array([dv(k % N, t, 0) for k, t in zip(np.atleast_1d(K), np.atleast_1d(s))])
    gq, wq = np.polynomial.legendre.leggauss(40)
    Q = sum(h*np.sum(w01*g(K*h+s01*h)*v(K*h+s01*h+D)) for K in range(N))
    I = 0.0
    for K in range(N):
        for a, b in ((K*h, (K+1)*h-D), ((K+1)*h-D, (K+1)*h)):
            x = a + (gq+1)/2*(b-a); I += (b-a)/2*np.sum(wq*g(x)*v(x+D))
    J = [dv(K, 0.0, 2) - dv((K-1) % N, 1.0, 2) for K in range(N)]
    print("照らし N=8, D=5e-4, g=cos2πx: Q−∫ = %.6e   −(D³/6)Σg[v''] = %.6e" % (Q-I, -(D**3/6)*sum(g(K*h-D/4)*J[K] for K in range(N))))
brute()
