"""線 7 の B_N = sqrt(2 gamma (L(0) - 2 sqrt(pi A)))。倍精度の引き算では計らない（#980 の 8137469601）。L(0) は離散の長さ（方式のエネルギーに入る L_h：半区間ごとに 25 点の則、t4.Op）、A は曲線の面積。
go980.sh DIR/S2_l_36_3 bn：始めの曲線の係数（倍精度の物をそのまま、ちょうどの数と見る）から、50 桁で数える。基底の係数は分数、則の点と重みも 50 桁で作り直す。歩は流さない。読みの 2 本目は V 検証が作る。"""
import sys, os, json, numpy as np; HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import mpmath as mp, sympy as sp; mp.mp.dps = 50
def gauss(n):
    """[0, 1] の n 点の則"""
    o = []
    for g in np.polynomial.legendre.leggauss(n)[0]:
        x = mp.mpf(float(g))
        for _ in range(4):
            p, q = mp.mpf(1), x
            for k in range(2, n + 1): p, q = q, ((2*k - 1)*x*q - (k - 1)*p)/k
            d = n*(x*q - p)/(x*x - 1); x = x - q/d
        p, q = mp.mpf(1), x
        for k in range(2, n + 1): p, q = q, ((2*k - 1)*x*q - (k - 1)*p)/k
        d = n*(x*q - p)/(x*x - 1); o.append(((x + 1)/2, 1/((1 - x*x)*d*d)))
    return o
def nagasa(c, ng=25):
    """(L_h, A)"""
    import ba; F = [[(lambda r: mp.mpf(int(r.p))/int(r.q))(sp.Rational(ba.ns["F"][p, a])) for a in range(6)] for p in range(6)]; Nc = len(c); X, Y = [mp.mpf(float(v)) for v in c.real], [mp.mpf(float(v)) for v in c.imag]; L = A = mp.mpf(0)
    T = [(w/2, [sum(F[p][a]*x**p for p in range(6)) for a in range(6)], [sum(p*F[p][a]*x**(p - 1) for p in range(1, 6)) for a in range(6)]) for h in (0, 1) for g, w in gauss(ng) for x in [(g + h)/2]]
    for j in range(Nc):
        ix = [(j + a - 2) % Nc for a in range(6)]; x0, y0 = X[ix[2]], Y[ix[2]]; xs, ys = [X[i] - x0 for i in ix], [Y[i] - y0 for i in ix]
        for w, S, D in T:
            x, y, u, v = (mp.fsum(a*b for a, b in zip(P, Q)) for P, Q in ((S, xs), (S, ys), (D, xs), (D, ys))); L += w*mp.sqrt(u*u + v*v); A += w*((x + x0)*v - (y + y0)*u)/2
    return L, A
def bn(c, g): L, A = nagasa(c); d = L - 2*mp.sqrt(mp.pi*A); assert d > -mp.mpf(10)**-40; return mp.sqrt(2*mp.mpf(repr(float(g)))*max(d, 0)), d, L, A
if __name__ == "__main__":
    import run980 as Q; a = sys.argv[1:]; Q.KAZU = os.path.abspath(a[a.index("--kazu") + 1]) if "--kazu" in a else None; Q.prepare(os.path.basename(a[0].rstrip("/"))); f = a[0].rstrip("/") + "/s_000.npz"
    if os.path.exists(f): assert (np.load(f)["c1"] == Q.c0).all(), "the kept start is another curve"
    b, d, L, A = bn(Q.c0, Q.D.SGM); print(json.dumps(dict(name=os.path.basename(a[0].rstrip("/")), B_N=mp.nstr(b, 17), L_minus=mp.nstr(d, 17), L_h=mp.nstr(L, 25), A=mp.nstr(A, 25), keta=mp.mp.dps)))
