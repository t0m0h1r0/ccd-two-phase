"""例：落ち（波の片側の数え忘れ）に気づく小さい例。
作用素 B：間隔 r のスプライン f = Σ α_m φ̃(s/r − m) を、間隔 √2 の格子の点で読む（ℓ²）。入力は f の L² のノルム。
出力の波 θ には、入力の波 ω = θ + (2π/√2)l が、l の正負とも全部入る（折り返し）。
r = √2 なら、κ = π の所で ω = π/√2 と −π/√2 が同じ大きさで重なり、大きさは √2 倍（片側だけなら 1 倍）。
真の値は、周期の有限の行列の特異値（Fourier を使わない）。上界 ≥ 真、が崩れたら「外れ」。
"""
import sys
import numpy as np
from importlib import import_module
sys.path.insert(0, __file__.rsplit('/', 1)[0])
L = import_module('885_kaku_lib')
PI = np.pi
Q2 = np.sqrt(2)
P = 2*PI/Q2


def shin(r, ns, nl):
    """真の値：ns 個のスプライン、nl 個の格子の点（ns r = nl √2）。"""
    assert abs(ns*r-nl*Q2) < 1e-9
    per = ns*r
    B = np.zeros((nl, ns))
    for w in (-1, 0, 1):
        B += L.phi((np.arange(nl)[:, None]*Q2-np.arange(ns)[None]*r+w*per)/r)
    x, w = np.polynomial.legendre.leggauss(8)
    x = np.concatenate([(x+1)/2+k for k in range(ns)])
    w = np.tile(w/2, ns)
    F = sum(L.phi(x[:, None]-np.arange(ns)[None]+q*ns) for q in (-1, 0, 1))
    G = r*(F.T @ (w[:, None]*F))
    lw, U = np.linalg.eigh(G)
    return np.linalg.norm(B @ (U/np.sqrt(lw)) @ U.T, 2)


def ue(r, kata=False, J=6, n=4001):
    """上界：出力の波ごとに全部の入力を集める。B*B の、波を l ずらす塊の大きさの和（l = 0 も）。"""
    k = np.linspace(-PI, PI, n)
    js = L.hukumu(J, kata)
    S = lambda x: np.sqrt(sum(L.ph(x+2*PI*j)**2 for j in range(-8, 9)))
    s0 = S(k)
    if kata:      # 落ちの写し：入力の番号も、片側だけ
        s0 = np.sqrt(sum(L.ph(np.abs(k)+2*PI*j)**2 for j in js))
    tot = 0
    for l in L.hukumu(J, kata):
        m = 0
        for j in js:
            x = (np.abs(k) if kata else k)+2*PI*j
            y = x+r*P*l
            m = m+L.ph(x)*L.ph(y)/s0/S(y)
        tot = tot+np.abs(m)
    return np.sqrt(tot.max()/Q2/1.0)


if __name__ == '__main__':
    ng = 0
    for nm, r, ns, nl in [('r=√2', Q2, 32, 32), ('r=5√2/3', 5*Q2/3, 24, 40), ('r=2√2', 2*Q2, 16, 32)]:
        t = shin(r, ns, nl)
        a, b = ue(r), ue(r, True)
        unit = 1/np.sqrt(Q2)
        print(f'{nm}: 真 {t/unit:.5f}  全部 {a/unit:.5f} {"可" if a >= t-1e-9 else "外れ"}'
              f'  片側だけ {b/unit:.5f} {"可" if b >= t-1e-9 else "外れ"}（単位 (格子の間隔)^(-1/2)）')
        ng += a < t-1e-9
        if ns == nl:
            assert b < t-0.2, '例が落ちに気づかない'
            assert abs(t/unit-Q2) < 0.02
    print('例：', '全部を集めた式は 3 つとも可、片側だけの写しは r=√2 で外れ' if ng == 0 else '台本の誤り')
