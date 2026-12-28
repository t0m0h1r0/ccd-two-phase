"""Λ を、6.2 の字（[0,1] の 64 等分・区間の算術）のまま、節点ごとの Horner の形で、有理数の「中の値・半径」で数え直す（丸め無し）。
その Λ* で δ_L の式を数え、N の値のファイルの δ_L が全部の歩で上に在るかを見る。使い方：lam_horner.py 木の根"""
import sys, json
from fractions import Fraction as Fr
from mpmath import iv
R = sys.argv[1] + "/design/checks/"; B = [[Fr(v) for v in r] for r in json.load(open(R + "V_1021_yomi/ko_all.json"))["B"]]; u = Fr(1, 2**53); gam = lambda k: k*u/(1 - k*u); f = float
def side(T):
    top = Fr(0)
    for i in range(64):
        x, r = Fr(2*i + 1, 128), Fr(1, 128); s = Fr(0)
        for a in range(6):
            m = q = Fr(0)
            for row in reversed(T): m, q = m*x + row[a], abs(m)*r + x*q + q*r
            s += abs(m) + q
        top = max(top, s)
    return top
L0, L1 = side(B), side([[p*B[p][a] for a in range(6)] for p in range(1, 6)]); La = L0*L1; iv.prec = 400; s, m, e, _ = ((2*iv.pi)**2)._mpi_[0]; K2 = Fr(int(m))*Fr(2)**int(e)
print("Λ*", f(La), f(L0), f(L1))
for N in (24, 36, 48):
    d = json.load(open(R + f"1021_kazoe/atai_{N}.json")); h = Fr(1, N); b = 2*K2*Fr(".0099")*(Fr(".2124") + Fr("6.3")*h + Fr("18.4")*h*h); w = Fr(float.fromhex(d["wL"])); q = [Fr(s["dL"])/((Fr(".666") + 8*h)*N*((1 + Fr(1, 2**20))*gam(65536)*La*(b + w*Fr(s["S_n"])) + Fr("35.1")*gam(64)*w*Fr(s["S_n"]))) - 1 for s in d["steps"]]
    print(N, "Λ の値 / Λ* - 1 =", f(Fr(d["Lambda_upper"])/La - 1), "δ_L の比 - 1 の最小・最大", f(min(q)), f(max(q)), "下回る歩", sum(v < 0 for v in q))
