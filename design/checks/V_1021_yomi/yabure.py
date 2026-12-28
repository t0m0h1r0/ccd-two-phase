"""kurabe.py の「上へ丸めの破れ」の中身を分ける：dL（下回る）・dH（下回る）・dH（上へ離れすぎ）を別に数え、相対の離れを出す。使い方：yabure.py 木の根"""
import sys, json
from fractions import Fraction as Fr
from mpmath import iv
R = sys.argv[1] + "/design/checks/1021_kazoe/"; u = Fr(1, 2**53); gam = lambda k: k*u/(1 - k*u); f = float
def K2up(prec): iv.prec = prec; s, m, e, _ = ((2*iv.pi)**2)._mpi_[1]; return Fr(int(m))*Fr(2)**int(e)
KH, KL = K2up(200), K2up(400)
for N in (24, 36, 48):
    d = json.load(open(R + f"atai_{N}.json")); La = Fr(d["Lambda_upper"]); wL, wH = Fr(float.fromhex(d["wL"])), Fr(float.fromhex(d["wH"])); h = Fr(1, N); c = {"dL<w(K2 は 200 ビットの上の端)": [], "dL<w(K2 は 400 ビットの上の端)": [], "dH<w": [], "dH>w(1+2^-90)": []}
    for s in d["steps"]:
        Sn, dL = Fr(s["S_n"]), Fr(s["dL"])
        for nm, K2 in (("200", KH), ("400", KL)):
            B = 2*K2*Fr(".0099")*(Fr(".2124") + Fr("6.3")*h + Fr("18.4")*h*h); w = (Fr(".666") + 8*h)*N*((1 + Fr(1, 2**20))*gam(65536)*La*(B + wL*Sn) + Fr("35.1")*gam(64)*wL*Sn)
            if dL < w: c[f"dL<w(K2 は {nm} ビットの上の端)"].append((s["k"], f(dL/w - 1)))
        for i in (0, 1):
            Ft, H, dH = Fr(s["Ft"][i]), Fr(float.fromhex(s["H"][i])), Fr(s["dH"][i]); w = abs(H - wH*Ft) + abs(wL + wH - 1)*abs(Ft) + 3*u*abs(H)
            if dH < w: c["dH<w"].append((s["k"], i, f(dH/w - 1), f(w - dH), f(H), f(Ft), f(wH*Ft - H)))
            if dH > w*(1 + Fr(1, 2**90)): c["dH>w(1+2^-90)"].append((s["k"], i, f(dH/w - 1), f(dH - w)))
    print(N, {k: len(v) for k, v in c.items()}); [print("  ", k, v[:4]) for k, v in c.items() if v]
