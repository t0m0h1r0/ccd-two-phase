"""自分の数え（ko_all.json。N の台本と値を開く前に commit した物）と、N の値（1021_kazoe/atai_*.json）を照らす。使い方：kurabe.py 木の根
N の値の側の和は、N の yomu.py を使わず、6.1 節の字から足し直す。"""
import sys, json
from fractions import Fraction as Fr
from mpmath import iv
R = sys.argv[1] + "/design/checks/"; me = json.load(open(R + "V_1021_yomi/ko_all.json")); u = Fr(1, 2**53); gam = lambda k: k*u/(1 - k*u); iv.prec = 200
def up(i): from_ = iv.mpf(i).b; s, m, e, _ = from_._mpi_[1]; return Fr(int(m))*Fr(2)**int(e)
K2 = up((2*iv.pi)**2); f = float
for N, M in ((24, 24), (36, 54), (48, 96)):
    d = json.load(open(R + f"1021_kazoe/atai_{N}.json")); S = [s for s in me["steps"] if s["N"] == N]; assert len(d["steps"]) == len(S) == M and [s["k"] for s in d["steps"]] == list(range(M)); La = Fr(d["Lambda_upper"]); wL, wH = Fr(float.fromhex(d["wL"])), Fr(float.fromhex(d["wH"]))
    h = Fr(1, N); D = Fr(".666") + 8*h; B = 2*K2*Fr(".0099")*(Fr(".2124") + Fr("6.3")*h + Fr("18.4")*h*h); tau = Fr(75, 1000)/M; g = Fr(1, 10)/Fr(N)**4; mx = dict(Ft=0, F=0, E=0, dH=0, Sn=0, dL_mine_formula=0, dL=0); hi = lo = hi2 = Fr(0); sm = dict(d=Fr(0), E=Fr(0), dH=Fr(0), dL=Fr(0)); nq = 0; bad = 0; e_ok = True
    for s, o in zip(d["steps"], S):
        nq += s["nq"] != o["n_q"]; Sn = Fr(s["S_n"]); dL = Fr(s["dL"]); w = D*N*((1 + Fr(1, 2**20))*gam(65536)*La*(B + wL*Sn) + Fr("35.1")*gam(64)*wL*Sn); mx["dL_mine_formula"] = max(mx["dL_mine_formula"], abs(f(dL/w - 1))); bad += dL < w*(1 - Fr(1, 2**120)); mx["Sn"] = max(mx["Sn"], abs(f(Sn) - o["S_n"])); mx["dL"] = max(mx["dL"], abs(f(dL)/o["dL"] - 1))
        for i, c in enumerate("xy"):
            Ft, F, E, dH, H = Fr(s["Ft"][i]), Fr(s["F_mid"][i]), Fr(s["E"][i]), Fr(s["dH"][i]), Fr(float.fromhex(s["H"][i])); w = abs(H - wH*Ft) + abs(wL + wH - 1)*abs(Ft) + 3*u*abs(H); bad += dH < w or dH > w*(1 + Fr(1, 2**90)); df = abs(Ft - F)
            mx["Ft"] = max(mx["Ft"], abs(f(Ft) - o[c]["Ft"])); mx["F"] = max(mx["F"], abs(f(F) - o[c]["F"])); mx["E"] = max(mx["E"], abs(f(E)/o[c]["E"] - 1)); mx["dH"] = max(mx["dH"], abs(f(dH) - o[c]["dH"])); hi += tau*(df + E + dH + dL); lo += tau*max(Fr(0), df - E - dH - dL)
            for k, v in (("d", df), ("E", E), ("dH", dH), ("dL", dL)): sm[k] += tau*v
            hi2 += tau*(Fr(abs(o[c]["d"])) + Fr(o[c]["E"]) + Fr(o[c]["dH"]) + w*0 + D*N*((1 + Fr(1, 2**20))*gam(65536)*La*(B + wL*Fr(o["S_n"])) + Fr("35.1")*gam(64)*wL*Fr(o["S_n"])))
    print(N, "最大の差", {k: float(f"{v:.3g}") for k, v in mx.items()}, "n_q の違う歩", nq, "上へ丸めの破れ", bad); print("  N の値から足し直した", dict(q_up=f"{f(hi/g):.8e}", q_lo=f(lo/g), **{k: f"{f(v):.6e}" for k, v in sm.items()}), "Λ", f(La)); print("  自分の数え", dict(q_up=me["grid"][str(N)]["q_up"], N_no_Lambda_de=f"{f(hi2/g):.8e}"), "coef", d["coef_sums"], d["n"], d["bits"], d["terms"])
