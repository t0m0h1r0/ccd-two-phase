"""作った入力（偽の置き場）を書く。実の走りの物は 1 つも読まない。
python -I tsukuri_b_dan2_256.py <moto> <980_LINES_M4_256.md> <kotei980.json> <書き先> [場合の名 ...]
moto：git show 7b53d457:… で取り出した ba.py・a14.py・curve.py・t4.py（crest/step/）と bn980.py（980_dai/）を置いた所。曲線の値・長さ・B_N は、読みの台本でなく、この元の台本の側で数える。
書き先/<場合の名>/dan1/<走りの名>/ に、実の置き場と同じ形の log・gate.jsonl・deguchi.json・s_*.npz・st_*.npz・bn.json。格子 36 は節点 24・歩 4、格子 48 は節点 32・歩 7（場合 zenchou の 2 本だけ、本の走りと同じ 720 と 1280）。
読むのは M4 の格子 36 の 8 本と格子 48 の 2 本だけ。場合 zenbu には、読んではいけない走り（S・格子 24・格子 60。中身は読めない字）も置く。
書き先/<場合の名>/kotei980.json は、歩の数が 4 になるように T だけを替えた数の紙の写しで、読みの台本にはこれを渡す（head の sha256 の kotei980.json は、この写しの SHA-256）。
場合の名と、期待する読みは BAAI。"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
import sys, json, math, hashlib, copy
import numpy as np

N, NC, M, R, GA, TAU = 36, 24, 4, .26, .1, 1.8 / 1296
ICHI = {"1": (0, 0), "2": (.31, .17), "3": (.5, .23)}
KUMI = {"MA": [f"MA_{d}_36_{p}" for d in "hl" for p in "123"] + [f"MC_{d}_36_1" for d in "hl"], "MA48": ["MA_h_48_1", "MA_l_48_1"]}
NA_M = KUMI["MA"] + KUMI["MA48"]
HOKA = [f"{k}_{n}" for k in ("MA_l", "MA_h", "S0_l", "S2_h") for n in ("24_1", "36_1", "48_1", "60_1") if k[0] == "S" or n in ("24_1", "60_1")]      # 読まない走りの名（中身は読めない字）
HYOU_SM = "2d697b279ba850b55f1500a20d49d2da3d5614306db6a88e767c0bfa75cbfaa7"      # 前の表 980_LINES.md（f3e581bf）の SHA-256
MO = {}


def moto(d):
    """元の台本の側の道具（curve・t4・bn980）"""
    if not MO:
        sys.path.insert(0, d)
        import curve, t4, bn980
        memo = {}

        def bn(c, g):                            # 同じ曲線は 1 度だけ数える
            k = c.tobytes()
            if k not in memo:
                memo[k] = bn980.bn(c, g)
            return memo[k]
        MO.update(evalz=curve.evalz, area=curve.area_quad, Op=t4.Op, bn=bn, mp=bn980.mp)
    return MO


def hokan(z):
    """点 z を通る曲線の係数。節点の値は 8/15、2/9、1/90"""
    n = len(z)
    a = np.zeros((n, n))
    for i in range(n):
        for k, v in ((0, 8 / 15), (1, 2 / 9), (-1, 2 / 9), (2, 1 / 90), (-2, 1 / 90)):
            a[i, (i + k) % n] += v
    return np.linalg.solve(a, z)


def marui(ctr, r=R, fukintou=False, yama=0., m=3):
    t = 2 * np.pi * np.arange(NC) / NC
    if fukintou:
        t = t + .02 * np.sin(2 * t + .7)
    return hokan(ctr + r * (1 + yama * np.cos(m * t)) * np.exp(1j * t))


def nagasa(c):
    o = MO["Op"](c)
    return float(o.W @ o.sp)


DAIHON = "run980.py start145.py kotei980.py mondai980.py nami980.py kn980.py stop.py fastA.py fastpy.py r3t.py r3o2.py r3r_d.py r2space.py r2move.py r3g.py theta.py".split()      # run980.py の files の名


def kotei_utsushi(kotei, saki, T=M * TAU, tau_h2=1.8):
    """数の紙の写し。歩の数 T N^2/tau_h2 が、作った入力の歩の数（4）になるように、T（と tau_h2）だけを替える。(SHA-256, T)"""
    q = json.load(open(kotei, encoding="utf-8"))
    if T is not None:
        q["S"]["T"]["v"] = q["M"]["T"]["v"] = T
        q["kyotsu"]["tau_h2"]["v"] = tau_h2
    with open(saki, "w", encoding="utf-8") as f:
        json.dump(q, f, ensure_ascii=False, indent=1)
    return hashlib.sha256(open(saki, "rb").read()).hexdigest(), q["S"]["T"]["v"]


def head(name, hyou, ks, T):
    """run980.py（7b53d457・242c7efd で同じ字）の head と同じ欄。256 点と新しい表"""
    k, d, _, p = name.split("_")
    mu = dict(muL=.01, muH=.01) if k == "MA" else dict(muL=1e-4, muH=.01) if d == "l" else dict(muL=.01, muH=1e-4)      # c（MC）は粘性比 100、重い相が .01
    lo, hi = 1. / 1000, 1.
    ctr = .5 + np.array(ICHI[p]) / N
    return dict(name=name, kind=k, drop=d, pos=p, kazu=None, hyou=hyou, notes={}, ten=256, kn=True, U=[0., 0.], N=N, Nc=NC, M=M, r=1e3 if d == "l" else 1e-3, rL=lo if d == "l" else hi, rH=hi if d == "l" else lo,
                **mu, theta=.08, SGM=GA, R=R, center=ctr.tolist(), T=T, tau=T / M, force=False, load=False,
                NTH=256 * NC, WT="mass", WL=lo / (lo + hi) if d == "l" else hi / (lo + hi), CQ=.01, DEEP=0, sha256={**{f: "0" * 64 for f in DAIHON}, "kotei980.json": ks})


class Moto:
    """走り 1 本の元の数。write で log などにする"""
    def __init__(s, name, hyou, ks, T):
        s.name, s.h, s.kata = name, head(name, hyou, ks, T), "MA"
        s.ctr = complex(*s.h["center"])
        s.cells = [[0, 0]] * (M + 1)
        s.P, s.yohaku = [0.] * M, [0.] * M       # yohaku：手の式に無い d の増え（恒等式をわざと壊す）
        s.dA, s.mu = [1e-17] * M, [1 / R] * M
        s.th, s.mp_, s.ds, s.de = [2e-12] * M, [5e-16] * M, [3e-16] * M, [2e-16] * M
        s.npts, s.ncur = 20000, 800
        s.ato, s.kowasu = [], []                 # ato(行の並び)：log にする前。kowasu(置き場)：書いた後
        if s.kata == "MA":
            s.c = [marui(s.ctr, yama=a, m=2) for a in np.linspace(.05, .01, M + 1)]
            s.E0, s.Phi, s.s = .05, [.02 / M] * M, [1e-9 * (-1)**i for i in range(M)]
            s.ws, s.we, s.drop = [1e-12 * (-1)**i for i in range(M)], [1e-12] * M, [1e-13] * M
            s.L = [nagasa(c) for c in s.c]
            s.u, s.um = [.3] * (M + 1), [.4] * (M + 1)
        else:
            s.c = [marui(s.ctr, fukintou=s.kata == "S2")] * (M + 1)
            a = 1e-13 if s.kata != "S2" else 1.2e-7
            s.u = [a * v for v in (0., .5, .9, 1., .8)]
            s.um = [10 * v for v in s.u]
            s.ws, s.we, s.drop, s.s = [a * 1e-16] * M, [a * 1e-16] * M, [1e-33] * M, [0.] * M
            s.Phi = None

    def mae(s, k):
        """V（終わり）：力の仕事も入れる"""
        return s.E0 + GA * (s.L[0] - 2 * math.sqrt(math.pi * MO["area"](s.c[0]))) + sum(max(p, 0.) for p in s.P[:k])

    def d(s, n):
        return -2 * s.ws[n] - s.we[n] - s.drop[n] + GA * s.mu[n] * s.dA[n] + s.yohaku[n]

    def tsumu(s):
        """E^+（M + 1 個）と E^-（M 個）、L"""
        if s.kata == "MA":
            Ep, Em = [s.E0], []
            for n in range(M):
                Em.append(Ep[n] - GA * (s.L[n + 1] - s.L[n]) + s.P[n] - s.Phi[n] + s.d(n))
                Ep.append(Em[n] + s.s[n])
            return Ep, Em, s.L
        Ep = [u * u / 2 for u in s.u]            # 止まった形：長さの縮みが、速さと散逸に替わる
        s.Phi = s.Phi or [.1 * s.u[n + 1]**2 for n in range(M)]
        L = [nagasa(s.c[0])]
        for n in range(M):
            L.append(L[n] - (Ep[n + 1] - Ep[n] + s.Phi[n] - s.d(n)) / GA)
        return Ep, Ep[1:], L

    def write(s, d):
        os.makedirs(d)
        Ep, Em, L = s.tsumu()
        A = [MO["area"](c) for c in s.c]
        nan = math.nan
        rec = [dict(k=0, e_L=0., mass_L=A[0], mass_H=1 - A[0], e_H=0., e_G=0., E=Ep[0], mom=[0., 0.], area=A[0], sat=1e-16, umax_L=s.um[0] / 2, umax_H=s.um[0], u_rho=s.u[0], kin_U=Ep[0], surf_U=0.)]
        for n in range(M):
            kn = dict(work_s=s.ws[n], work_e=s.we[n], dual_s=s.ds[n], dual_e=s.de[n], abs_work_s=abs(s.ws[n]) * 9, abs_work_e=abs(s.we[n]) * 9, drop=s.drop[n], dA=s.dA[n], mu=s.mu[n], L0=L[n], L1=L[n + 1], sg=GA,
                      before=Ep[n], after=Em[n], abs_visc=s.Phi[n], abs_force=0., n_pts=s.npts, n_curve=s.ncur, ndof=[900, 900], secs=.01, cpu=.01, rss_up_GB=0.)
            rec.append(dict(k=n + 1, cells=list(s.cells[n + 1]), stop=dict(curve_it=9, curve=1e-17, solve=1e-15, theta=s.th[n], theta_it=[1e-12], map=s.mp_[n]), e_L=1e-9, mass_L=A[n + 1], mass_H=1 - A[n + 1], e_H=1e-9, e_G=1e-9,
                            E=Ep[n + 1], mom=[0., 0.], area=A[n + 1], sat=1e-16, umax_L=s.um[n + 1] / 2, umax_H=s.um[n + 1], u_rho=s.u[n + 1], kin_U=Ep[n + 1], surf_U=0., dsurf=GA * (L[n + 1] - L[n]), work=s.P[n],
                            E_step=dict(before=Ep[n], after=Em[n], visc=s.Phi[n]), kn=kn, q_mid=1e-15, q_end=1e-15, resid=1e-12, bad_w=0., secs=float(n)))
        J = [dict(head=dict(s.h, start_sha256=hashlib.sha256(s.c[0].tobytes()).hexdigest())), dict(lines=dict(curve=1e-14), CQ=.01)] + [dict(rec=q) for q in rec] + [dict(done=True, secs=1., cpu=1., peak_GB=.5, E_next=[Ep[M], Ep[M]])]
        for f in s.ato:
            J = f(J) or J
        with open(d + "/log", "w") as f:
            f.writelines(json.dumps(q) + "\n" for q in J)
        with open(d + "/gate.jsonl", "w") as f:
            f.writelines(json.dumps(dict(k=k, q=1e-15, qend=1e-15)) + "\n" for k in (1, *range(10, M + 1, 10)))
        for k, c in enumerate(s.c):
            sh = complex(*s.cells[k]) / N
            np.savez(f"{d}/s_{k:03d}.npz", c1=c - sh if sh else c, y1=np.ones(5) * s.u[k], cells=np.array(s.cells[k]))
            if k:
                np.savez(f"{d}/st_{k:03d}.npz", cm=(s.c[k - 1] + c) / 2 - sh, ym=np.ones(5) * s.u[k], t=(k - .5) * s.h["tau"])
        if s.kata != "MA":
            b, x, l, a = MO["bn"](s.c[0], GA)
            t = MO["mp"].nstr
            json.dump(dict(name=s.name, B_N=t(b, 17), L_minus=t(x, 17), L_h=t(l, 25), A=t(a, 25), keta=50), open(d + "/bn.json", "w"))
        sha = lambda f: hashlib.sha256(open(f, "rb").read()).hexdigest()
        json.dump(dict(name=s.name, steps=M, core_h=0., GB=.5, cells=list(s.cells[-1]), yuugen_de_nai_ran=[], log_sha256=sha(d + "/log"), gate_sha256=sha(d + "/gate.jsonl"), commit="0" * 40), open(d + "/deguchi.json", "w"))
        for f in s.kowasu:
            f(d)


# ---- 場合。BAAI[名] = (替え方 {走り: 関数}, 期待 {走り: (外の線, 行, 語, complete)}, 紙の期待 {紙: (行, 語)})。書かない走りは「全部内・語はまだ出ない」
BAAI = {}


def baai(na, kae, ki, MA=(None, None), M48=(None, None)):
    BAAI[na] = (kae, ki, dict(MA=MA, MA48=M48))


def oku(**k):
    return lambda q: [setattr(q, a, v(q) if callable(v) else v) for a, v in k.items()]


FAIL_M, HAN = (5, "未達"), "判定不能"
A, C = "MA_l_36_2", "MC_h_36_1"
kae1 = lambda x, i, v: [v if j == i else w for j, w in enumerate(x)]
V = lambda q: q.mae(M)


def K(q, n):
    """手で書いた K_n（読みの台本とは別に）"""
    Ep, Em, L = q.tsumu()
    return (Ep[n] + Em[n] + GA * L[n] + GA * L[n + 1] + abs(q.P[n]) + q.Phi[n]) * (q.npts + 2 * q.ncur) / 2**53 + 2 * abs(q.ws[n]) + abs(q.we[n]) + abs(GA * q.mu[n] * q.dA[n])


baai("zenbu", {}, {})
baai("sen1", {A: oku(s=lambda q: kae1(q.s, 1, 5e-4 * V(q)), Phi=lambda q: kae1(q.Phi, 1, 0.))}, {A: ("1", *FAIL_M, True)}, MA=FAIL_M)
baai("sen1a", {A: oku(yohaku=lambda q: [0, 5e-4 * V(q), 0, 0], Phi=lambda q: kae1(q.Phi, 1, 1e-3 * V(q)))}, {A: ("1a", *FAIL_M, True)}, MA=FAIL_M)
baai("sen2", {A: oku(ws=lambda q: [-1.18e-5 * V(q)] * M, s=lambda q: [2.375e-4 * V(q)] * M)}, {A: ("2", *FAIL_M, True)}, MA=FAIL_M)
baai("sen3", {A: oku(drop=lambda q: kae1(q.drop, 2, .02 * V(q)))}, {A: ("3", *FAIL_M, True)}, MA=FAIL_M)
baai("sen4", {A: oku(s=lambda q: [-1.5e-3 * V(q), 1.5e-3 * V(q), 0., 0.])}, {A: ("4", *FAIL_M, True)}, MA=FAIL_M)
baai("ma_chikara", {A: oku(P=[.001, -.002, .003, 0.])}, {})      # 仕事が在る時の W・P・V の足し方（MA には無い形。式だけを見る）
baai("gyou3_phi", {A: oku(Phi=[1e-4] * M, s=lambda q: kae1(q.s, 1, .11 * V(q)))}, {A: ("1 2 4", 3, HAN, True)}, MA=(3, HAN))
baai("gyou3_E", {A: oku(Phi=[.005] * M, P=[.0048] * M)}, {A: ("", 3, HAN, True)}, MA=(3, HAN))
baai("gyou4", {A: oku(we=lambda q: [6e-5 * V(q)] * M)}, {A: ("", 4, HAN, True)}, MA=(4, HAN))
baai("kikime_2V", {A: oku(s=lambda q: kae1(q.s, 1, 2e-3 * V(q)), yohaku=lambda q: [0, 0, -2e-3 * V(q), 0])}, {A: ("2 4", *FAIL_M, True)}, MA=FAIL_M)
baai("kikime_K2", {A: oku(s=lambda q: kae1(q.s, 1, K(q, 1) / 2))}, {})
baai("kikime_1a", {A: oku(yohaku=lambda q: [0, q.Phi[1] / 2, 0, 0])}, {A: ("1a 2", *FAIL_M, True)}, MA=FAIL_M)
# 線のすぐ内側（上の「外」と同じ作りで、量だけ小さい）
baai("sen1_uchi", {A: oku(Phi=lambda q: kae1(q.Phi, 1, 0.), s=lambda q: kae1(q.s, 1, K(q, 1) / 2))}, {})
baai("sen1a_uchi", {A: oku(yohaku=lambda q: [0, K(q, 1) / 2, 0, 0])}, {})
baai("sen2_uchi", {A: oku(ws=lambda q: [-1.18e-5 * V(q)] * M, s=lambda q: [2.2e-4 * V(q)] * M)}, {})
baai("sen3_uchi", {A: oku(drop=lambda q: kae1(q.drop, 2, .0099 * V(q)))}, {})
baai("sen4_uchi", {A: oku(s=lambda q: [-.99e-3 * V(q), .99e-3 * V(q), 0., 0.])}, {})
baai("gyou4_uchi", {A: oku(we=lambda q: [2.4e-5 * V(q)] * M)}, {})

B = "MA_h_36_1"                                  # 前の版の欠けの場合を、M4 の走りに当て直す
baai("cells", {A: oku(cells=[[0, 0], [0, 0], [0, 0], [3, 0], [3, 0]])}, {})
KOTEI = {"hosuu_720": dict(T=None), "zenchou": dict(T=None)}      # 書かない場合は、4 歩に合わせた写し。T=None は、数を替えない写し（720 歩・1280 歩）
D48, E48 = "MA_h_48_1", "MA_l_48_1"
HO = {"zenchou": {C: 720, D48: 1280}}            # 歩の数が、格子 36 で 4・格子 48 で 7 でない走り
kake =lambda *n: {k: ("", None, None, False) for k in n}


def jk(f):
    return lambda q: q.ato.append(f)


def kw(f):
    return lambda q: q.kowasu.append(f)


def rec(J, k):
    return next(q["rec"] for q in J if q.get("rec", {}).get("k") == k)


baai("ho_kake", {B: jk(lambda J: [q for q in J if q.get("rec", {}).get("k") != 2])}, kake(B))
baai("ran_kake", {B: jk(lambda J: rec(J, 3)["kn"].pop("dual_s") and None)}, kake(B))
baai("ran_kake_M", {A: jk(lambda J: rec(J, 4)["E_step"].pop("before") and None)}, kake(A))
baai("nan_S", {A: jk(lambda J: rec(J, 2).update(u_rho=math.nan))}, kake(A))
baai("nan_M", {A: jk(lambda J: rec(J, 1)["kn"].update(work_s=math.nan))}, kake(A))
baai("inf", {B: jk(lambda J: rec(J, 4).update(umax_L=math.inf))}, kake(B))
baai("nan_hoka", {B: jk(lambda J: rec(J, 0).update(e_L=math.nan, sat=math.inf))}, {})      # 読みに使わない欄だけ
baai("hyou_head", {A: lambda q: q.h.update(hyou="0" * 64)}, kake(A))
baai("tomatta", {A: jk(lambda J: J[:4] + [dict(died=2, why="RuntimeError: stop line not reached")])}, kake(A))
baai("owari_nai", {B: jk(lambda J: J[:-1])}, kake(B))
baai("E_next_nai", {A: jk(lambda J: J[-1].pop("E_next") and None)}, kake(A))
baai("s_nai", {A: kw(lambda d: os.remove(d + "/s_002.npz"))}, kake(A))
baai("st_nai", {A: kw(lambda d: os.remove(d + "/st_003.npz"))}, kake(A))
baai("s_nan", {B: kw(lambda d: np.savez(d + "/s_002.npz", c1=np.full(NC, math.nan + 0j), y1=np.ones(5), cells=np.zeros(2, int)))}, kake(B))
baai("mon_nai", {B: kw(lambda d: os.remove(d + "/gate.jsonl"))}, kake(B))
def log_kaeru(d):
    """出口の記録の後に、log の終わりの行の秒だけが替わった（読める形のまま、SHA-256 が合わない）"""
    t = open(d + "/log").read()
    assert t.count('"done": true, "secs": 1.0') == 1
    open(d + "/log", "w").write(t.replace('"done": true, "secs": 1.0', '"done": true, "secs": 2.0'))


baai("log_kae", {B: kw(log_kaeru)}, kake(B))
baai("log_kire", {A: kw(lambda d: open(d + "/log", "r+").truncate(os.path.getsize(d + "/log") - 9))}, kake(A))
baai("bussei", {A: lambda q: q.h.update(rL=.002)}, kake(A))
baai("hosuu_720", {}, kake(*NA_M))        # 固定の数は 720 歩・1280 歩、走りは 4 歩・7 歩
baai("zenchou", {}, kake(*[n for n in NA_M if n not in (C, D48)]))      # 2 本だけ、本の走りと同じ 720 歩・1280 歩
baai("hosuu_24", {A: lambda q: q.h.update(M=320, tau=q.h["T"] / 320)}, kake(A))
baai("koushi_24", {C: lambda q: q.h.update(N=24, Nc=16)}, kake(C))
baai("nensei_C1", {C: lambda q: q.h.update(muL=.01, muH=.01)}, kake(C))                 # c が粘性比 1
baai("nensei_C_gyaku", {C: lambda q: q.h.update(muL=1e-4, muH=.01)}, kake(C))           # 重い相と軽い相が逆
baai("nensei_C10", {C: lambda q: q.h.update(muH=1e-3)}, kake(C))                         # 粘性比 10
baai("nensei_A100", {A: lambda q: q.h.update(muL=1e-4)}, kake(A))                       # a が粘性比 100
baai("ho_tarinai", {C: jk(lambda J: J[:-2] + J[-1:]), D48: jk(lambda J: J[:-2] + J[-1:])}, kake(C, D48))      # 終わりの行は在るが、最後の歩が無い
baai("hosuu_48", {D48: lambda q: q.h.update(M=4, tau=q.h["T"] / 4)}, kake(D48))         # 格子 48 の走りの歩の数が、格子 36 の物
baai("sen1_48", {D48: oku(s=lambda q: kae1(q.s, 1, 5e-4 * V(q)), Phi=lambda q: kae1(q.Phi, 1, 0.))}, {D48: ("1", *FAIL_M, True)}, M48=FAIL_M)
baai("sen4_48", {E48: oku(s=lambda q: [-1.5e-3 * V(q), 1.5e-3 * V(q)] + [0.] * (M - 2))}, {E48: ("4", *FAIL_M, True)}, M48=FAIL_M)
baai("sen4_uchi_48", {E48: oku(s=lambda q: [-.99e-3 * V(q), .99e-3 * V(q)] + [0.] * (M - 2))}, {})
baai("gyou4_48", {D48: oku(we=lambda q: [6e-5 * V(q)] * M)}, {D48: ("", 4, HAN, True)}, M48=(4, HAN))
baai("tomatta_48", {D48: jk(lambda J: J[:4] + [dict(died=2, why="RuntimeError: stop line not reached")])}, kake(D48))
baai("nai_48", {n: (lambda q: q.kowasu.append(lambda d: os.rename(d, d + ".doko"))) for n in (D48, E48)}, kake(D48, E48))      # 格子 48 がまだ無い
for _t, _k in ((C, "C"), ("MC_l_36_1", "Cl")):    # c も a・b と同じ線と語の表
    baai("sen1_" + _k, {_t: oku(s=lambda q: kae1(q.s, 1, 5e-4 * V(q)), Phi=lambda q: kae1(q.Phi, 1, 0.))}, {_t: ("1", *FAIL_M, True)}, MA=FAIL_M)
    baai("sen4_" + _k, {_t: oku(s=lambda q: [-1.5e-3 * V(q), 1.5e-3 * V(q), 0., 0.])}, {_t: ("4", *FAIL_M, True)}, MA=FAIL_M)
    baai("sen4_uchi_" + _k, {_t: oku(s=lambda q: [-.99e-3 * V(q), .99e-3 * V(q), 0., 0.])}, {})
    baai("gyou4_" + _k, {_t: oku(we=lambda q: [6e-5 * V(q)] * M)}, {_t: ("", 4, HAN, True)}, MA=(4, HAN))
    baai("tomatta_" + _k, {_t: jk(lambda J: J[:4] + [dict(died=2, why="RuntimeError: stop line not reached")])}, kake(_t))
baai("hosuu", {B: lambda q: q.h.update(M=5, tau=q.h["T"] / 5)}, kake(B))
baai("tau", {A: lambda q: q.h.update(tau=q.h["tau"] * 1.01)}, kake(A))
baai("T", {A: lambda q: q.h.update(T=1., tau=.25)}, kake(A))
baai("kotei_sha", {B: lambda q: q.h["sha256"].update({"kotei980.json": "0" * 64})}, kake(B))
baai("kotei_sha_nai", {A: lambda q: q.h.pop("sha256")}, kake(A))
menseki_kae = lambda k, e: jk(lambda J: rec(J, k).update(area=rec(J, k)["area"] * (1 + e)))
baai("area_kuichigai_S", {A: menseki_kae(2, 2e-9)}, kake(A))
baai("area_kuichigai_M", {A: menseki_kae(0, -2e-9)}, kake(A))
baai("area_kuichigai_uchi", {A: menseki_kae(2, 5e-10)}, {})
baai("dir_nai", {B: kw(lambda d: os.rename(d, d + ".doko"))}, kake(B))
baai("kake_to_FAIL", {B: jk(lambda J: J[:-1]), A: oku(s=lambda q: [-1.5e-3 * V(q), 1.5e-3 * V(q), 0., 0.])}, {**kake(B), A: ("4", *FAIL_M, True)})

# ---- 頭の ten・hyou の照らし。違う走りは INVALID で、died が在っても INVALID が先
hd = lambda **k: lambda q: q.h.update(**k)
shinu = lambda J: J[:4] + [dict(died=2, why="RuntimeError: stop line not reached")]
def ryou(*f):
    return lambda q: [g(q) for g in f] and None


baai("ten_64", {A: hd(ten=64, NTH=64 * NC)}, kake(A))
baai("ten_255", {B: hd(ten=255)}, kake(B))
baai("ten_nai", {A: lambda q: q.h.pop("ten")}, kake(A))
baai("ten_ji", {B: hd(ten="256")}, kake(B))
baai("ten_shousuu", {A: hd(ten=256.)}, kake(A))
baai("ten_ryouhou", {A: hd(ten=64), B: hd(ten=64)}, kake(A, B))
baai("ten_died", {A: ryou(hd(ten=64), jk(shinu))}, kake(A))
baai("hyou_mae", {B: hd(hyou=HYOU_SM)}, kake(B))
baai("hyou_nai", {A: lambda q: q.h.pop("hyou")}, kake(A))
baai("hyou_died", {B: ryou(hd(hyou=HYOU_SM), jk(shinu))}, kake(B))
baai("ten_hyou_died", {A: ryou(hd(ten=64, hyou=HYOU_SM), jk(shinu))}, kake(A))
baai("ten_to_FAIL", {A: hd(ten=64), B: oku(s=lambda q: [-1.5e-3 * V(q), 1.5e-3 * V(q), 0., 0.])}, {**kake(A), B: ("4", *FAIL_M, True)})
baai("ten_to_died", {A: hd(ten=64), B: jk(shinu)}, kake(A, B))
baai("ten_48", {E48: hd(ten=64)}, kake(E48))
baai("ten_48_died", {D48: ryou(hd(ten=64), jk(shinu))}, kake(D48))
baai("ten_C_died", {C: ryou(hd(ten=64), jk(shinu))}, kake(C))
baai("hajime_died", {B: jk(lambda J: J[:3] + [dict(died=1, why="LinAlgError: x")])}, kake(B))


# 頭の照らしで INVALID になる走り（ほかの欠けは、読めないの訳のまま）
TERASU = dict(hyou_head=(A,), ten_64=(A,), ten_255=(B,), ten_nai=(A,), ten_ji=(B,), ten_shousuu=(A,), ten_ryouhou=(A, B), ten_died=(A,), hyou_mae=(B,), hyou_nai=(A,), hyou_died=(B,), ten_hyou_died=(A,), ten_to_FAIL=(A,), ten_to_died=(A,), ten_C_died=(C,), ten_48=(E48,), ten_48_died=(D48,))


def tsukuru(na, hyou, kotei, saki):
    """場合 na の置き場と、読みに渡す数の紙の写し（saki/na/kotei980.json）を書く。{走り: 元の数}"""
    global N, NC, M
    kae, *_ = BAAI[na]
    o = {}
    os.makedirs(f"{saki}/{na}")
    ks, T = kotei_utsushi(kotei, f"{saki}/{na}/kotei980.json", **KOTEI.get(na, {}))
    if na == "zenbu":
        for x in HOKA:
            os.makedirs(f"{saki}/{na}/dan1/{x}")
            open(f"{saki}/{na}/dan1/{x}/log", "w").write("yomenai\n")
    for n in NA_M:
        N = int(n.split("_")[2]); NC = 2 * N // 3; M = HO.get(na, {}).get(n, 4 if N == 36 else 7)
        q = o[n] = Moto(n, hyou, ks, T)
        if n in kae:
            kae[n](q)
        q.write(f"{saki}/{na}/dan1/{n}")
    N, NC, M = 36, 24, 4
    return o


if __name__ == "__main__":
    moto(os.path.abspath(sys.argv[1]))
    h = hashlib.sha256(open(sys.argv[2], "rb").read()).hexdigest()
    for na in sys.argv[5:] or BAAI:
        tsukuru(na, h, sys.argv[3], sys.argv[4])
    print("written", len(sys.argv[5:] or BAAI))
