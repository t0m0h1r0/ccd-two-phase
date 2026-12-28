"""#980：log の素の和から、E・d_n・s_n・r_n と K_n の候補を組み立てる（計算の台本を読まない。合否の線は当てない）。
表の 2 字が決まったら、TERMS・COUNT・EPS・RES から 1 つずつと、E_n^+ の "furui"／"jibun" の 1 つを選ぶ。ここでは選ばない。"""
import json, itertools, math
EPS = dict(u=2.**-53, eps=2.**-52)                                         # 倍精度の丸め：半分の幅か、幅か
def load(d):
    """head, 歩の記録の並び, 終わりの欄"""
    h, r, e = None, [], {}
    for l in open(d + "/log"):
        q = json.loads(l); h = q.get("head", h); e = q if "done" in q or "paused" in q else e
        if "rec" in q: assert q["rec"]["k"] == len(r), "a step is missing"; r.append(q["rec"])
    return h, r, e
def terms(a, sg):
    """積んだ項の絶対値の和の候補。kou：式の項（E 前後、sg L 前後、仕事、散逸）。hiki：L は差で 1 つ。gyouretsu：散逸と仕事を行列の要素ごとの絶対値で"""
    k = a["kn"]; E = a["E_step"]["before"] + a["E_step"]["after"]; L = sg*(k["L0"] + k["L1"]); P, V = abs(a["work"]), abs(a["E_step"]["visc"])
    return dict(kou=E + L + P + V, hiki=E + abs(a["dsurf"]) + P + V, gyouretsu=E + L + k["abs_force"] + k["abs_visc"])
def terms_U(a, sg):
    """線 12 の形：u' - U と L' - L_0"""
    k = a["kn"]; return dict(kou=k["before_U"] + k["after_U"] + abs(a["dsurf"]) + abs(a["E_step"]["visc"]), gyouretsu=k["before_U"] + k["after_U"] + abs(a["dsurf"]) + k["abs_visc"])
def count(a): k = a["kn"]; return dict(kou=6, ten=k["n_pts"], tenkyoku=k["n_pts"] + 2*k["n_curve"], jiyudo=max(k["ndof"]))
def res(a, U=False):
    """反復の残りがする仕事の上界の候補。wa：内積の絶対値。youso：成分ごとの絶対値の和（U の時は wa だけ）"""
    k = a["kn"]; return dict(wa=2*abs(k["work_s_U"]) + abs(k["work_e_U"])) if U else dict(wa=2*abs(k["work_s"]) + abs(k["work_e"]), youso=2*k["abs_work_s"] + k["abs_work_e"])
def men(a): k = a["kn"]; return dict(nashi=0., tasu=abs(k["sg"]*k["mu"]*k["dA"]))       # 面積の残り sg mu (A1 - A0) を足すか（980_LINES.md の K5）
def K(a, sg, U=False):
    """{(項, 数, 丸め, 残り, 面積): K_n}"""
    t, n, r, m = (terms_U if U else terms)(a, sg), count(a), res(a, U), men(a); return {(i, j, e, w, b): t[i]*n[j]*EPS[e] + r[w] + m[b] for i, j, e, w, b in itertools.product(t, n, EPS, r, m)}
def shiki(a, U=False):
    """手の式の右辺（反復の残り、終わりの射影の落ち、面積の残り）"""
    k = a["kn"]; s, e = (k["work_s_U"], k["work_e_U"]) if U else (k["work_s"], k["work_e"]); return -2*s - e - k["drop"] + k["sg"]*k["mu"]*k["dA"]
def narabi(r, end, U=False):
    """歩ごとの d_n・s_{n+1}・r_n を、E^+ の 2 通りで。furui：次の歩が古い点で積む E。jibun：自分の点の E（meas）"""
    o = []; b = (lambda a: a["kn"]["before_U"]) if U else (lambda a: a["E_step"]["before"]); f = (lambda a: a["kn"]["after_U"]) if U else (lambda a: a["E_step"]["after"]); own = (lambda a: a["kin_U"]) if U else (lambda a: a["E"])
    for n in range(1, len(r)):
        a = r[n]; w = a["dsurf"] - a["work"] + a["E_step"]["visc"]; nx = b(r[n + 1]) if n + 1 < len(r) else end.get("E_next", [math.nan]*2)[int(U)]
        dA, dB = f(a) - b(a) + w, f(a) - own(r[n - 1]) + w; sA, sB = nx - f(a), own(a) - f(a)
        o.append(dict(k=n, d=dict(furui=dA, jibun=dB), s=dict(furui=sA, jibun=sB), r=dict(furui=dA + sA, jibun=dB + sB), sa=b(a) - own(r[n - 1]), shiki=shiki(a, U) if "kn" in a else math.nan))
    return o
def zan(a, h):
    """1 歩の残り e_n = 2 dual_s + dual_e + g (theta + map)、g = sqrt(rho_重 Phi_n/(tau mu_小))（980_tashikame.md 12.3 節、980_LINES.md 1.3 節）"""
    k = a["kn"]; return 2*k["dual_s"] + k["dual_e"] + math.sqrt(max(h["rL"], h["rH"])*max(a["E_step"]["visc"], 0.)/(h["tau"]*min(h["muL"], h["muH"])))*(a["stop"]["theta"] + a["stop"]["map"])
def yuka(r, h, k=None, s0=None):
    """床 F = 歩 1〜k の e_n の和。s0（同じ滴の S0 の記録の並び）が在れば、同じ時刻までの |u|_rho の最大の 10 倍を足す（S2）。S0・S1 は足さない"""
    k = k or len(r) - 1; F = sum(zan(q, h) for q in r[1:k + 1])
    if s0: g, w = s0; F += 10*max(q["u_rho"] for q in w if q["k"]*g["tau"] <= k*h["tau"]*(1 + 1e-12))
    return F
def V(r, h):
    """物差し V = E(0) + gamma (L(0) - 2 sqrt(pi A))（力の無い組。E(0) は古い点の求積）"""
    assert not h["force"]; return r[1]["E_step"]["before"] + h["SGM"]*(r[1]["kn"]["L0"] - 2*math.sqrt(math.pi*r[0]["area"]))
def Vk(r, h):
    """歩ごとの物差し [V_0, V_1, …]：V_k = E(0) + gamma (L(0) - 2 sqrt(pi A)) + 歩 1〜k の max(P_n, 0) の和、P_n は歩の欄 work（M4 の d の表の 2.1 節）。力の無い組では、どの k も V と同じ"""
    o = [r[1]["E_step"]["before"] + h["SGM"]*(r[1]["kn"]["L0"] - 2*math.sqrt(math.pi*r[0]["area"]))]
    for a in r[1:]: o.append(o[-1] + max(a["work"], 0.))
    return o
