"""d の読みの台本の試しの、作った入力（偽の置き場）を書く。実の走りの物は 1 つも読まない。
python -I tsukuri_md_b.py <moto> <kotei980.json> <書き先> [場合の名 ...]
moto：git show 36db540:… で取り出した ba.py・a14.py・curve.py・t4.py（crest/step/）と bn980.py（980_dai/）を置いた所。
曲線と記録の書き方は、隣の 980_yomi_b/tsukuri_b_dan2_256.py の道具を使う。走りは MD の 2 本、節点 24・歩 4。
書き先/<場合の名>/hon/<走りの名>/ と、歩の数が 4 になるように T だけを替えた数の紙 書き先/<場合の名>/kotei980.json。"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
import sys, json, math, hashlib
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(os.path.dirname(HERE), "980_yomi_b"))
import tsukuri_b_dan2_256 as TS

HYOU = "3a7a505a8a2c32b54e383e6740ee34682ac332b7dddfbaa9a5a5c6a7c3154017"
A, B = NA = ["MD_l_36_1", "MD_h_36_1"]
M, GA = 4, .1
P0 = [.004, -.005, .003, -.004]      # 正と負の仕事


class MD(TS.Moto):
    def __init__(s, name, ks, T):
        super().__init__(name, HYOU, ks, T)      # 作りは力の無い走りの枝（s.kata = MA）
        s.h.update(kind="MD", muL=.01, muH=.01, force=True, load=False)
        s.P = list(P0)


BAAI = {}      # 名 -> (替え方 {走り: 関数}, 期待 {走り: (札, 行, 外の線)}, 紙の (行, 語))


def baai(na, kae, ki=None, kami=(None, None)):
    BAAI[na] = (kae, ki or {}, kami)


def oku(**k):
    return lambda q: [setattr(q, a, v(q) if callable(v) else v) for a, v in k.items()] and None


def ryou(*f):
    return lambda q: [g(q) for g in f] and None


def jk(f):
    return lambda q: q.ato.append(f)


def kw(f):
    return lambda q: q.kowasu.append(f)


def gyou_kowasu(f):
    def g(d):
        t = open(d + "/log").read().splitlines(True)
        open(d + "/log", "w").write("".join(f(t)))
    return kw(g)


def deguchi(f):
    def g(d):
        q = json.load(open(d + "/deguchi.json"))
        f(q)
        json.dump(q, open(d + "/deguchi.json", "w"))
    return kw(g)


def hd(**k):
    return lambda q: q.h.update(**k)


def rec(J, k):
    return next(q["rec"] for q in J if q.get("rec", {}).get("k") == k)


kae1 = lambda x, i, v: [v if j == i else w for j, w in enumerate(x)]
V = lambda q: q.mae(M)


def K(q, n):
    """手で書いた K_n"""
    Ep, Em, L = q.tsumu()
    return (Ep[n] + Em[n] + GA * L[n] + GA * L[n + 1] + abs(q.P[n]) + q.Phi[n]) * (q.npts + 2 * q.ncur) / 2**53 + 2 * abs(q.ws[n]) + abs(q.we[n]) + abs(GA * q.mu[n] * q.dA[n])


F5, H = ("FAIL", 5, "未達"), "判定不能"
soto = lambda x, run=A: {run: ("FAIL", 5, x)}
GF, GH = (5, "未達"), lambda r: (r, H)

baai("zenbu", {})
baai("sen1", {A: oku(s=lambda q: kae1(q.s, 1, 5e-4 * V(q)), Phi=lambda q: kae1(q.Phi, 1, 0.))}, soto("1"), GF)
baai("sen1a", {A: oku(yohaku=lambda q: [0, 5e-4 * V(q), 0, 0], Phi=lambda q: kae1(q.Phi, 1, 1e-3 * V(q)))}, soto("1a"), GF)
baai("sen2", {A: oku(ws=lambda q: [-1.18e-5 * V(q)] * M, s=lambda q: [2.375e-4 * V(q)] * M)}, soto("2"), GF)
baai("sen3", {A: oku(drop=lambda q: kae1(q.drop, 2, .02 * V(q)))}, soto("3"), GF)
baai("sen4", {B: oku(s=lambda q: [-1.5e-3 * V(q), 1.5e-3 * V(q), 0., 0.])}, soto("4", B), GF)
baai("kikime_2V", {A: oku(s=lambda q: kae1(q.s, 1, 2e-3 * V(q)), yohaku=lambda q: [0, 0, -2e-3 * V(q), 0])}, soto("2 4"), GF)
baai("kikime_K2", {A: oku(s=lambda q: kae1(q.s, 1, K(q, 1) / 2))})
baai("kikime_1a", {A: oku(yohaku=lambda q: [0, q.Phi[1] / 2, 0, 0])}, soto("1a 2"), GF)
baai("sen1_uchi", {A: oku(Phi=lambda q: kae1(q.Phi, 1, 0.), s=lambda q: kae1(q.s, 1, K(q, 1) / 2))})
baai("sen1a_uchi", {A: oku(yohaku=lambda q: [0, K(q, 1) / 2, 0, 0])})
baai("sen2_uchi", {A: oku(ws=lambda q: [-1.18e-5 * V(q)] * M, s=lambda q: [2.2e-4 * V(q)] * M)})
baai("sen3_uchi", {A: oku(drop=lambda q: kae1(q.drop, 2, .0099 * V(q)))})
baai("sen4_uchi", {A: oku(s=lambda q: [-.99e-3 * q.mae(2), .99e-3 * q.mae(2), 0., 0.])})      # 線 4 は歩 k の V_k で見る
baai("sen4_Vk", {A: oku(s=lambda q: [-.99e-3 * V(q), .99e-3 * V(q), 0., 0.])}, soto("4"), GF)      # 終わりの V なら通る大きさ
# d の足し ①：記録の work だけを 0 にする・符号を逆にする（E は元の P で組んだまま）


def work_kae(c):
    return jk(lambda J: [rec(J, k).update(work=c * rec(J, k)["work"]) for k in range(1, M + 1)] and None)


baai("work_otosu", {A: work_kae(0.)}, {A: ("判定不能", 3, "1a 2 3")}, GH(3))      # 負の仕事が記録から消えるので、行 3 が線より先
baai("work_gyaku", {A: work_kae(-1.)}, soto("1 1a 2 3"), GF)
# ②：負の仕事の和が V/10 のすぐ下・すぐ上（V は正の仕事だけで決まる）
fu = lambda c: oku(P=lambda q: [.004, -c * q.mae_sei(.007), .003, 0.])
MD.mae_sei = lambda s, sei: s.E0 + GA * (s.L[0] - 2 * math.sqrt(math.pi * TS.MO["area"](s.c[0]))) + sei
baai("fu_shita", {A: fu(.099)}, {A: ("判定不能", 3, "")}, GH(3))
baai("fu_ue", {A: fu(.101)})
# ③：後の歩の大きい正の仕事は、前の歩の線 2・4 を動かさない（終わりの V で代えると通ってしまう）
def ato_no_sei(q):
    v = q.mae_sei(0.)
    q.P = [0., 0., v, -.25 * v]
    q.s = [1.5e-3 * v, -1.5e-3 * v, 0., 0.]


baai("ato_no_sei", {A: ato_no_sei}, soto("2 4"), GF)
baai("gyou3_phi", {A: oku(Phi=[1e-4] * M)}, {A: ("判定不能", 3, "")}, GH(3))
baai("gyou3_E", {A: oku(Phi=[.0058] * M, P=[.0058, -.0001, .0058, -.0001])}, {A: ("判定不能", 3, "")}, GH(3))
baai("gyou4", {A: oku(we=lambda q: [6e-5 * V(q)] * M)}, {A: ("判定不能", 4, "")}, GH(4))
baai("gyou4_uchi", {A: oku(we=lambda q: [2.4e-5 * V(q)] * M)})
baai("gyou4_to_FAIL", {A: oku(we=lambda q: [6e-5 * V(q)] * M), B: oku(s=lambda q: [-1.5e-3 * V(q), 1.5e-3 * V(q), 0., 0.])}, {A: ("判定不能", 4, ""), B: ("FAIL", 5, "4")}, GF)
baai("cells", {A: oku(cells=[[0, 0], [0, 0], [0, 0], [3, 0], [3, 0]])})
baai("area_uchi", {A: jk(lambda J: rec(J, 2).update(area=rec(J, 2)["area"] * (1 + 5e-10)))})
baai("nan_hoka", {B: jk(lambda J: rec(J, 0).update(e_L=math.nan, sat=math.inf))})

# ---- 頭の ten・hyou：INVALID が先
shinu = jk(lambda J: J[:4] + [dict(died=2, why="RuntimeError: stop line not reached")])
IV = lambda run=A: {run: ("INVALID", 1, "")}
baai("ten_64", {A: hd(ten=64)}, IV(), GH(1))
baai("shousuu_256", {A: hd(ten=256.)})
baai("ten_nai", {A: lambda q: q.h.pop("ten") and None}, IV(), GH(1))
baai("hyou_chigau", {B: hd(hyou="0" * 64)}, IV(B), GH(1))
baai("ten_died", {A: ryou(hd(ten=64), shinu)}, IV(), GH(1))
baai("hyou_died", {A: ryou(hd(hyou="0" * 64), shinu)}, IV(), GH(1))
# ---- 頭のほかの設定：並べて、組の語を付けない
SC = lambda run=A: {run: ("設定違い", None, "")}
baai("set_mu", {A: hd(muL=1e-4)}, SC())
baai("set_force", {A: hd(force=False)}, SC())
baai("set_kn", {B: hd(kn=False)}, SC(B))
baai("set_name", {A: hd(name="MD_l_24_1")}, SC())
baai("set_kotei", {A: lambda q: q.h["sha256"].update({"kotei980.json": "0" * 64})}, SC())
baai("set_M", {A: lambda q: q.h.update(M=5, tau=q.h["T"] / 5)}, SC())
baai("set_ten_ga_nai_hoka", {A: hd(muH=.001), B: kw(lambda d: os.remove(d + "/gate.jsonl"))}, {A: ("設定違い", None, ""), B: ("INVALID", 1, "")})
FD = lambda run=A: {run: ("FAIL", 2, "")}
GD = (2, "未達")
baai("set_died", {A: ryou(hd(muL=1e-4), shinu)}, FD())      # FAIL が設定違いの走りだけ：組の語なし
baai("set_sen", {A: ryou(hd(muL=1e-4), oku(s=lambda q: [-1.5e-3 * V(q), 1.5e-3 * V(q), 0., 0.]))}, SC())
baai("set_to_FAIL", {A: hd(muL=1e-4), B: oku(s=lambda q: [-1.5e-3 * V(q), 1.5e-3 * V(q), 0., 0.])}, {**SC(), B: ("FAIL", 5, "4")}, GF)
for _k, _v in (("NTH", 4096), ("Nc", 16), ("kind", "MA"), ("drop", "h"), ("pos", "2"), ("kazu", {"file": "x"}), ("center", [.5, .51]), ("U", [1., 0.]), ("load", True), ("force", 1)):
    baai("set_h_" + _k, {A: hd(**{_k: _v})}, SC())
baai("set_M_ookii", {A: hd(M=10**400)}, SC())


def otosu(k):
    return lambda q: q.h.pop(k) and None or None


for _k in ("NTH", "Nc", "kind", "drop", "pos", "kazu", "center", "U", "load", "force", "kn", "name", "sha256"):
    baai("atama_nai_" + _k, {A: otosu(_k)}, IV(), GH(1))
baai("atama_nai_died", {A: ryou(otosu("force"), shinu)}, FD(), GD)
baai("atama_nai_kire", {A: ryou(otosu("force"), jk(lambda J: J[:-1]))}, IV(), GH(1))


def kae_ran(k, f):
    return jk(lambda J: f(rec(J, k)) and None)


for _k in ("curve", "solve", "theta", "map"):
    baai("nan_stop_" + _k, {A: kae_ran(2, lambda a, _k=_k: a["stop"].update({_k: math.nan}))}, FD(), GD)
baai("stop_curve_nai", {A: kae_ran(2, lambda a: a["stop"].pop("curve"))}, IV(), GH(1))
baai("nan_area_2", {A: kae_ran(2, lambda a: a.update(area=math.nan))}, FD(), GD)
for _k in ("E", "kin_U", "umax_L"):
    baai("nan_kiroku_" + _k, {A: kae_ran(2, lambda a, _k=_k: a.update({_k: math.nan}))}, IV(), GH(1))
baai("nan_hi", {A: kae_ran(2, lambda a: a.update(e_L=math.inf, q_mid=math.nan))})
baai("nan_dsurf", {A: kae_ran(2, lambda a: a.update(dsurf=math.nan))}, FD(), GD)
baai("dsurf_nai", {A: kae_ran(2, lambda a: a.pop("dsurf"))}, IV(), GH(1))
baai("dsurf_chigau", {A: kae_ran(2, lambda a: a.update(dsurf=a["dsurf"] + 1e-9))}, IV(), GH(1))
baai("hassan_work", {A: jk(lambda J: [rec(J, k).update(work=1e308) for k in (1, 2, 3)] and None)}, FD(), GD)
baai("hassan_visc", {A: jk(lambda J: [rec(J, k)["E_step"].update(visc=1.7e308, after=1.7e308) for k in (1, 2)] and None)}, FD(), GD)
baai("ookii_n_pts", {A: kae_ran(2, lambda a: a["kn"].update(n_pts=10**400))}, FD(), GD)
baai("ookii_u_rho", {A: kae_ran(2, lambda a: a.update(u_rho=10**400))}, IV(), GH(1))
baai("rec_null", {A: jk(lambda J: J[:-1] + [dict(rec=None)] + J[-1:])}, IV(), GH(1))
# 壊れた行の中の、欄の名の読める NaN・inf
kowasu_nan = lambda s: gyou_kowasu(lambda t: t[:3] + [s + "\n"] + t[3:])
baai("kowareta_work", {A: kowasu_nan('{"rec": {"k": 2, "work": NaN, "E_st')}, FD(), GD)
baai("kowareta_stop", {A: kowasu_nan('{"rec": {"k": 2, "stop": {"curve_it": 9, "map": Infinity, "x')}, FD(), GD)
baai("kowareta_after", {A: kowasu_nan('{"rec": {"E_step": {"before": 1.0, "after": -Infinity')}, FD(), GD)
baai("kowareta_E_next", {A: gyou_kowasu(lambda t: t[:-1] + ['{"done": true, "E_next": [NaN, 0.'])}, FD(), GD)
baai("kowareta_hoka", {A: kowasu_nan('{"rec": {"kn": {"before": NaN}, "e_L": NaN')}, IV(), GH(1))
# 出口の記録・lines・余りの行・cells


baai("deguchi_log_nai", {A: deguchi(lambda q: q.pop("log_sha256"))}, IV(), GH(1))
baai("deguchi_steps", {A: deguchi(lambda q: q.update(steps=3))}, IV(), GH(1))
baai("deguchi_name", {A: deguchi(lambda q: q.update(name="MD_h_36_1"))}, IV(), GH(1))
baai("lines_nai", {A: jk(lambda J: [q for q in J if "lines" not in q])}, IV(), GH(1))
baai("paused_resumed", {A: jk(lambda J: J[:4] + [dict(paused=1, secs=1.), dict(resumed=1)] + J[4:])})
baai("amari_shiranai", {A: jk(lambda J: J[:3] + [dict(x=1)] + J[3:])}, IV(), GH(1))
baai("amari_atama", {A: jk(lambda J: J[:1] + J)}, IV(), GH(1))
baai("amari_atama_kire", {A: jk(lambda J: (J[:1] + J)[:-1])}, IV(), GH(1))
baai("amari_onaji_ho", {A: jk(lambda J: J[:-1] + J[-2:])}, IV(), GH(1))
baai("amari_ho_5", {A: jk(lambda J: J[:-1] + [dict(rec=dict(J[-2]["rec"], k=5))] + J[-1:])}, IV(), GH(1))
baai("cells_nai", {A: kae_ran(2, lambda a: a.pop("cells"))}, IV(), GH(1))
baai("ten_hassan", {A: ryou(hd(ten=64), jk(lambda J: [rec(J, k).update(work=1e308) for k in (1, 2, 3)] and None))}, IV(), GH(1))
baai("ten_koe", {A: ryou(hd(ten=64), oku(s=lambda q: [-1.5e-3 * V(q), 1.5e-3 * V(q), 0., 0.]))}, IV(), GH(1))
# ---- died と有限でない数：欠けや壊れた行が在っても FAIL
baai("died", {A: shinu}, FD(), GD)
baai("died_1", {B: jk(lambda J: J[:3] + [dict(died=1, why="LinAlgError: x")])}, FD(B), GD)


baai("died_kowareta_gyou", {A: ryou(shinu, gyou_kowasu(lambda t: t[:2] + ["{kowareta\n"] + t[2:]))}, FD(), GD)
baai("died_gyou_ga_kowareta", {A: gyou_kowasu(lambda t: t[:4] + ['{"died": 2, "why": "Runt'])}, FD(), GD)
baai("died_atama_nai", {A: ryou(shinu, gyou_kowasu(lambda t: t[1:]))}, IV(), GH(1))
baai("nan_work", {A: jk(lambda J: rec(J, 2).update(work=math.nan))}, FD(), GD)
baai("inf_kn", {B: jk(lambda J: rec(J, 4)["kn"].update(L1=math.inf))}, FD(B), GD)
baai("nan_area0", {A: jk(lambda J: rec(J, 0).update(area=math.nan))}, FD(), GD)
baai("nan_E_next", {A: jk(lambda J: J[-1].update(E_next=[math.nan, 1.]))}, FD(), GD)
baai("nan_to_kake", {A: ryou(jk(lambda J: rec(J, 2)["E_step"].update(visc=math.nan)), kw(lambda d: os.remove(d + "/s_002.npz")))}, FD(), GD)
baai("nan_to_gyou", {A: ryou(jk(lambda J: rec(J, 1)["kn"].update(work_s=math.nan)), gyou_kowasu(lambda t: t[:4] + ["{x\n"] + t[5:]))}, FD(), GD)
baai("nan_kireta", {A: jk(lambda J: (rec(J, 1)["E_step"].update(after=math.nan), J[:4])[1])}, FD(), GD)
baai("nan_dual", {A: jk(lambda J: rec(J, 1)["kn"].update(dual_s=math.nan))}, IV(), GH(1))
baai("nan_u_rho", {A: jk(lambda J: rec(J, 2).update(u_rho=math.nan))}, IV(), GH(1))
# ---- 切れ：NOT RUN
NR = lambda *r: {x: ("NOT RUN", None, "") for x in (r or (A,))}
GN = (None, H)
baai("kire", {A: jk(lambda J: J[:-1])}, NR(), GN)
baai("paused", {A: jk(lambda J: J[:5] + [dict(paused=2, secs=1.)])}, NR(), GN)
baai("kakikake", {A: gyou_kowasu(lambda t: t[:4] + [t[4][:30]])}, NR(), GN)
baai("kara", {A: gyou_kowasu(lambda t: [])}, NR(), GN)      # 空の log
baai("kire_koe", {A: ryou(oku(s=lambda q: [-1.5e-3 * V(q), 1.5e-3 * V(q), 0., 0.]), jk(lambda J: J[:-1]))}, NR(), GN)
nakusu = kw(lambda d: os.rename(d, d + ".doko"))
baai("katahou_nai", {A: nakusu}, NR(), GN)
baai("ryouhou_nai", {A: nakusu, B: nakusu}, NR(A, B))
baai("nai_to_FAIL", {A: nakusu, B: shinu}, {**NR(), B: ("FAIL", 2, "")}, GD)
# ---- done なのに欠け：INVALID（超えは並べる）
baai("ho_kake", {A: jk(lambda J: [q for q in J if q.get("rec", {}).get("k") != 2])}, IV(), GH(1))
baai("saigo_nai", {A: jk(lambda J: J[:-2] + J[-1:])}, IV(), GH(1))
baai("ran_kake", {A: jk(lambda J: rec(J, 3)["kn"].pop("dual_s") and None)}, IV(), GH(1))
baai("work_nai", {B: jk(lambda J: rec(J, 3).pop("work") and None)}, IV(B), GH(1))
baai("E_next_nai", {A: jk(lambda J: J[-1].pop("E_next") and None)}, IV(), GH(1))
baai("atama_kake", {A: lambda q: q.h.pop("muL") and None}, IV(), GH(1))
baai("s_nai", {A: kw(lambda d: os.remove(d + "/s_002.npz"))}, IV(), GH(1))
baai("st_nai", {A: kw(lambda d: os.remove(d + "/st_003.npz"))}, IV(), GH(1))
baai("gate_nai", {A: kw(lambda d: os.remove(d + "/gate.jsonl"))}, IV(), GH(1))
baai("deguchi_nai", {A: kw(lambda d: os.remove(d + "/deguchi.json"))}, IV(), GH(1))
baai("done_kowareta_gyou", {A: gyou_kowasu(lambda t: t[:2] + ["{kowareta\n"] + t[2:])}, IV(), GH(1))
baai("log_kae", {A: gyou_kowasu(lambda t: t[:-1] + [t[-1].replace('"secs": 1.0', '"secs": 2.0')])}, IV(), GH(1))
baai("area_chigau", {A: jk(lambda J: rec(J, 2).update(area=rec(J, 2)["area"] * (1 + 2e-9)))}, IV(), GH(1))
baai("kake_koe", {A: ryou(oku(s=lambda q: [-1.5e-3 * V(q), 1.5e-3 * V(q), 0., 0.]), kw(lambda d: os.remove(d + "/gate.jsonl")))}, IV(), GH(1))


baai("nan_atama_nai", {A: ryou(jk(lambda J: rec(J, 2).update(work=math.nan)), gyou_kowasu(lambda t: t[1:]))}, IV(), GH(1))
baai("died_atama_kire", {A: ryou(shinu, gyou_kowasu(lambda t: [t[0][:40] + "\n"] + t[1:]))}, IV(), GH(1))
for _n, _s in (("mae_E_step", '_step": {"before": 1.0, "after": NaN}'), ("mae_oya_nai", 'ore": 1.0, "after": -Infinity, "x'), ("mae_work", '1.0}, "work": NaN, "y'),
               ("mae_map", 'p": {"curve_it": 9, "map": Infinity'), ("why", 'ed": 2, "why": "RuntimeError: stop')):
    baai("kowareta_" + _n, {A: gyou_kowasu(lambda t, _s=_s: t[:3] + [_s + "\n"] + t[3:])}, FD(), GD)
baai("kowareta_lines", {A: gyou_kowasu(lambda t: t[:3] + ['{"lines": {"curve": NaN, "z\n'] + t[3:])}, IV(), GH(1))
# 記録だけの drop、start_sha256、門の並び、出口の gate_sha256、done の後の行
baai("nan_drop", {A: kae_ran(2, lambda a: a["kn"].update(drop=math.nan))}, IV(), GH(1))
_st = lambda **k: jk(lambda J: J[0]["head"].update(**k))
baai("atama_nai_start_sha256", {A: jk(lambda J: J[0]["head"].pop("start_sha256") and None)}, IV(), GH(1))
baai("atama_nai_start_died", {A: ryou(jk(lambda J: J[0]["head"].pop("start_sha256") and None), shinu)}, FD(), GD)
baai("start_chigau", {A: _st(start_sha256="0" * 64)}, IV(), GH(1))
baai("start_chigau_kire", {A: ryou(_st(start_sha256="0" * 64), jk(lambda J: J[:-1]))}, IV(), GH(1))


def gate(ks):
    return kw(lambda d: open(d + "/gate.jsonl", "w").writelines(json.dumps(dict(k=k)) + "\n" for k in ks) and None)


def gate_deguchi(ks):      # 門の字を替え、出口の SHA-256 も合わせる（歩の並びの照らしだけが効く）
    def g(d):
        open(d + "/gate.jsonl", "w").writelines(json.dumps(dict(k=k)) + "\n" for k in ks)
        q = json.load(open(d + "/deguchi.json"))
        q["gate_sha256"] = hashlib.sha256(open(d + "/gate.jsonl", "rb").read()).hexdigest()
        json.dump(q, open(d + "/deguchi.json", "w"))
    return kw(g)


baai("gate_ooi", {A: gate_deguchi([1, 2])}, IV(), GH(1))
baai("gate_nido", {A: gate_deguchi([1, 1])}, IV(), GH(1))
baai("gate_onaji", {A: gate_deguchi([1])})
baai("deguchi_gate_nai", {A: deguchi(lambda q: q.pop("gate_sha256"))}, IV(), GH(1))
baai("done_ato_resumed", {A: jk(lambda J: J + [dict(resumed=4), dict(paused=4, secs=1.)])})
baai("done_ato_hoka", {A: jk(lambda J: J + [dict(x=1)])}, IV(), GH(1))


# 頭の行が途中で切れても、ten・hyou が読めて表と同じなら先へ
def atama(*ato, ten=None):
    def f(t):
        h = t[0][:t[0].index('"kn"')]
        if ten is not None:
            h = h.replace('"ten": 256', '"ten": ' + ten)
        return [h + "\n"] + t[1:]
    return gyou_kowasu(f)


baai("atama_kire_ten_died", {A: ryou(shinu, atama())}, FD(), GD)
baai("atama_kire_ten_nan", {A: ryou(jk(lambda J: rec(J, 2).update(work=math.nan)), atama())}, FD(), GD)
baai("atama_kire_ten_done", {A: atama()}, IV(), GH(1))
baai("atama_kire_ten_kire", {A: ryou(jk(lambda J: J[:-1]), atama())}, NR(), GN)
baai("atama_kire_ten64_died", {A: ryou(shinu, atama(ten="64"))}, IV(), GH(1))
baai("atama_kire_ten_tochuu_died", {A: ryou(shinu, gyou_kowasu(lambda t: [t[0][:t[0].index('"ten": 256') + 9] + "\n"] + t[1:]))}, IV(), GH(1))


def tsukuru(na, kotei, saki):
    """場合 na を書く。{走り: 元の数}"""
    TS.N, TS.NC, TS.M = 36, 24, M
    kae = BAAI[na][0]
    os.makedirs(f"{saki}/{na}")
    ks, T = TS.kotei_utsushi(kotei, f"{saki}/{na}/kotei980.json", T=M * TS.TAU)
    if na == "zenbu":
        for x in ("MD_l_24_1", "MA_l_36_1", "MA_h_36_1", "MD_l_36_2"):      # 読まない走り
            os.makedirs(f"{saki}/{na}/hon/{x}")
            open(f"{saki}/{na}/hon/{x}/log", "w").write("yomenai\n")
    o = {}
    for n in NA:
        q = o[n] = MD(n, ks, T)
        if n in kae:
            kae[n](q)
        q.write(f"{saki}/{na}/hon/{n}")
    return o


if __name__ == "__main__":
    TS.moto(os.path.abspath(sys.argv[1]))
    for na in sys.argv[4:] or BAAI:
        tsukuru(na, sys.argv[2], sys.argv[3])
    print("written", len(sys.argv[4:] or BAAI))
