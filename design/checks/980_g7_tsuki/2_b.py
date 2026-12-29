"""状態を足し、b の場合（tsukuru.py）・足しの場合・無傷のでたらめの場合を書き出して、台本 b で全部を読む"""
import json, os, sys, time
from os.path import dirname, abspath; sys.path.insert(0, dirname(abspath(__file__)))
import michi as W, numpy as np
sys.path.insert(0, W.B); import yomi, dkyoku, tsukuru as TS
OUT, NZ, U = W.OUT, W.NZ, yomi.U_ABS; dk = dkyoku.Dkyoku(W.REPO); made = {}; t0 = time.process_time(); toki = lambda s: print(f"{s}：{time.process_time() - t0:.0f} s", flush=True)
class Tamaru(dict):
    def __len__(s): return 0                                                # 空間の写しを捨てさせない（答えは同じ）
dk.spaces = Tamaru()
def keisuu(z):
    from curve import evalz
    nc = len(z); col = np.zeros(nc, complex); col[0] = 1; return np.fft.ifft(np.fft.fft(z)/np.fft.fft(evalz(col, np.arange(nc, dtype=float))))
def joutai(n, ctr, a, cells, nami=0., psi=0.):
    """中心 ctr の円（＋ nami cos 2θ）。H の一様な速さ a、両相の流れの関数 psi sin sin（cells を戻した座標）"""
    key = (n, ctr, a, tuple(cells), nami, psi)
    if key not in made:
        nc = 2*n//3; t = 2*np.pi*np.arange(nc)/nc; c = keisuu(ctr + (.26 + nami*np.cos(2*t))*np.exp(1j*t)); S = dk.space(c, n); y = np.zeros(S["ndof"]); y[S["off"]["H"] + S["count"]["H"]] = a
        if psi:
            g = np.arange(n)/n; X, Y = np.meshgrid(g + cells[0]/n, g + cells[1]/n, indexing="ij")
            for p in "LH": l = S["lut"][p]; m = l >= 0; y[S["off"][p] + l[m]] = psi*(np.sin(2*np.pi*X)*np.sin(2*np.pi*Y))[m]
        os.makedirs(OUT + "/_joutai", exist_ok=True); made[key] = f = f"{OUT}/_joutai/{len(made):03d}.npz"; np.savez(f, c1=c, y1=y, cells=np.array(cells, int))
    return made[key]
def oku(d, M, naka, owari, sakai=None):
    for i in range(M + 1):
        f = f"{d}/s_{i:03d}.npz"
        if os.path.lexists(f): os.remove(f)
        os.link(owari if i > (M - 1 if sakai is None else sakai) else naka, f)
# ---- A. a の場合の状態（記録の cells は、歩 M/2 の後で替わる）
meta = json.load(open(OUT + "/a/meta.json"))
def tasu(d, name, ugoki, c):
    n = int(name.split("_")[2]); M = yomi.STEPS[n]; a = 0. if yomi.is_nashi(name) else 1e-3; c = c or [int(1.2*n), int(.6*n)]; oku(d, M, joutai(n, complex(1.7 - int(1.2*n)/n, .5), a, (0, 0)), joutai(n, complex(.5 + ugoki - c[0]/n, .5), a, c), M//2)
for name in yomi.DAN[1] + yomi.DAN[2]: tasu(f"{OUT}/a/_base/{NZ}{name}", name, 1.2, None)
for c, m in meta.items():
    for name, q in m["runs"].items(): q["npz"] and tasu(f"{OUT}/a/{c}/hon/{NZ}{name}", name, q["ugoki"], q["c"])
toki("a の場合の状態")
# ---- B. b の場合。流す版の頭に在って b の作り手に無い欄（kazu・sha256）だけを足す
class M2(TS.Maker):
    def run(s, d, name, spec):
        super().run(d, name, spec); n = int(name.split("_")[2]); M = yomi.STEPS[n]; cr = spec.get("state", {}).get("cross", TS.CROSS[n]); L = open(d + "/log").read().split("\n")
        try: h = json.loads(L[0])["head"]; h.setdefault("kazu", None); h.setdefault("sha256", {"kotei980.json": W.KOTEI}); L[0] = json.dumps(dict(head=h))
        except (ValueError, KeyError, TypeError): pass
        if "post" in spec: L = spec["post"]([x for x in L if x]) + [""]
        if "jitsu" in spec:    # 波の形と流れの関数の差。cells もずれる
            na, ps = spec["jitsu"]; oku(d, M, joutai(n, complex(.5, .5), 1e-3, (0, 0), na, ps), joutai(n, complex(.5 - 2/n, .5 - 1/n), 1e-3, (cr + 2, 1), na/2, ps*1.5)); r = json.loads(L[M + 2]); r["rec"]["cells"] = [cr + 2, 1]; L[M + 2] = json.dumps(r)
        if "dx" in spec: oku(d, M, joutai(n, complex(.5 + spec["dx"]/n, .5), 1e-3, (0, 0)), joutai(n, complex(.5 + spec["dx"]/n, .5), 1e-3, (cr, 0)))
        open(d + "/log", "w").write("\n".join(L))
        for i in spec.get("kowasu", []): os.remove(f"{d}/s_{i:03d}.npz"); open(f"{d}/s_{i:03d}.npz", "wb").write(b"PK\x03\x04kowareta")
        for i in spec.get("mijikai", []): f = f"{d}/s_{i:03d}.npz"; q = dict(np.load(f)); q["y1"] = q["y1"][:-1]; os.remove(f); np.savez(f, **q)
m = M2(OUT + "/b", NZ, dk); os.makedirs(OUT + "/b"); [m.run(f"{OUT}/b/_moto/{NZ}{name}", name, {}) for name in yomi.DAN[1] + yomi.DAN[2]]; kai = {}
for cname, dan, ch, want, g in TS.cases():
    m.case(cname, ch); kai["b/" + cname] = dict(na=cname, dan=dan, machi={n: want.get(n, TS.OK) for k in range(1, dan + 1) for n in yomi.DAN[k]}, machi_G7=g)
# ---- C. 足し
PS, PL, PE, P0, PH, P0H = "PS_l_24_1", "PL_l_24_1", "PSe_l_24_1", "P0_l_24_1", "PS_h_36_1", "P0_h_36_1"; E0, nan = TS.E0, float("nan"); KOE = (9, ["stop", "solve"], 2e-11); kiru = lambda i, x: lambda L: L[:i] + [L[i][:x]]; NAN9 = (9, ["surf_U"], nan); kowa = lambda k, x=60: lambda L: L[:2 + k] + [L[2 + k][:x]] + L[3 + k:]
C = {"nashi_joutai_nan_naka": {P0: dict(nan_state=[17])}, "nashi_joutai_nan_owari": {P0: dict(nan_state=[320])}, "nashi_joutai_kake_naka": {P0: dict(rm_state=[17])}, "nashi_joutai_kake_owari": {P0: dict(rm_state=[320])}, "nashi_work_nan": {P0: dict(set=[(5, ["kn", "work_s_U"], nan)])}, "nashi_dual_nan": {P0: dict(set=[(5, ["kn", "dual_s"], nan)])}, "nashi_dual_kake": {P0: dict(set=[(5, ["kn", "dual_s"], None)])}, "nashi_L0_kake": {P0: dict(set=[(5, ["kn", "L0"], None)])}, "nashi_dumaxL_kake": {P0: dict(set=[(5, ["dumax_L"], None)])}, "nashi_U_chigai": {P0: dict(head=dict(U=[1.2, .5]))}, "nashi_kowareta_gyou": {P0: dict(broken=[9])}, "nashi_kireta": {P0: dict(cut=40)}, "nashi_stop_koeta": {P0: dict(set=[KOE])}, "nashi_kireta_koeta": {P0: dict(cut=40, set=[KOE])}, "nashi_died_dan2": {P0H: dict(died=50)}, "nashi_ten64_died_PS": {P0: dict(head=dict(ten=64)), PS: dict(died=7)},
     "L0_nan": {PS: dict(set=[(5, ["kn", "L0"], nan)])}, "dual_e_inf": {PS: dict(set=[(5, ["kn", "dual_e"], float("inf"))])}, "kireta": {PS: dict(cut=40)}, "kireta_koeta": {PS: dict(cut=40, set=[KOE])}, "kireta_soto": {PS: dict(cut=40, set=[(9, ["bad_w"], 1e-3)])}, "kireta_koeta_dan2": {PH: dict(cut=40, set=[KOE])}, "kireta_nan": {PS: dict(cut=40, set=[NAN9])}, "kireta_sen12_soto": {PS: dict(cut=40, E={20: 1.1*E0})}, "kireta_gyou_no_tochuu": {PS: dict(post=kiru(60, 80))}, "kireta_done_no_tochuu": {PS: dict(post=kiru(323, 9))}, "kireta_M_kara_ato": {PS: dict(post=lambda L: L[:-1])}, "kireta_ten64": {PS: dict(cut=40, head=dict(ten=64))}, "kireta_atama_nai": {PS: dict(post=lambda L: L[1:40])}, "kireta_kake": {PS: dict(cut=40, set=[(9, ["kn", "mu"], None)])},
     "koeta_kake_L0": {PS: dict(set=[KOE, (20, ["kn", "L0"], None)])}, "koeta_kowareta_gyou": {PS: dict(set=[KOE], broken=[20])}, "koeta_joutai_kake": {PS: dict(set=[KOE], rm_state=[17])}, "koeta_nashi_nai": {P0: None, PS: dict(set=[KOE])}, "koeta_enext_kake": {PS: dict(set=[KOE], no_enext=True)}, "koeta_atama_U": {PS: dict(set=[KOE], head=dict(U=[1.2, .5]))}, "soto_no_ten_kake": {PS: dict(set=[(9, ["bad_w"], 1e-3), (20, ["kn", "mu"], None)])}, "sen12_soto_koeta": {PS: dict(set=[KOE], E={100: 1.1*E0})}, "sen12_soto_kowareta": {PS: dict(E={100: 1.1*E0}, broken=[20])},
     "atama_2gyou": {PS: dict(post=lambda L: L[:50] + [L[0]] + L[50:])}, "atama_nai": {PS: dict(post=lambda L: L[1:])}, "atama_kowareta": {PS: dict(post=lambda L: [L[0][:50]] + L[1:])}, "cells_ran_nai": {PS: dict(set=[(9, ["cells"], None)])}, "cells_owari_chigai": {PS: dict(set=[(320, ["cells"], [1, 1])])}, "cells_nan": {PS: dict(set=[(9, ["cells"], [nan, 0])])},
     "died_gyou_no_naka": {PS: dict(post=lambda L: L[:50] + [L[50][:70] + '{"died": 48, "why": "x"}'])}, "died_done_mo": {PS: dict(post=lambda L: L + ['{"died": 320, "why": "x"}'])}, "died_koeta": {PS: dict(died=50, set=[KOE])}, "resumed": {PS: dict(post=lambda L: L[:50] + ['{"paused": 47, "secs": 1.0, "E_next": [1.0, 2.0]}', '{"resumed": 47}'] + L[50:])},
     "joutai_kowareta": {PS: dict(kowasu=[17])}, "joutai_kowareta_owari": {PS: dict(kowasu=[320])}, "joutai_mijikai": {PS: dict(mijikai=[17])}, "joutai_nan_naka": {PS: dict(nan_state=[17])}, "joutai_nan_owari": {PS: dict(nan_state=[320])}, "joutai_nan_sen12": {PS: dict(nan_state=[17], E={100: 1.1*E0})}, "joutai_nan_died": {PS: dict(nan_state=[17], died=50)}, "joutai_nan_kireta": {PS: dict(nan_state=[17], cut=40)}, "joutai_nan_kake": {PS: dict(nan_state=[17], broken=[20])}, "joutai_nan_dan2": {PH: dict(nan_state=[500])},
     "dx_1": {PS: dict(dx=1)}, "dx_2": {PS: dict(dx=2)}, "dx_3": {PS: dict(dx=3)}, "dx_4": {PS: dict(dx=4)}, "jitsu": {PS: dict(jitsu=(1e-3, 1e-4)), PL: dict(jitsu=(1e-5, 1e-5)), PE: dict(jitsu=(5e-3, 5e-4))}, "jitsu_dan2": {PH: dict(jitsu=(1e-3, 1e-4)), "PSm_l_36_1": dict(jitsu=(3e-3, 2e-4))}, "P0m_yokogiranai": {n: dict(state=dict(cross=35)) for n in ("P0m_h_36_1", "PSm_h_36_1")},
     # (1) 壊れた行の中だけの NaN：done・切れ・died・無しの走り・記録だけの欄・歩の途中
     "nan_kowareta_done": {PS: dict(set=[NAN9], post=kowa(9))}, "nan_kowareta_kire": {PS: dict(set=[(39, ["surf_U"], nan)], post=kiru(41, 60))}, "nan_kowareta_nashi_done": {P0: dict(set=[NAN9], post=kowa(9))}, "nan_kowareta_nashi_kire": {P0: dict(set=[(39, ["surf_U"], nan)], post=kiru(41, 60))}, "nan_kowareta_died": {PS: dict(set=[NAN9], post=lambda L: kowa(9)(L)[:50] + ['{"died": 48, "why": "x"}'])}, "nan_kowareta_kiroku_dake": {PS: dict(set=[(9, ["umax_L"], nan)], post=kowa(9))}, "nan_yometa_to_kowareta": {PS: dict(set=[NAN9, (30, ["surf_U"], nan)], post=kowa(9))}}
# (3) 頭の設定の違い × 終わった・切れ・died・NaN・欠け・超え
for na, h in dict(muL=dict(muL=.02), U=dict(U=[1.2, .5]), N=dict(N=36), SGM=dict(SGM=.2), force=dict(force=True), kazu=dict(kazu=dict(file="x", sha256="0")), r=dict(r=10.), kn=dict(kn=False)).items():
    for s, q in dict(owari={}, kire=dict(cut=40), died=dict(died=50), nan=dict(set=[NAN9]), kire_nan=dict(cut=40, set=[NAN9]), kake=dict(set=[(20, ["kn", "mu"], None)]), koe=dict(set=[KOE])).items(): C[f"settei_{na}_{s}"] = {PS: dict(q, head=h)}
C["settei_nashi_kire"] = {P0: dict(head=dict(muH=.02), cut=40)}; C["settei_dan2"] = {"PSm_h_36_1": dict(head=dict(muL=.01))}; C["settei_to_ten64"] = {PS: dict(head=dict(ten=64, muL=.02))}; C["settei_to_FAIL"] = {PS: dict(head=dict(muL=.02)), PL: dict(died=9)}
# (1b) 壊れた行の中の有限でない数：欄の名が読める／決まらない／線に使わない欄 × 終わった・切れ・died・無しの走り（8171322057）
JI = dict(yomeru='{"rec": {"k": 40, "surf_U": NaN, "dum', yomeru_inf='re_U": 1.0, "after_U": -Infinity, "wo', yomeru_stop='{"rec": {"k": 40, "stop": {"curve": 1e-16, "theta": NaN', yomeru_enext='{"done": true, "E_next": [1.0, NaN', yomeru_visc='"E_step": {"before": 0.5, "visc": Infinity', kimaranai='ore_U": NaN, "after', kimaranai_atama='NaN, "after_U": 1.0}', kimaranai_inf='U": -Infinity, "k', kimaranai_tochuu='{"rec": {"k": 40, "surf_U": Na', hoka='{"rec": {"k": 40, "umax_L": NaN', hoka_kiroku='{"rec": {"k": 40, "kn": {"dual_s": NaN', hoka_enext0='{"done": true, "E_next": [NaN, 1.0', hoka_it='"stop": {"curve_it": [NaN, 3', ryouhou='ore_U": NaN, "dsurf": NaN, "x')
for na, j in JI.items():
    for s, f in dict(owari=lambda L, j=j: L + [j], kire=lambda L, j=j: L[:42] + [j], died=lambda L, j=j: L[:42] + [j, '{"died": 40, "why": "x"}']).items(): C[f"ji_{na}_{s}"] = {PS: dict(post=f)}
    C[f"ji_{na}_nashi"] = {P0: dict(post=lambda L, j=j: L + [j])}; C[f"ji_{na}_nashi_kire"] = {P0: dict(post=lambda L, j=j: L[:42] + [j])}
# (2b) K_n が欠けた後の線 12：右辺を下に見積もる事が、札・語に効かないか
for s, q in dict(owari={}, kire=dict(cut=200), died=dict(died=200)).items():
    for na, x in dict(soto=1.002, sakai=1.00102, uchi=1.0009).items(): C[f"K_kake_{na}_{s}"] = {PS: dict(q, sumK=.9, set=[(11, ["kn", "n_pts"], None)], E={100: x*E0})}
# (3b) 表に数の無い方式の設定と、WL
for na, h in dict(theta=dict(theta=.05), theta_nai=dict(theta=None), WT=dict(WT="half"), CQ=dict(CQ=.001), DEEP=dict(DEEP=1), WL=dict(WL=.5)).items():
    for s, q in dict(owari={}, kire=dict(cut=40), died=dict(died=50), koe=dict(set=[KOE])).items(): C[f"houshiki_{na}_{s}"] = {PS: dict(q, head=h)}
C["ten64_NTH64"] = {PS: dict(head=dict(ten=64, NTH=1024))}; C["ten64_NTH64_nashi"] = {P0: dict(head=dict(ten=64, NTH=1024))}; C["mae_no_hyou"] = {PS: dict(head=dict(ten=64, NTH=1024, hyou="0"*64))}
# (4) 無しの走りの、K_n だけが使う欄の有限でない数：終わった・切れ・died・壊れた行の中（比べる 3 本の読みも見る）
for w in ("after_U", "work_s_U", "work_e_U", "n_pts", "n_curve", "sg", "mu", "dA", "dsurf", "visc"):
    p = ["dsurf"] if w == "dsurf" else ["E_step", "visc"] if w == "visc" else ["kn", w]; q = dict(set=[(5, p, nan)])
    C[f"nashi_K_{w}_owari"] = {P0: q}; C[f"nashi_K_{w}_kire"] = {P0: dict(q, cut=40)}; C[f"nashi_K_{w}_died"] = {P0: dict(q, died=50)}; C[f"nashi_K_{w}_kowa"] = {P0: dict(post=lambda L, w=w: L + [f'{{"rec": {{"k": 40, "{w}": NaN, "x'])}; C[f"midare_K_{w}"] = {PS: q}
C["nashi_K_dan2"] = {P0H: dict(set=[(5, ["kn", "work_s_U"], nan)])}; C["nashi_K_to_surf_U"] = {P0: dict(set=[(5, ["kn", "work_s_U"], nan), NAN9])}; C["nashi_before_U_nan"] = {P0: dict(set=[(5, ["kn", "before_U"], nan)])}; C["nashi_surf_U_nan"] = {P0: dict(set=[NAN9])}
# 無傷のでたらめ：線・行の境のまわりで、全部の欄を振る
def detarame(seed, names):
    g = np.random.default_rng(seed); ch = {}; koete = g.random()
    for name in names:
        n = int(name.split("_")[2]); M = yomi.STEPS[n]; nashi = yomi.is_nashi(name); t = np.arange(M + 1)/M; s = {}
        if nashi: e = 1e-13*np.cumsum(g.standard_normal(M + 1)); e[int(g.integers(M + 1))] = E0/1000*g.choice([-1, 1])*g.choice([.3, .9, .99, 1.01]) if g.random() < .5 else 0.
        else:
            e = E0*np.exp(-g.choice([.1, 2., 30., -4e-4])*t)*(1 + g.choice([0, 1e-7, 3e-4])*g.standard_normal(M + 1)); e[0] = E0
            if g.random() < .3: e[int(g.integers(1, M + 1))] = E0*g.choice([1.0005, 1.0009, 1.0012, 1.01])
            s["sumK"] = float(g.choice([.01, .5, .98, 1.02])); s["state"] = dict(k=int(g.choice([0, 2])))
        s["E"] = {k: float(v) for k, v in enumerate(e)}; du = 1e-9*U*g.choice([.5, .99, 1.01], p=[.6, .3, .1]) if nashi else 2e-3; q = []
        if g.random() < .12: q.append((int(g.integers(1, M + 1)), ["stop", str(g.choice(["curve", "solve", "theta", "map"]))], float(g.choice([1e-15, 1e-9]))))
        if g.random() < .05: q.append((int(g.integers(1, M + 1)), ["bad_w"], 1e-12))
        s["set"] = q; r = np.random.default_rng([seed, len(ch)]); f = lambda x: float(x*r.standard_normal())
        def post(L, r=r, f=f, du=du, nashi=nashi, M=M):
            o = L[:2]; R = [json.loads(l) for l in L[2:]]; su = [f(1e-16 if nashi else 1e-11) for _ in range(M + 1)]
            for k in range(M + 1):
                a = R[k]["rec"]; a["surf_U"] = su[k]; a["dumax_L"], a["dumax_H"] = float(du*r.random()), float(du*r.random())
                if k: a["dsurf"] = f(1e-10); a["E_step"]["visc"] = abs(f(1e-10)); b = a["kn"]; b.update(before_U=b["before_U"] - su[k - 1], after_U=b["after_U"] - su[k - 1] + f(1e-13), work_s_U=f(1e-20), dA=f(1e-20), L0=1.7 + f(1e-9), L1=1.7 + f(1e-9), n_pts=79000 + k, dual_s=abs(f(1e-14)))
            R[M + 1]["E_next"][1] -= su[M]; return o + [json.dumps(q) for q in R]
        if g.random() < .8: s["post"] = post
        if not nashi and koete > .7: s["state"]["cross"] = 23 if n == 24 else 35
        if nashi and koete > .7: s["state"] = dict(cross=23 if n == 24 else 35)
        x = g.random()
        if x < .06: s = {**s, "died": int(g.integers(1, M))}; s.pop("post", None)
        elif x < .10: s = {**s, "cut": int(g.integers(3, M))}; s.pop("post", None)
        ch[name] = None if .10 < x < .12 else s
    return ch
for i in range(60): C[f"deta1_{i:02d}"] = detarame(i, yomi.DAN[1])
for i in range(15): C[f"deta2_{i:02d}"] = detarame(1000 + i, yomi.DAN[1] + yomi.DAN[2])
for cname, ch in C.items(): m.case("x_" + cname, ch); kai["b/x_" + cname] = dict(na=cname, dan=2 if cname.startswith("deta2") or any("_36_" in n for n in ch) else 1)
toki(f"b の {len(TS.cases())} と足しの {len(C)} の作り")
for c, q in meta.items():
    if not q["D_nise"]: kai["a/" + c] = dict(na=q["na"], dan=q["dan"])
# 形の判じ（どちらの台本も使わない）
for c, q in kai.items(): q["katachi"] = {n: W.katachi(f"{OUT}/{c}/hon/{NZ}{n}", n) for k in range(1, q["dan"] + 1) for n in yomi.DAN[k]}
toki("形の判じ"); json.dump(kai, open(OUT + "/kai.json", "w"), ensure_ascii=False, indent=1); MON = []; R = {}
for c, q in kai.items():
    try: R[c] = yomi.clean(yomi.yomu(f"{OUT}/{c}", q["dan"], lambda v, k: MON.append(k) or "nise", NZ, dk))
    except Exception as e: R[c] = dict(ochita=type(e).__name__ + ": " + str(e)[:300])
json.dump(R, open(OUT + "/yomi_b.json", "w"), ensure_ascii=False); toki(f"b の読み {len(R)} 場合、偽の門 {len(MON)} 回"); print("落ちた：", [c for c in R if "ochita" in R[c]]); H = f"{OUT}/b/x_jitsu/hon/{NZ}"
dk.spaces.clear(); dk.cache.clear(); t = time.process_time(); D = dk.one(H + "P0_l_24_1/s_320.npz", H + "PS_l_24_1/s_320.npz", 24, "l")["D"]; print(f"b の D(t) の 1 歩（格子 24、空間 2 つ）{time.process_time() - t:.2f} s", repr(D)); H = f"{OUT}/b/x_jitsu_dan2/hon/{NZ}"; dk.spaces.clear(); dk.cache.clear(); t = time.process_time(); D = dk.one(H + "P0_h_36_1/s_720.npz", H + "PS_h_36_1/s_720.npz", 36, "h")["D"]; print(f"同（格子 36）{time.process_time() - t:.2f} s", repr(D))
