"""b の作り手で状態を足し、b の場合と足しの場合を書き出して、台本 b で全部を読む"""
import os, sys, json, math, time, copy
W = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, W + "/tree_b/design/checks/980_g7_yomi_b")
import numpy as np
import yomi, dkyoku, tsukuru as TS
OUT = W + "/out"; NZ = "nise_"; KOTEI = "75b50249b7e13a89f4f613fb66127b79b756295645f6b77525c81019739d2007"
dk = dkyoku.Dkyoku("<b の作業の木>")          # git archive で crest/step の木を読むだけ
class Tamaru(dict):
    def __len__(s): return 0                                            # 空間の写しを捨てさせない（費用だけ。答えは同じ）
dk.spaces = Tamaru()
MU = {("l", ""): (.01, .01), ("l", "m"): (1e-4, .01), ("h", ""): (.01, .01), ("h", "m"): (1., .01)}
def keisuu(z):
    from curve import evalz
    nc = len(z); col = np.zeros(nc, complex); col[0] = 1; col = evalz(col, np.arange(nc, dtype=float)); return np.fft.ifft(np.fft.fft(z) / np.fft.fft(col))
made = {}
def joutai(n, ctr, a, cells, nami=0., psi=0.):
    """中心 ctr の円（＋ nami cos 2θ）。H の一様な速さ a、両相の流れの関数 psi sin sin。中心と psi は cells を戻した座標"""
    key = (n, ctr, a, tuple(cells), nami, psi)
    if key not in made:
        nc = 2 * n // 3; t = 2 * np.pi * np.arange(nc) / nc; c = keisuu(ctr + (.26 + nami * np.cos(2 * t)) * np.exp(1j * t)); S = dk.space(c, n); y = np.zeros(S["ndof"]); y[S["off"]["H"] + S["count"]["H"]] = a
        if psi:
            g = np.arange(n) / n; X, Y = np.meshgrid(g + cells[0] / n, g + cells[1] / n, indexing="ij")
            for p in "LH": l = S["lut"][p]; m = l >= 0; y[S["off"][p] + l[m]] = psi * (np.sin(2 * np.pi * X) * np.sin(2 * np.pi * Y))[m]
        f = f"{OUT}/_joutai/{len(made):03d}.npz"; os.makedirs(OUT + "/_joutai", exist_ok=True); np.savez(f, c1=c, y1=y, cells=np.array(cells, int)); made[key] = f
    return made[key]
def oku(d, M, naka, owari):
    for i in range(M + 1):
        f = f"{d}/s_{i:03d}.npz"
        if os.path.lexists(f): os.remove(f)
        os.link(owari if i == M else naka, f)
t0 = time.process_time(); toki = lambda s: print(f"{s}：{time.process_time() - t0:.0f} s", flush=True)
# ---- A. a の場合に状態を足す
meta = json.load(open(OUT + "/a/meta.json"))
def tasu(d, name, ugoki, c):
    n = int(name.split("_")[2]); M = yomi.STEPS[n]; a = 0. if yomi.is_nashi(name) else 1e-3; c = c or [int(1.2 * n), int(.6 * n)]
    oku(d, M, joutai(n, complex(1.7 - int(1.2 * n) / n, .5), a, (0, 0)), joutai(n, complex(.5 + ugoki - c[0] / n, .5), a, c))
for name in yomi.DAN[1] + yomi.DAN[2]: tasu(f"{OUT}/a/_base/{NZ}{name}", name, 1.2, None)
for c, m in meta.items():
    for name, q in m["runs"].items():
        if q["npz"]: tasu(f"{OUT}/a/{c}/hon/{NZ}{name}", name, q["ugoki"], q["c"])
toki("A の状態")
# ---- B. b の場合。頭の欄を run980 の形（a が見る欄）まで足し、rec の cells を状態にそろえる
class M2(TS.Maker):
    def run(s, d, name, spec):
        super().run(d, name, spec); kind, drop, n, _ = name.split("_"); n = int(n); M = yomi.STEPS[n]; st = spec.get("state", {}); k = st.get("k", 0); cr = st.get("cross", TS.CROSS[n]); mi, mo = MU[drop, "m" if kind.endswith("m") else ""]
        L = open(d + "/log").read().split("\n"); h = json.loads(L[0])["head"]
        for p, v in dict(kind=kind, drop=drop, pos="1", kazu=None, Nc=2 * n // 3, NTH=256 * (2 * n // 3), SGM=.1, R=.26, center=[.5, .5], T=1., force=False, load=False, theta=.08, sha256={"kotei980.json": KOTEI}).items(): h.setdefault(p, v)
        if "muL" not in spec.get("head", {}): h["muL"], h["muH"] = mi, mo
        L[0] = json.dumps(dict(head=h))
        for i in range(2, len(L)):
            try: q = json.loads(L[i])
            except Exception: continue
            if "rec" in q and not spec.get("nama_cells"): q["rec"]["cells"] = [cr + k, 0] if q["rec"]["k"] == M else [k, 0]; L[i] = json.dumps(q)
        if "post" in spec: L = [x for x in L if x]; L = spec["post"](L); L = L + [""]
        open(d + "/log", "w").write("\n".join(L))
        if "dx" in spec:       # 乱れつきの曲線だけを dx（セル）ずらす
            oku(d, M, joutai(n, complex(.5 + spec["dx"] / n, .5), 1e-3, (0, 0)), joutai(n, complex(.5 + spec["dx"] / n, .5), 1e-3, (cr, 0)))
        if "jitsu" in spec:    # 波の形と流れの関数の差。cells もずれる
            na, ps = spec["jitsu"]; oku(d, M, joutai(n, complex(.5, .5), 1e-3, (0, 0), na, ps), joutai(n, complex(.5 - 2 / n, .5 - 1 / n), 1e-3, (cr + 2, 1), na / 2, ps * 1.5))
            r = json.loads(L[M + 2]); r["rec"]["cells"] = [cr + 2, 1]; L[M + 2] = json.dumps(r); open(d + "/log", "w").write("\n".join(L))
        for i in spec.get("kowasu", []): os.remove(f"{d}/s_{i:03d}.npz"); open(f"{d}/s_{i:03d}.npz", "wb").write(b"PK\x03\x04kowareta")
        for i in spec.get("mijikai", []):
            f = f"{d}/s_{i:03d}.npz"; q = dict(np.load(f)); q["y1"] = q["y1"][:-1]; os.remove(f); np.savez(f, **q)
m = M2(OUT + "/b", NZ, dk); os.makedirs(OUT + "/b")
for name in yomi.DAN[1] + yomi.DAN[2]: m.run(f"{OUT}/b/_moto/{NZ}{name}", name, {})
kai = {}
for cname, dan, ch, want, g in TS.cases():
    m.case(cname, ch); names = [n for k in ([1] if dan == 1 else [1, 2]) for n in yomi.DAN[k]]; kai["b/" + cname] = dict(na=cname, dan=dan, machi={n: want.get(n, TS.OK) for n in names}, machi_G7=g)
# ---- C. 足し
PS, PL, PE, P0, PH, P0H = "PS_l_24_1", "PL_l_24_1", "PSe_l_24_1", "P0_l_24_1", "PS_h_36_1", "P0_h_36_1"; E0, nan = TS.E0, float("nan"); KOE = (9, ["stop", "solve"], 2e-11)
kiru = lambda i, x: lambda L: L[:i] + [L[i][:x]]
tasu_c = {
 "nashi_joutai_nan_naka": (1, {P0: dict(nan_state=[17])}), "nashi_joutai_nan_owari": (1, {P0: dict(nan_state=[320])}), "nashi_joutai_kake_naka": (1, {P0: dict(rm_state=[17])}), "nashi_joutai_kake_owari": (1, {P0: dict(rm_state=[320])}),
 "nashi_work_nan": (1, {P0: dict(set=[(5, ["kn", "work_s_U"], nan)])}), "nashi_dual_nan": (1, {P0: dict(set=[(5, ["kn", "dual_s"], nan)])}), "nashi_dual_kake": (1, {P0: dict(set=[(5, ["kn", "dual_s"], None)])}), "nashi_L0_kake": (1, {P0: dict(set=[(5, ["kn", "L0"], None)])}), "nashi_dumaxL_kake": (1, {P0: dict(set=[(5, ["dumax_L"], None)])}),
 "nashi_U_chigai": (1, {P0: dict(head=dict(U=[1.2, .5]))}), "nashi_kowareta_gyou": (1, {P0: dict(broken=[9])}), "nashi_kireta": (1, {P0: dict(cut=40)}), "nashi_stop_koeta": (1, {P0: dict(set=[KOE])}), "nashi_kireta_koeta": (1, {P0: dict(cut=40, set=[KOE])}), "nashi_died_dan2": (2, {P0H: dict(died=50)}), "nashi_ten64_died_PS": (1, {P0: dict(head=dict(ten=64)), PS: dict(died=7)}),
 "L0_nan": (1, {PS: dict(set=[(5, ["kn", "L0"], nan)])}), "dual_e_inf": (1, {PS: dict(set=[(5, ["kn", "dual_e"], float("inf"))])}), "cells_nan": (1, {PS: dict(set=[], post=lambda L: L[:50] + [L[50].replace('"cells": [0, 0]', '"cells": [NaN, 0]')] + L[51:])}),
 "kireta_koeta": (1, {PS: dict(cut=40, set=[KOE])}), "kireta_soto_no_ten": (1, {PS: dict(cut=40, set=[(9, ["bad_w"], 1e-3)])}), "kireta_koeta_dan2": (2, {PH: dict(cut=40, set=[KOE])}), "kireta_nan": (1, {PS: dict(cut=40, set=[(9, ["surf_U"], nan)])}), "kireta_sen12_soto": (1, {PS: dict(cut=40, E={20: 1.1 * E0})}), "kireta_gyou_no_tochuu": (1, {PS: dict(post=kiru(60, 80))}), "kireta_done_no_tochuu": (1, {PS: dict(post=kiru(323, 9))}), "kireta_M_kara_ato": (1, {PS: dict(post=lambda L: L[:-1])}), "kireta_ten64": (1, {PS: dict(cut=40, head=dict(ten=64))}), "kireta_atama_nai": (1, {PS: dict(post=lambda L: L[1:40])}), "kireta_kake": (1, {PS: dict(cut=40, set=[(9, ["kn", "mu"], None)])}),
 "koeta_kake_L0": (1, {PS: dict(set=[KOE, (20, ["kn", "L0"], None)])}), "koeta_kake_mu": (1, {PS: dict(set=[KOE, (20, ["kn", "mu"], None)])}), "koeta_kowareta_gyou": (1, {PS: dict(set=[KOE], broken=[20])}), "koeta_joutai_kake": (1, {PS: dict(set=[KOE], rm_state=[17])}), "koeta_nashi_nai": (1, {P0: None, PS: dict(set=[KOE])}), "koeta_enext_kake": (1, {PS: dict(set=[KOE], no_enext=True)}), "koeta_atama_U": (1, {PS: dict(set=[KOE], head=dict(U=[1.2, .5]))}), "soto_no_ten_kake": (1, {PS: dict(set=[(9, ["bad_w"], 1e-3), (20, ["kn", "mu"], None)])}),
 "atama_2gyou": (1, {PS: dict(post=lambda L: L[:50] + [L[0]] + L[50:])}), "atama_nai": (1, {PS: dict(post=lambda L: L[1:])}), "atama_muL": (1, {PS: dict(head=dict(muL=.02))}), "atama_NTH": (1, {PS: dict(head=dict(NTH=1024))}), "cells_ran_nai": (1, {PS: dict(set=[], post=lambda L: L[:50] + [L[50].replace('"cells"', '"cellz"')] + L[51:])}), "cells_kuichigai": (1, {PS: dict(state=dict(k=3), nama_cells=True)}),
 "died_gyou_no_naka": (1, {PS: dict(post=lambda L: L[:50] + [L[50][:70] + '{"died": 48, "why": "x"}'])}), "died_done_mo": (1, {PS: dict(post=lambda L: L + ['{"died": 320, "why": "x"}'])}), "enext_0_nan_kowareta": (1, {PS: dict(post=lambda L: L[:-1] + ['{"done": true, "E_next": [NaN, 1.0e'])}), "enext_0_nan": (1, {PS: dict(post=lambda L: L[:-1] + [L[-1].replace("[0.0,", "[NaN,")])}),
 "joutai_kowareta": (1, {PS: dict(kowasu=[17])}), "joutai_kowareta_owari": (1, {PS: dict(kowasu=[320])}), "joutai_mijikai": (1, {PS: dict(mijikai=[17])}), "joutai_nan_owari": (1, {PS: dict(nan_state=[320])}), "joutai_nan_sen12": (1, {PS: dict(nan_state=[17], E={100: 1.1 * E0})}),
 "dx_1": (1, {PS: dict(dx=1)}), "dx_2": (1, {PS: dict(dx=2)}), "dx_3": (1, {PS: dict(dx=3)}), "dx_4": (1, {PS: dict(dx=4)}), "dx_4_sen12_soto": (1, {PS: dict(dx=4, E={100: 1.1 * E0})}), "jitsu": (1, {PS: dict(jitsu=(1e-3, 1e-4)), PL: dict(jitsu=(1e-5, 1e-5)), PE: dict(jitsu=(5e-3, 5e-4))}),
 "yokogiranai_nashi_dake_kioku": (2, {n: dict(state=dict(cross=35)) for n in ("P0m_h_36_1", "PSm_h_36_1")}), "sen12_soto_P0mo13": (1, {PS: dict(E={100: 1.1 * E0}), P0: dict(set=[(7, ["dumax_H"], 1e-6)])})}
for cname, (dan, ch) in tasu_c.items(): m.case("x_" + cname, ch); kai["b/x_" + cname] = dict(na=cname, dan=dan)
toki("B・C の作り")
for c, q in meta.items(): kai["a/" + c] = dict(na=q["na"], dan=q["dan"], D_nise=q["D_nise"])
json.dump(kai, open(OUT + "/kai.json", "w"), ensure_ascii=False, indent=1); MON = []; R = {}
for c, q in kai.items():
    try: r = yomi.yomu(f"{OUT}/{c}", q["dan"], lambda v, k: MON.append(k) or "nise", NZ, dk); R[c] = yomi.clean(r)
    except Exception as e: R[c] = dict(ochita=type(e).__name__ + ": " + str(e)[:300])
json.dump(R, open(OUT + "/yomi_b.json", "w"), ensure_ascii=False); toki(f"b の読み {len(R)} 場合、門 {len(MON)} 回"); print([c for c in R if "ochita" in R[c]])
