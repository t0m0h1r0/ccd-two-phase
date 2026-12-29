"""作った入力（G7 の走りの記録と状態の形）を書き出す。本物の走りは読まない。
  python tsukuru.py OUT [--prefix nise_]
OUT/<場合>/hon/<prefix><走り>/{log, s_000.npz …} と OUT/expected.json（場合ごとの段・走りの札・G7 の語）。
替わらない走りは OUT/_moto への symlink、状態は同じ中身への hard link。突き合わせで別の台本に使う時は --prefix '' も選べる（置き場は実の走りの外にする）。"""
import argparse, json, math, os, sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import yomi, dkyoku

E0 = 3e-7
NPTS, NCUR = 79000, 500
CROSS = {24: 29, 36: 43}


def circle(n, r=0.26, center=0.5 + 0.5j):
    """spline の係数：節点 sigma = k で円の上を通る"""
    from curve import evalz
    nc = 2 * n // 3
    col = np.zeros(nc, complex)
    col[0] = 1
    col = evalz(col, np.arange(nc, dtype=float))
    z = center + r * np.exp(2j * math.pi * np.arange(nc) / nc)
    return np.fft.ifft(np.fft.fft(z) / np.fft.fft(col))


class Maker:
    def __init__(self, out, prefix, dk):
        self.out, self.prefix, self.dk = out, prefix, dk
        self.made = {}
        self.han = yomi.han_sha256(yomi.REPO)

    def state(self, n, r=0.26, a=0.0, k=0, cells=(0, 0)):
        """半径 r の円。H の一様な速さ a（x 向き）。k セルだけ左へずらして番号を付け替える（run980.shift と同じ）。保存の cells = cells + (k, 0)"""
        key = (n, r, a, k, cells)
        if key not in self.made:
            c = circle(n, r)
            S = self.dk.space(c, n)
            y = np.zeros(S["ndof"])
            y[S["off"]["H"] + S["count"]["H"]] = a
            if k:
                c2 = c - k / n
                T = self.dk.space(c2, n)
                x = np.zeros(T["ndof"])
                for p in "LH":
                    old, new = np.roll(S["lut"][p], -k, 0), T["lut"][p]
                    assert ((old >= 0) == (new >= 0)).all()
                    x[T["off"][p] + new[new >= 0]] = y[S["off"][p] + old[new >= 0]]
                x[-2:] = y[-2:]
                c, y = c2, x
            os.makedirs(self.out + "/_states", exist_ok=True)
            f = f"{self.out}/_states/{len(self.made):03d}.npz"
            np.savez(f, c1=c, y1=y, cells=np.array([cells[0] + k, cells[1]]))
            self.made[key] = f
        return self.made[key]

    def states(self, d, M, n, nashi, a=1e-3, r=0.26, k=0, cross=None, last=None):
        cross = CROSS[n] if cross is None else cross
        a = 0.0 if nashi else a
        mid = self.state(n, r=r, a=a, k=k)
        end = self.state(n, r=r, a=a, k=k, cells=(cross, 0))
        for i in range(M + 1):
            f = f"{d}/s_{i:03d}.npz"
            if os.path.lexists(f):
                os.remove(f)
            os.link(end if i == M else mid, f)

    def run(self, d, name, spec):
        kind, drop, n, _ = name.split("_")
        n = int(n)
        M = yomi.STEPS[n]
        nashi = yomi.is_nashi(name)
        os.makedirs(d, exist_ok=True)
        e = [1e-20] * (M + 1) if nashi else [E0 * (1 - 0.5 * k / M) for k in range(M + 1)]
        for k, v in spec.get("E", {}).items():
            e[k] = v
        du = 1e-12 if nashi else 1e-3
        st = spec.get("state", {})
        cross, shift = st.get("cross", CROSS[n]), st.get("k", 0)
        head = dict(yomi.head_table(name, self.prefix, M), ten=256, hyou=yomi.HYOU_SHA, kazu=None, sha256=dict(self.han))
        head.update(spec.get("sha") and dict(sha256=spec["sha"](dict(self.han))) or {})
        head.update(spec.get("head", {}))
        for k in spec.get("head_nashi", []):
            del head[k]
        lim = dict(curve=2.6e-14, solve=1e-11, theta=3e-11, map=8.9e-16)
        recs = []
        for k in range(M + 1):
            a = dict(k=k, surf_U=0.0, umax_L=1.0, dumax_L=du, dumax_H=du)          # 本物の rec[0] には cells が無い
            if k:
                a["cells"] = [(cross if k == M else 0) + shift, 0]
                bu, au = e[k - 1], e[k]
                a.update(dsurf=0.0, bad_w=0.0, E_step=dict(before=0.5, after=0.5, visc=0.0),
                         stop=dict(curve=1e-16, solve=1e-15, theta=1e-12, map=2e-16, curve_it=[3]),
                         kn=dict(before_U=bu, after_U=au, work_s_U=0.0, work_e_U=0.0, n_pts=NPTS, n_curve=NCUR, sg=0.1, mu=2.0, dA=0.0, L0=1.7, L1=1.7, dual_s=1e-15, dual_e=1e-16))
            recs.append(a)
        if "sumK" in spec and not nashi:      # ΣK_n = spec["sumK"] × E'(0)/10000 に、work_e_U で合わせる
            target = spec["sumK"] * e[0] / 10000 / M
            for k in range(1, M + 1):
                q = recs[k]["kn"]
                q["work_e_U"] = target - (q["before_U"] + q["after_U"]) * (NPTS + 2 * NCUR) * 2.0 ** -53
        for k, path, v in spec.get("set", []):
            o = recs[k]
            for p in path[:-1]:
                o = o[p]
            if v is None:
                del o[path[-1]]
            else:
                o[path[-1]] = v
        done = dict(done=True, E_next=[spec.get("enext0", 0.0), spec.get("enext1", e[M])])
        if spec.get("no_enext"):
            del done["E_next"]
        L = [json.dumps(dict(head=head)), json.dumps(dict(lines=lim, CQ=0.01))] + [json.dumps(dict(rec=a)) for a in recs]
        if "died" in spec:
            L = L[: 2 + spec["died"]] + [json.dumps(dict(died=spec["died"], why="nise"))]
        elif "cut" in spec:
            L = L[: 2 + spec["cut"]]
        else:
            L.append(json.dumps(done))
        if spec.get("no_lines"):
            del L[1]
        for k in spec.get("broken", []):
            L[2 + k] = L[2 + k][:-7]
        if spec.get("broken_done"):
            L[-1] = L[-1][:-1]
        L += spec.get("raw", [])
        if spec.get("atama_kowareta"):
            L[0] = L[0][:-7]
        if "atama2" in spec:      # もう 1 組の（頭, lines）。h・l で中身を替える。ato なら歩 0 の記録の後に置く
            q = spec["atama2"]
            pair = [json.dumps(dict(head=q.get("h", dict)(head))), json.dumps(dict(lines=q.get("l", dict)(lim), CQ=0.01))]
            if q.get("atama_dake"):
                pair = pair[:1]
            i = 3 if q.get("ato") else 0
            L[i:i] = pair
        if spec.get("empty"):
            L = []
        for f in ("log",):
            if os.path.lexists(f"{d}/{f}"):
                os.remove(f"{d}/{f}")
        open(d + "/log", "w").write("\n".join(L) + "\n")
        self.states(d, M, n, nashi, **spec.get("state", {}))
        for k in spec.get("rm_state", []):
            os.remove(f"{d}/s_{k:03d}.npz")
        for k in spec.get("nan_state", []):
            f = f"{d}/s_{k:03d}.npz"
            q = dict(np.load(f))
            q["y1"] = q["y1"].copy()
            q["y1"][0] = np.nan
            os.remove(f)
            np.savez(f, **q)

    def case(self, cname, changes):
        hon = f"{self.out}/{cname}/hon"
        os.makedirs(hon)
        for name in yomi.DAN[1] + yomi.DAN[2]:
            d = f"{hon}/{self.prefix}{name}"
            if name not in changes:
                os.symlink(os.path.relpath(f"{self.out}/_moto/{self.prefix}{name}", hon), d)
            elif changes[name] is not None:
                self.run(d, name, changes[name])


OK, FAIL, INV, NT, YOMENU, NR, JOUKEN = "達成済み", "FAIL", "INVALID", "試しにならない", "読めない", "NOT RUN", "条件付き"
L24 = ["PS_l_24_1", "PL_l_24_1", "PSe_l_24_1"]


def cases():
    """(名, 段, 走りの替え, 札の外れ（ほかは達成済み）, G7 の語)"""
    ps, ph, p0 = "PS_l_24_1", "PS_h_36_1", "P0_l_24_1"
    no, fu, tk = "判定不能", "未達", "付けない（P 統括の 1 行まで）"
    nan, inf = float("nan"), float("inf")
    c = []
    add = lambda n, dan, ch, want, g: c.append((n, dan, ch, want, g))
    add("yoi_dan1", 1, {}, {}, no)
    add("yoi_dan2", 2, {}, {}, no)
    add("sen12_soto", 1, {ps: dict(E={100: 1.002 * E0})}, {ps: FAIL}, fu)
    add("sen12_uchi", 1, {ps: dict(E={100: 1.0005 * E0})}, {}, no)
    add("sen12_saigo_soto", 2, {ph: dict(E={720: 1.002 * E0})}, {ph: FAIL}, fu)
    add("sen12_saigo_uchi", 2, {ph: dict(E={720: 1.0005 * E0})}, {}, no)
    add("sumk_soto", 1, {"PL_l_24_1": dict(sumK=1.01)}, {"PL_l_24_1": YOMENU}, no)
    add("sumk_uchi", 1, {"PL_l_24_1": dict(sumK=0.99)}, {}, no)
    add("sen13_soto", 1, {p0: dict(set=[(7, ["dumax_H"], 1.01e-9 * yomi.U_ABS)])}, {p0: FAIL}, fu)
    add("sen13_uchi", 1, {p0: dict(set=[(7, ["dumax_H"], 0.99e-9 * yomi.U_ABS)])}, {}, no)
    add("nashi_fu_ookii", 1, {p0: dict(E={50: -4e-10})}, {n: NT for n in L24}, no)
    add("nashi_fu_chiisai", 1, {p0: dict(E={50: -2e-10})}, {}, no)
    back = {k: E0 * 1e-6 for k in range(100, 600)}
    back.update({k: E0 * 1e-4 for k in range(600, 721)})
    add("modori_100bai", 2, {ph: dict(E=back)}, {}, no)
    up = {k: E0 * (1 + 0.0005 * (k - 539) / 182) for k in range(540, 721)}
    add("gyou6_fueru", 2, {ph: dict(E=up)}, {ph: JOUKEN}, no)
    flat = dict(up)
    flat[600] = flat[599]
    add("gyou6_taira_1", 2, {ph: dict(E=flat)}, {}, no)
    add("cells_zurashi", 1, {ps: dict(state=dict(k=3))}, {}, no)
    four = [p0] + L24
    add("yokogiranai", 1, {n: dict(state=dict(cross=23)) for n in four}, {n: NT for n in four}, no)
    add("yokogiru_25", 1, {n: dict(state=dict(cross=25)) for n in four}, {}, no)
    add("eta_tooi", 1, {ps: dict(state=dict(cross=23))}, {ps: INV}, no)      # 乱れつきだけ 6/24 ずれる：D が出ない
    add("died", 1, {ps: dict(died=50)}, {ps: FAIL}, fu)
    add("died_kowareta", 1, {ps: dict(died=50, broken=[9], set=[(11, ["kn"], None)])}, {ps: FAIL}, fu)
    add("died_ten64", 1, {ps: dict(died=50, head=dict(ten=64))}, {ps: INV}, no)
    add("died_nashi", 1, {p0: dict(died=50)}, {p0: FAIL, **{n: INV for n in L24}}, fu)
    add("ten_nai", 1, {ps: dict(head=dict(ten=None))}, {ps: INV}, no)
    add("died_ten_nai", 1, {ps: dict(died=50, head=dict(ten=None))}, {ps: FAIL}, fu)
    add("hyou_mae", 1, {ps: dict(head=dict(hyou="751e6b916381969b827a81363010d22032bec4177f373a34e8df2e188a32e390"))}, {ps: INV}, no)
    add("yuugen_dumax", 1, {ps: dict(set=[(5, ["dumax_L"], float("nan"))])}, {ps: FAIL}, fu)
    add("yuugen_kowareta_gyou", 1, {ps: dict(set=[(5, ["kn", "before_U"], float("inf"))], broken=[5])}, {ps: FAIL}, fu)
    add("yuugen_sen_de_nai", 1, {ps: dict(set=[(5, ["umax_L"], float("nan"))])}, {}, no)
    add("yuugen_kiroku", 1, {ps: dict(set=[(5, ["kn", "dual_s"], float("nan"))])}, {ps: INV}, no)
    add("kowareta_gyou", 1, {ps: dict(broken=[9])}, {ps: INV}, no)
    add("kake_kn", 1, {ps: dict(set=[(9, ["kn", "before_U"], None)])}, {ps: INV}, no)
    add("kake_enext", 1, {ps: dict(no_enext=True)}, {ps: INV}, no)
    add("kake_kiroku", 1, {ps: dict(set=[(9, ["kn", "L0"], None)])}, {ps: INV}, no)
    add("kake_joutai", 1, {ps: dict(rm_state=[17])}, {ps: INV}, no)
    add("yuugen_joutai", 1, {ps: dict(nan_state=[17])}, {ps: INV}, no)
    add("kireta", 1, {ps: dict(cut=40)}, {ps: NR}, no)
    add("nai_hashiri", 1, {ps: None}, {ps: NR}, no)
    add("nai_nashi", 1, {p0: None}, {p0: NR, **{n: INV for n in L24}}, no)
    add("stop_koeta", 1, {ps: dict(set=[(9, ["stop", "solve"], 2e-11)])}, {ps: FAIL}, fu)
    add("soto_no_ten", 1, {ps: dict(set=[(9, ["bad_w"], 1e-3)])}, {ps: FAIL}, fu)
    # P 統括の決め 8170934305
    add("kire_yuugen", 1, {ps: dict(cut=40, set=[(5, ["kn", "before_U"], nan)])}, {ps: FAIL}, fu)
    add("kire_stop", 1, {ps: dict(cut=40, set=[(9, ["stop", "solve"], 2e-11)])}, {ps: NR}, no)
    add("kire_soto_no_ten", 1, {ps: dict(cut=40, set=[(9, ["bad_w"], 1e-3)])}, {ps: NR}, no)
    add("kire_sen12", 1, {ps: dict(cut=40, E={20: 1.002 * E0})}, {ps: NR}, no)
    add("kire_sen13", 1, {p0: dict(cut=40, set=[(7, ["dumax_H"], 1.01e-9 * yomi.U_ABS)])}, {p0: NR, **{n: INV for n in L24}}, no)
    add("karappo", 1, {ps: dict(empty=True)}, {ps: NR}, no)
    add("kakikake_gyou", 1, {ps: dict(cut=40, broken=[39])}, {ps: NR}, no)
    add("kake_to_stop", 1, {ps: dict(set=[(11, ["kn", "L0"], None), (9, ["stop", "solve"], 2e-11)])}, {ps: INV}, no)
    add("kake_to_sen12", 1, {ps: dict(rm_state=[17], E={100: 1.002 * E0})}, {ps: INV}, no)
    add("settei_muL", 1, {ps: dict(head=dict(muL=0.02))}, {ps: INV}, tk)
    add("settei_died", 1, {ps: dict(head=dict(muL=0.02), died=50)}, {ps: FAIL}, tk)
    add("settei_kire", 1, {ps: dict(head=dict(force=True), cut=40)}, {ps: INV}, tk)
    add("settei_yuugen", 1, {ps: dict(head=dict(N=36), set=[(5, ["dumax_L"], nan)])}, {ps: FAIL}, tk)
    add("atama_kake", 1, {ps: dict(head=dict(muL=None))}, {ps: INV}, no)
    add("cells_kiroku_chigai", 1, {ps: dict(set=[(9, ["cells"], [1, 0])])}, {ps: INV}, no)
    add("enext0_nan", 1, {ps: dict(enext0=nan)}, {}, no)
    add("enext0_nan_kowareta", 1, {ps: dict(enext0=nan, broken_done=True)}, {ps: NR}, no)
    add("enext1_nan", 1, {ps: dict(enext1=inf)}, {ps: FAIL}, fu)
    add("enext1_nan_kowareta", 1, {ps: dict(enext1=nan, broken_done=True)}, {ps: FAIL}, fu)
    add("kake_stop", 1, {ps: dict(set=[(9, ["stop", "theta"], None)])}, {ps: INV}, no)
    add("kake_bad_w", 1, {ps: dict(set=[(9, ["bad_w"], None)])}, {ps: INV}, no)
    add("kake_lines", 1, {ps: dict(no_lines=True)}, {ps: INV}, no)
    add("nashi_joutai_nan", 1, {p0: dict(nan_state=[17])}, {p0: INV, **{n: INV for n in L24}}, no)
    add("owari_y1_nan", 1, {ps: dict(nan_state=[320])}, {ps: INV}, no)
    # 訂正 8171322057 と 2 回めの直し
    frag, other = 'ore_U": NaN, "after', '{"rec": {"k": 5, "umax_L": NaN'
    add("kire_kowareta_sen", 1, {ps: dict(cut=40, raw=['{"rec": {"k": 40, "kn": {"before_U": NaN'])}, {ps: FAIL}, fu)
    add("kire_kire_hashi", 1, {ps: dict(cut=40, raw=[frag])}, {ps: NR}, no)
    add("kire_sen_de_nai", 1, {ps: dict(cut=40, raw=[other])}, {ps: NR}, no)
    add("owari_kire_hashi", 1, {ps: dict(raw=[frag])}, {ps: INV}, no)
    add("settei_kazu", 1, {ps: dict(head=dict(kazu=dict(file="x", sha256="0")))}, {ps: INV}, tk)
    add("settei_theta", 1, {ps: dict(head=dict(theta=0.05))}, {ps: INV}, tk)
    add("settei_CQ", 1, {ps: dict(head=dict(CQ=0.001))}, {ps: INV}, tk)
    add("ten64_NTH64", 1, {ps: dict(head=dict(ten=64, NTH=64 * 16))}, {ps: INV}, no)
    add("settei_NTH", 1, {ps: dict(head=dict(NTH=64 * 16))}, {ps: INV}, tk)
    add("nashi_dual_nan", 1, {p0: dict(set=[(5, ["kn", "dual_s"], nan)])}, {p0: INV}, no)
    add("nashi_worksU_nan", 1, {p0: dict(set=[(5, ["kn", "work_s_U"], nan)])}, {p0: FAIL}, fu)      # FAIL でも比べには使う
    add("nashi_fail_dumax_nan", 1, {p0: dict(set=[(5, ["dumax_L"], nan)])}, {p0: FAIL}, fu)
    add("nashi_kake_dumax", 1, {p0: dict(set=[(0, ["dumax_L"], None), (5, ["dumax_H"], None)])}, {p0: INV}, no)
    add("nashi_fail_E_nan", 1, {p0: dict(set=[(5, ["kn", "before_U"], nan)])}, {p0: FAIL, **{n: INV for n in L24}}, fu)
    add("nashi_fail_cells", 1, {p0: dict(set=[(5, ["kn", "work_s_U"], nan), (9, ["cells"], [1, 0])])}, {p0: FAIL, **{n: INV for n in L24}}, fu)
    add("nashi_fail_settei", 1, {p0: dict(set=[(5, ["kn", "work_s_U"], nan)], head=dict(muL=0.02))}, {p0: FAIL, **{n: INV for n in L24}}, tk)
    add("nashi_kowareta", 1, {p0: dict(broken=[9])}, {p0: INV, **{n: INV for n in L24}}, no)
    add("nashi_kowareta_worksU_nan", 1, {p0: dict(set=[(5, ["kn", "work_s_U"], nan)], broken=[5])}, {p0: FAIL, **{n: INV for n in L24}}, fu)
    add("midare_worksU_nan", 1, {ps: dict(set=[(5, ["kn", "work_s_U"], nan)])}, {ps: FAIL}, fu)
    add("nashi_cells_chigai", 1, {p0: dict(set=[(9, ["cells"], [1, 0])])}, {p0: INV, **{n: INV for n in L24}}, no)
    add("kake_K_ato_sen12", 1, {ps: dict(set=[(11, ["kn", "n_pts"], None)], E={100: 1.002 * E0})}, {ps: INV}, no)
    add("kire_K_ato_sen12", 1, {ps: dict(cut=200, set=[(11, ["kn", "n_pts"], None)], E={100: 1.002 * E0})}, {ps: NR}, no)
    # 走りの版の照らし（段 2 の台本で足した分）。札は替わらず、組の語だけ付かない
    hg = yomi.HAN_GO
    other = lambda s: dict(s, **{"run980.py": "0" * 64})
    all14 = yomi.DAN[1] + yomi.DAN[2]
    add("han_1hon", 2, {ph: dict(sha=other)}, {}, hg)
    add("han_hanbun", 2, {n: dict(sha=other) for n in all14[::2]}, {}, hg)
    add("han_zenbu_onaji_de_Y_to_chigau", 2, {n: dict(sha=other) for n in all14}, {}, hg)
    add("han_nai", 2, {ph: dict(head_nashi=["sha256"])}, {}, hg)
    add("han_file_tarinai", 2, {ph: dict(sha=lambda s: {k: v for k, v in s.items() if k != "theta.py"})}, {}, hg)
    add("han_file_yobun", 2, {ph: dict(sha=lambda s: dict(s, **{"x.py": "0" * 64}))}, {}, hg)
    add("han_dan1", 1, {ps: dict(sha=other)}, {}, hg)
    add("han_to_fail_onaji", 2, {ph: dict(sha=other, died=50)}, {ph: FAIL}, hg)
    add("han_to_fail_betsu", 2, {ph: dict(sha=other), ps: dict(died=50)}, {ps: FAIL}, hg)
    add("han_to_settei", 2, {ph: dict(sha=other, head=dict(muL=0.02))}, {ph: INV}, hg)
    add("atama_kowareta_died", 2, {ph: dict(atama_kowareta=True, died=50)}, {ph: FAIL}, fu)
    ag = yomi.ATAMA_GO
    add("atama_kowareta", 2, {ph: dict(atama_kowareta=True)}, {ph: INV}, ag)
    add("atama_kowareta_kire", 2, {ph: dict(atama_kowareta=True, cut=40)}, {ph: INV}, ag)
    add("atama_kowareta_yuugen", 2, {ph: dict(atama_kowareta=True, set=[(5, ["kn", "before_U"], nan)])}, {ph: INV}, ag)
    add("atama_kowareta_hoka_died", 2, {ph: dict(atama_kowareta=True), ps: dict(died=50)}, {ph: INV, ps: FAIL}, ag)
    add("atama_kowareta_nashi", 1, {p0: dict(atama_kowareta=True)}, {p0: INV, **{n: INV for n in L24}}, ag)
    # 頭 2 本（8190009453 の 1・5）
    full = lambda **kw: (lambda d: dict(d, **kw))
    two = lambda n, ch, want, g, dan=1: add("atama2_" + n, dan, ch, want, g)
    two("onaji", {ps: dict(atama2={})}, {}, no)
    two("onaji_kire", {ps: dict(atama2={}, cut=0)}, {ps: NR}, no)
    two("muL_mae", {ps: dict(atama2=dict(h=full(muL=0.02)))}, {ps: INV}, no)
    two("muL_ushiro", {ps: dict(head=dict(muL=0.02), atama2=dict(h=full(muL=0.01)))}, {ps: INV}, tk)
    bad = lambda d: dict(d, sha256=other(d["sha256"]))
    good = lambda d: dict(d, sha256=dict(yomi.han_sha256(yomi.REPO)))
    two("han_mae", {ps: dict(atama2=dict(h=bad))}, {ps: INV}, no)
    two("han_ushiro", {ps: dict(sha=other, atama2=dict(h=good))}, {ps: INV}, hg)
    two("ten_mae", {ps: dict(atama2=dict(h=full(ten=64)))}, {ps: INV}, no)
    two("ten_ushiro", {ps: dict(head=dict(ten=64), atama2=dict(h=full(ten=256)))}, {ps: INV}, no)
    two("lines", {ps: dict(atama2=dict(l=full(solve=2e-11)))}, {ps: INV}, no)
    two("atama_dake", {ps: dict(atama2=dict(atama_dake=True))}, {ps: INV}, no)
    two("ayumi_no_ato", {ps: dict(atama2=dict(ato=True))}, {ps: INV}, no)
    two("died", {ps: dict(atama2=dict(h=full(muL=0.02)), died=50)}, {ps: FAIL}, fu)
    two("nashi", {p0: dict(atama2=dict(h=full(muL=0.02)))}, {p0: INV, **{n: INV for n in L24}}, no)
    add("jun_wa", 1, {ps: dict(set=[(1, ["kn", "work_e_U"], 0.5)])}, {ps: YOMENU}, no)
    add("dan2_PSm_soto", 2, {"PSm_h_36_1": dict(E={300: 1.002 * E0})}, {"PSm_h_36_1": FAIL}, fu)
    return c


def main():
    p = argparse.ArgumentParser()
    p.add_argument("out")
    p.add_argument("--prefix", default="nise_")
    o = p.parse_args()
    out = os.path.abspath(o.out)
    assert not os.path.exists(out) or not os.listdir(out), "空の置き場が要る"
    m = Maker(out, o.prefix, dkyoku.Dkyoku(yomi.REPO))
    for name in yomi.DAN[1] + yomi.DAN[2]:
        m.run(f"{out}/_moto/{o.prefix}{name}", name, {})
    exp = {}
    for cname, dan, ch, want, g in cases():
        m.case(cname, ch)
        names = [n for k in ([1] if dan == 1 else [1, 2]) for n in yomi.DAN[k]]
        exp[cname] = dict(dan=dan, prefix=o.prefix, G7=g, fuda={n: want.get(n, OK) for n in names})
    json.dump(exp, open(out + "/expected.json", "w"), ensure_ascii=False, indent=1)
    print("written", len(exp), "cases")


if __name__ == "__main__":
    main()
