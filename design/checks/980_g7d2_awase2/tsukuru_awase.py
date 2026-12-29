"""作った入力：台本 b の tsukuru.cases()（b の書き手の場合）に、突き合わせの場合を足す。python tsukuru_awase.py W
分け（書き手 Y の run980.py から見て）：W = Y の版のまま書き得る／V = 別の版・直の起動で書き得る／H = 手で壊さないと出ない／? = b の場合（分けは名で後から付ける）。本物の走りは読まない。"""
import json, math, os, sys
import numpy as np

W = os.path.abspath(sys.argv[1])
sys.path.insert(0, W + "/b/design/checks/980_g7d2_yomi_b")
import yomi, dkyoku, tsukuru

E0 = tsukuru.E0
up, dn = (lambda v: float(np.nextafter(v, np.inf))), (lambda v: float(np.nextafter(v, -np.inf)))
NEW = []          # (名, 分け, 走りの替え)


def add(n, c, ch):
    NEW.append((n, c, ch))


def base_e(name):
    M = yomi.STEPS[int(name.split("_")[2])]
    return [E0 * (1 - 0.5 * k / M) for k in range(M + 1)], M


def K_list(e, M, ws1=0.0, after=None):
    """作った記録から、台本と同じ式の K_n"""
    out = []
    for n in range(M):
        bU, aU = e[n], (after or {}).get(n + 1, e[n + 1])
        out.append((bU + aU + 0.0 + 0.0) * (tsukuru.NPTS + 2 * tsukuru.NCUR) * 2.0 ** -53 + (2 * abs(ws1 if n == 0 else 0.0) + 0.0) + abs(0.1 * 2.0 * 0.0))
    return out


def sakai():
    # 線 12：途中の歩（段 1、k=100）と終わり（段 2、k=720）。丁度・隣の上下
    for name, j in (("PS_l_24_1", 100), ("PS_h_36_1", None)):
        e, M = base_e(name)
        j = M if j is None else j
        acc = 0.0
        for q in K_list(e, M)[:j]:
            acc += q
        rhs = 1.001 * e[0] + acc
        for lab, v in (("choudo", rhs), ("ue", up(rhs)), ("shita", dn(rhs))):
            ch = dict(enext1=v) if j == M else dict(E={j: v}, set=[(j, ["kn", "after_U"], e[j])])
            add(f"sk12_{name}_{lab}", "W", {name: ch})
    # 線 13
    U = yomi.U_ABS
    v = 1e-9 * U
    while v / U > 1e-9:
        v = dn(v)
    while up(v) / U <= 1e-9:
        v = up(v)
    for lab, x in (("uchi", v), ("soto", up(v))):
        for k in (0, 7, 320):
            add(f"sk13_{lab}_k{k}", "W", {"P0_l_24_1": dict(set=[(k, ["dumax_H"], x)])})
        add(f"sk13_36_{lab}", "W", {"P0m_h_36_1": dict(set=[(720, ["dumax_L"], x)])})
    # 線 15
    for q, lim in (("curve", 2.6e-14), ("solve", 1e-11), ("theta", 3e-11), ("map", 8.9e-16)):
        for lab, x in (("choudo", lim), ("ue", up(lim))):
            add(f"sk15_{q}_{lab}", "W", {"PS_h_36_1": dict(set=[(720, ["stop", q], x)])})
    add("sk15_badw_saisho", "W", {"PS_h_36_1": dict(set=[(9, ["bad_w"], 5e-324)])})
    # 行 3 の 1000 倍（無しの走りの |𝓔′| の最大）
    x = E0 / 1000
    while E0 < 1000 * x:
        x = dn(x)
    while not E0 < 1000 * up(x):
        x = up(x)
    for lab, y in (("uchi", x), ("soto", up(x)), ("fu_soto", -up(x))):
        add(f"sk3_bai_{lab}", "W", {"P0_h_36_1": dict(E={50: y})})
    # 行 4 の ΣK_n = 𝓔′(0)/10000：足す順の丸めが分かれる所を探す
    for name in ("PL_l_24_1", "PS_h_36_1"):
        e, M = base_e(name)
        thr = e[0] / 10000
        rest = math.fsum(K_list(e, M)[1:])
        w0 = thr - rest - K_list(e, M)[0]
        found, w = {}, w0
        for _ in range(3000):
            w = dn(w)
        for _ in range(6000):
            K = K_list(e, M, ws1=w / 2)      # work_s_U = w/2 は 2|ws| = w として K_0 に入る
            acc = 0.0
            for q in K:
                acc += q
            key = (bool(acc > thr), bool(math.fsum(K) > thr))
            found.setdefault(key, w / 2)
            w = up(w)
        for (a_, b_), ws in sorted(found.items()):
            add(f"sk4_{name}_cum{int(a_)}_fsum{int(b_)}", "W", {name: dict(set=[(1, ["kn", "work_s_U"], ws)])})
    # 行 5 の動き 1
    four = ["P0_l_24_1", "PS_l_24_1", "PL_l_24_1", "PSe_l_24_1"]
    add("sk_ugoki_24", "W", {n: dict(state=dict(cross=24)) for n in four})
    for c in (35, 36, 37):
        add(f"sk_ugoki36_{c}", "W", {n: dict(state=dict(cross=c)) for n in ("P0_h_36_1", "PS_h_36_1", "PL_h_36_1")})
    # 行 6：終わりが始めと同じ／隣
    e, M = base_e("PS_h_36_1")
    for lab, v in (("onaji", e[0]), ("ue", up(e[0]))):
        E = {k: v * (1 - 0.0005 * (M - k) / M) for k in range(541, M + 1)}
        E[540] = e[0] * 0.999
        add(f"sk6_{lab}", "W", {"PS_h_36_1": dict(E=E)})


def han():
    other = lambda key: (lambda s: dict(s, **{key: "0" * 64}))
    for key in sorted(yomi.han_sha256(yomi.REPO)):
        add(f"han17_{key}", "V", {"PS_h_36_1": dict(sha=other(key))})
    o = other("run980.py")
    add("han_mojiretsu", "H", {"PS_h_36_1": dict(head=dict(sha256="x"))})
    add("han_dan1_run", "V", {"PS_l_24_1": dict(sha=o)})
    add("han_dan1_nashi", "V", {"P0_l_24_1": dict(sha=o)})
    add("han_dan1_zenbu", "V", {n: dict(sha=o) for n in yomi.DAN[1]})
    add("han_dan1_ran_nai", "H", {"PS_l_24_1": dict(head_nashi=["sha256"])})
    add("han_dan1_fail", "V", {"PS_l_24_1": dict(sha=o, died=50)})
    add("han_dan1_fail_dan2_han", "V", {"PS_l_24_1": dict(died=50), "PS_h_36_1": dict(sha=o)})
    add("han_hoka_no_kake", "V", {"PS_h_36_1": dict(sha=o, rm_state=[17])})


def post_two_heads(first, second):
    """頭と lines を書いた後、歩 0 の記録の前に切れて、同じ命令で続けた形（run980.py の last < 0 の道）"""
    def f(L):
        h = json.loads(L[0])["head"]
        def mk(ch):
            q = dict(h)
            if ch == "sha":
                q["sha256"] = dict(q["sha256"], **{"run980.py": "0" * 64})
            elif ch:
                q.update(ch)
            return json.dumps(dict(head=q))
        return [mk(first), L[1], mk(second)] + L[1:]
    return f


def ins(at, *lines):
    return lambda L: L[:at] + list(lines) + L[at:]


def nori(k, tail):
    """歩 k の行が改行の前で切れ、続きの行が同じ行に付いた形"""
    return lambda L: L[: 2 + k] + [L[2 + k] + tail] + L[3 + k:]


def hashiri_no_katachi():
    ps, ph, p0 = "PS_l_24_1", "PS_h_36_1", "P0_h_36_1"
    res = '{"resumed": 39}'
    paused = '{"paused": 40, "secs": 1.0, "cpu": 1.0, "peak_GB": 1.0, "E_next": [0.0, 1e-07]}'
    for n in (ps, ph):
        t = n[-6:]
        for lab, a, b, c in (("Y_betsu", None, "sha", "V"), ("betsu_Y", "sha", None, "V"), ("onaji", None, None, "W"), ("settei_ok", {"muL": 0.02}, None, "V"),
                             ("ok_settei", None, {"muL": 0.02}, "V"), ("ten64_ok", {"ten": 64}, None, "V"), ("ok_ten64", None, {"ten": 64}, "V")):
            add(f"atama2_{lab}_{t}", c, {n: dict(post=post_two_heads(a, b))})
        add(f"atama2_kitta_{t}", "W", {n: dict(post=lambda L: L[:2] + L[:2])})
        add(f"atama_dake_{t}", "W", {n: dict(post=lambda L: L[:2])})
        add(f"atama_nori_{t}", "W", {n: dict(post=lambda L: [L[0] + L[0], L[1]] + L[1:])})
    add("tsuzuki_ok", "W", {ph: dict(post=ins(42, res))})
    add("tsuzuki_paused", "W", {ph: dict(post=ins(42, paused, res))})
    add("tsuzuki_saigo", "W", {ph: dict(post=lambda L: L[:-1] + ['{"resumed": 720}', L[-1]])})
    add("paused_owari", "W", {ph: dict(cut=40, post=lambda L: L + [paused])})
    add("paused_owari_dan1", "W", {ps: dict(cut=40, post=lambda L: L + [paused])})
    add("paused_stop", "W", {ph: dict(cut=40, set=[(9, ["stop", "solve"], 2e-11)], post=lambda L: L + [paused])})
    add("paused_nan", "W", {ph: dict(cut=40, set=[(9, ["kn", "before_U"], float("nan"))], post=lambda L: L + [paused])})
    add("paused_nashi", "W", {p0: dict(cut=40, post=lambda L: L + [paused])})
    add("nori_tsuzuki", "W", {ph: dict(post=nori(39, res))})
    add("nori_tsuzuki_saigo", "W", {ph: dict(post=nori(720, '{"resumed": 720}'))})
    add("nori_kire", "W", {ph: dict(cut=40, post=nori(39, res))})
    add("nori_nan", "W", {ph: dict(set=[(39, ["kn", "before_U"], float("nan"))], post=nori(39, res))})
    add("kire_states_nashi", "W", {ph: dict(cut=40, rm_state=list(range(41, 721)))})
    add("died_1", "W", {ph: dict(died=1)})
    add("died_saigo", "W", {ph: dict(died=721)})
    add("died_nashi_dan2", "W", {p0: dict(died=50)})
    add("died_joutai_nashi", "W", {ph: dict(died=50, rm_state=list(range(50, 721)))})
    add("died_stop", "W", {ph: dict(died=50, set=[(9, ["stop", "solve"], 2e-11)])})
    add("died_han", "V", {ph: dict(died=50, sha=lambda s: dict(s, **{"run980.py": "0" * 64}))})
    for lab, frag in (("sen_nan", '{"rec": {"k": 40, "kn": {"before_U": NaN'), ("hoka_nan", '{"rec": {"k": 40, "umax_L": NaN'), ("nan_dake", 'ore_U": NaN, "after'),
                      ("rec", '{"rec": {"k": 40, "surf_U": 0.0'), ("died", '{"died": 40, "why": "x'), ("di", '{"di')):
        add(f"hashi_{lab}", "W", {ph: dict(cut=40, post=(lambda f: lambda L: L + [f])(frag))})
    add("nashi_log_nai", "W", {ph: dict(post=lambda L: None)})
    # 有限でない数（欄ごと。終わった走り／切れた走り）
    fields = [["kn", q] for q in ("before_U", "after_U", "work_s_U", "work_e_U", "sg", "mu", "dA", "n_pts", "n_curve", "dual_s", "L0", "L1")] + \
        [["surf_U"], ["dumax_L"], ["dumax_H"], ["dsurf"], ["E_step", "visc"], ["E_step", "before"], ["bad_w"], ["umax_L"]] + [["stop", q] for q in ("curve", "solve", "theta", "map")]
    for p in fields:
        for n, t in ((ph, "midare"), (p0, "nashi")):
            add(f"nan_{t}_{'.'.join(p)}", "W", {n: dict(set=[(9, p, float("nan"))])})
        add(f"nan_kire_{'.'.join(p)}", "W", {ph: dict(cut=40, set=[(9, p, float("nan"))])})
    add("nan_lines", "H", {ph: dict(post=lambda L: [L[0], L[1].replace("1e-11", "NaN")] + L[2:])})
    add("nan_enext_midare", "W", {ph: dict(enext1=float("inf"))})
    add("nan_enext_nashi", "W", {p0: dict(enext1=float("inf"))})
    add("nan_surf0", "W", {ph: dict(set=[(0, ["surf_U"], float("inf"))])})
    add("nan_owari_joutai", "W", {ph: dict(nan_state=[720])})
    # 記録の無い走り
    for n in ("P0_h_36_1", "P0_l_36_1", "P0m_l_36_1", "P0m_h_36_1", "PSm_h_36_1", "PL_h_36_1", "P0_l_24_1", "PSe_l_24_1"):
        add(f"nai_{n}", "W", {n: None})
    add("nai_dan2_zenbu", "W", {n: None for n in yomi.DAN[2]})
    add("nai_dan1_zenbu", "W", {n: None for n in yomi.DAN[1]})
    # 段 1 の結果の渡し方と重ね
    other = lambda s: dict(s, **{"run980.py": "0" * 64})
    add("dan_fail1", "W", {ps: dict(died=50)})
    add("dan_fail1_settei2", "V", {ps: dict(died=50), ph: dict(head=dict(muL=0.02))})
    add("dan_settei1_fail2", "V", {ps: dict(head=dict(muL=0.02)), ph: dict(died=50)})
    add("dan_kire1_koe", "W", {ps: dict(cut=40, set=[(9, ["stop", "solve"], 2e-11)])})
    add("dan_jouken1", "W", {ps: dict(E={k: E0 * (1 + 0.0005 * (k - 239) / 82) for k in range(240, 321)})})


class Maker(tsukuru.Maker):
    def run(self, d, name, spec):
        super().run(d, name, spec)
        if "post" in spec:
            L = open(d + "/log").read().split("\n")[:-1]
            tail_frag = None
            L = spec["post"](L)
            if L is None:
                os.remove(d + "/log")
            else:
                open(d + "/log", "w").write(L if isinstance(L, str) else "\n".join(L) + "\n")


def main():
    W2 = os.path.abspath(sys.argv[2]) if len(sys.argv) > 2 else None      # 在れば、行 3・4 の境だけを別の置き場に作り直す
    out = (W2 or W) + "/in"
    m = Maker(out, "nise_", dkyoku.Dkyoku(yomi.REPO))
    for name in yomi.DAN[1] + yomi.DAN[2]:
        m.run(f"{out}/_moto/nise_{name}", name, {})
    sakai(); han(); hashiri_no_katachi()
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import sai_bamen
    sai_bamen.sai(add, ins, post_two_heads, E0, yomi)
    import dan1_ten_hyou                                                    # awase2 で足した：段 1 の側の ten・hyou だけ違う形
    dan1_ten_hyou.tasu(add, post_two_heads, E0, yomi)
    meta = [] if not W2 else [x for x in NEW if x[0].startswith(("sk3", "sk4"))]
    for cname, dan, ch, want, g in ([] if W2 else tsukuru.cases()):
        meta.append(("b:" + cname, "?", ch))
    meta += [] if W2 else NEW
    lst = []
    for i, (cname, c, ch) in enumerate(meta):
        d = f"c{i:03d}"
        m.case(d, ch)
        lst.append(dict(dir=d, name=cname, wake=c, kae=sorted(ch)))
    json.dump(lst, open((W2 or W) + "/cases.json", "w"), ensure_ascii=False, indent=0)
    print("cases", len(lst))


main()
