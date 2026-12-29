"""再一致で足す場合（8190009453 の 3 の died の在る・無し、2 人の書き手が字で決まらず選んだ読みの (a)〜(g)）。tsukuru_awase.py が読む。名の頭は x_。"""
import json


def sai(add, ins, post_two_heads, E0, yomi):
    ps2, p02, ps1, p01, pl2 = "PS_h_36_1", "P0_h_36_1", "PS_l_24_1", "P0_l_24_1", "PL_h_36_1"
    T = dict(midare2=ps2, nashi2=p02, midare1=ps1, nashi1=p01)
    nan = [(9, ["kn", "before_U"], float("nan"))]
    other = lambda s: dict(s, **{"run980.py": "0" * 64})
    KIRE = lambda L: [L[0][:-7]] + L[1:]             # 頭の行が途中で切れた
    NORI = lambda L: [L[0] + L[0]] + L[1:]           # 改行の前で切れて続けた（頭が 2 度、lines は 1 本）
    # (a)・3：頭が読めない × died・有限でない数・切れ
    for f, fn, c in (("kire", KIRE, "H"), ("nori", NORI, "W")):
        for t, n in T.items():
            for v, spec in (("shizuka", {}), ("died", dict(died=50)), ("nan", dict(set=nan)), ("cut", dict(cut=40)), ("cut_nan", dict(cut=40, set=nan))):
                add(f"x_a_{f}_{t}_{v}", c, {n: dict(spec, post=fn)})
    # (f)：頭が読めず died の無い走り＋別の走りが FAIL
    for lab, ch in (("dan1_died", {ps2: dict(post=KIRE), ps1: dict(died=50)}), ("dan2_died", {ps2: dict(post=KIRE), pl2: dict(died=50)}),
                    ("dan2_sen12", {ps2: dict(post=KIRE), pl2: dict(E={300: 1.002 * E0})}), ("atama1_dan2_died", {ps1: dict(post=KIRE), pl2: dict(died=50)}),
                    ("nashi_dan2_died", {p02: dict(post=KIRE), pl2: dict(died=50)}), ("atama_died_hoka_shizuka", {ps2: dict(post=KIRE, died=50), pl2: {}})):
        add(f"x_f_{lab}", "H", ch)
    # (b)：違う頭 2 本で died・有限でない数
    two = dict(sha_mae=("sha", None), sha_ushiro=(None, "sha"), muL_mae=({"muL": 0.02}, None), muL_ushiro=(None, {"muL": 0.02}), ten_mae=({"ten": 64}, None), ten_ushiro=(None, {"ten": 64}))
    lines2 = lambda L: [L[0], L[1].replace("1e-11", "2e-11")] + L
    for t, n in (("midare2", ps2), ("nashi2", p02), ("midare1", ps1)):
        for k, (a, b) in two.items():
            add(f"x_b_{k}_{t}_died", "V", {n: dict(died=50, post=post_two_heads(a, b))})
        add(f"x_b_lines_{t}_died", "V", {n: dict(died=50, post=lines2)})
    for k, (a, b) in two.items():
        add(f"x_b_{k}_midare2_nan", "V", {ps2: dict(set=nan, post=post_two_heads(a, b))})
    # (c)：頭だけが 2 度で lines が 1 本
    def dake(first, second):
        f = post_two_heads(first, second)
        return lambda L: (lambda M: [M[0]] + [M[2]] + M[3:])(f(L))
    for t, n in (("midare2", ps2), ("midare1", ps1), ("nashi2", p02), ("nashi1", p01)):
        for k, (a, b) in (("onaji", (None, None)), ("sha_mae", ("sha", None)), ("sha_ushiro", (None, "sha"))):
            for v, spec in (("shizuka", {}), ("died", dict(died=50)), ("cut", dict(cut=40))):
                add(f"x_c_{k}_{t}_{v}", "W" if k == "onaji" else "V", {n: dict(spec, post=dake(a, b))})
    # (d)：空の行だけ・書きかけの 1 行だけ
    whole = lambda L: L[0]
    raw = dict(kara=lambda L: "", gyou1=lambda L: "\n", gyou3=lambda L: "\n\n\n", kuuhaku=lambda L: "  \n", kakikake=lambda L: L[0][:20], kakikake_nl=lambda L: L[0][:20] + "\n",
               atama_nl_nashi=whole, atama_dake=lambda L: L[0] + "\n", kara_kakikake=lambda L: "\n" + L[0][:20], nan_kakikake=lambda L: '{"head": {"x": NaN', kara_atama=lambda L: "\n" + whole(L)[:-7] + "\n")
    for k, fn in raw.items():
        for t, n in (("midare2", ps2), ("midare1", ps1)):
            add(f"x_d_{k}_{t}", "H" if k in ("gyou1", "gyou3", "kuuhaku", "kara_kakikake", "nan_kakikake", "kara_atama") else "W", {n: dict(post=fn)})
    add("x_d_saki_kara", "H", {ps2: dict(post=lambda L: ["", ""] + L)})
    add("x_d_aida_kara", "H", {ps2: dict(post=ins(1, ""))})
    add("x_d_atama_nuke", "H", {ps2: dict(post=lambda L: L[1:])})
    add("x_d_atama_nuke_kire", "H", {ps2: dict(cut=40, post=lambda L: L[1:])})
    # (e)：そろわない走りの線 15
    stop = [(9, ["stop", "solve"], 2e-11)]
    for k, spec in (("cut", dict(cut=40)), ("cut_soto", dict(cut=40, set=stop)), ("died", dict(died=50)), ("died_soto", dict(died=50, set=stop)),
                    ("kake_theta", dict(set=[(9, ["stop", "theta"], None)])), ("kake_lines", dict(no_lines=True)), ("kowareta", dict(broken=[9])), ("kake_badw", dict(set=[(9, ["bad_w"], None)]))):
        for t, n in (("midare2", ps2), ("nashi2", p02), ("midare1", ps1)):
            add(f"x_e_{k}_{t}", "?", {n: spec})
    # (g)：段 1 の同じ頭の重なり（と段 2 の同じ形）
    same = post_two_heads(None, None)
    for t, ns in (("ps1", [ps1]), ("p01", [p01]), ("dan1_zenbu", list(yomi.DAN[1])), ("ps2", [ps2])):
        for v, spec in (("shizuka", {}), ("died", dict(died=50)), ("cut", dict(cut=40)), ("nan", dict(set=nan)), ("sen12", dict(E={100: 1.002 * E0}))):
            add(f"x_g_{t}_{v}", "W", {n: dict(spec, post=same) for n in ns})
    add("x_g_ps1_dan2_died", "W", {ps1: dict(post=same), pl2: dict(died=50)})
