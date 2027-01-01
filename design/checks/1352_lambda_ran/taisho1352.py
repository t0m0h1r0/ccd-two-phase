"""#1352 の対照（紙の 7 節。読む所・d_m と、5 節の対照 1〜7・平行移動の対照）。走りの置き場と値は読まない。
作った曲線と偽のファイルだけ。版 6 のこの字は一度も流していない。

taisho1352.py --ki TREE --out OUT      OUT は新しい置き場（偽のファイルは OUT の下にだけ作る）。1 つでも落ちれば exit 1
判じは hanji1352.judge() をそのまま呼ぶ（JUDGE_FIXED に依らない）。
許しの門（open_gate.py）は、ここでは呼ばない（走りを開かないので）。
"""
import argparse
import hashlib
import json
import math
import os
import shutil
import sys
import time

import hanji1352 as H

D_LINE = 1e-8      # 道具の対照の相対の線（置いた値で、判じの線ではない。実の大きさは測っていない）
# ---- 対照の曲線（紙の 7 節に固定した数） ----
OFF = (.31, .17)               # 中心のずれ（格子の単位）
AX, AY = 1.01, 0.99            # 楕円の半径の倍
BETA = 0.3                     # 2 つめの組：係数の角 th_j = 2 pi j/16 + BETA sin(2 pi j/16)
SHIFT = (2, -1)                # 平行移動の対照：格子の整数個（x, y）


def make_head(run_name, steps_m, table, extra):
    sha, hyou = table
    key, ten = ("M4", 256) if run_name in H.M4_RUNS else ("SM", 64)
    h = dict(name=run_name, M=steps_m, N=H.N_GRID, Nc=H.NC_CURVE, ten=ten, hyou=hyou[key]["v"], kn=True, kazu=None,
             sha256=dict(sha))
    h.update(extra)
    return h


def write_run(d, head, c_start, steps, end="done", junk=False):
    """steps = [(cm, c1, k)]。junk: npz の代わりに壊れた字を置く"""
    import numpy as np
    os.makedirs(d)
    with open(f"{d}/log", "w", encoding="utf-8") as f:
        if head is not None:
            f.write(json.dumps(dict(head=head)) + "\n")
        f.write(json.dumps(dict(rec=dict(k=0))) + "\n")
        for cm, c1, k in steps:
            f.write(json.dumps(dict(rec=dict(k=k))) + "\n")
        if end:
            f.write(json.dumps({end: True}) + "\n")
    if junk:
        for q in ["s_000"] + [f"{p}_{k:03d}" for *_, k in steps for p in ("s", "st")]:
            with open(f"{d}/{q}.npz", "w") as f:
                f.write("not an npz")
        return
    if c_start is not None:
        np.savez(f"{d}/s_000.npz", c1=c_start)
    for cm, c1, k in steps:
        np.savez(f"{d}/s_{k:03d}.npz", c1=c1)
        if cm is not None:
            np.savez(f"{d}/st_{k:03d}.npz", cm=cm)
        else:
            np.savez(f"{d}/st_{k:03d}.npz", other=c1)


def main(argv):
    ap = argparse.ArgumentParser()
    ap.add_argument("--ki", required=True)
    ap.add_argument("--out", required=True)
    o = ap.parse_args(argv)
    import numpy as np
    out = os.path.realpath(o.out)
    assert not os.path.lexists(out), "OUT must be new"
    os.makedirs(out)
    tS, tM = H.version_table(o.ki, H.V_S), H.version_table(o.ki, H.V_M4)
    RM, curve = H.load_code(o.ki)
    res = []

    def ok(name, good, info=None):
        res.append(dict(control=name, ok=bool(good), info=info))

    area = lambda c: float(curve.area_quad(c))
    d_of = lambda c: RM.space(c)["d"]

    # ---- 対照の曲線 2 組（c0 円、c~ 楕円、c1 は c~ から d_m の向きの、傾きが正の根） ----
    def make_set(beta):
        mid = complex(.5 + OFF[0] / H.N_GRID, .5 + OFF[1] / H.N_GRID)
        r = float((complex(RM.make_c(H.NC_CURVE, OFF, H.N_GRID)[0]) - mid).real)      # 係数の半径
        j = 2 * math.pi * np.arange(H.NC_CURVE) / H.NC_CURVE
        th = j + beta * np.sin(j)
        c0 = mid + r * np.cos(th) + 1j * r * np.sin(th)
        ct = mid + r * AX * np.cos(th) + 1j * r * AY * np.sin(th)
        A0, d = area(c0), d_of(ct)
        st, a = float(RM.gradA(ct) @ d), area(RM.cfrom(d))
        pt = area(ct) - A0
        D = st * st - 4 * a * pt
        assert st > 0 and D > 0, "no root with positive slope"
        t = -2 * pt / (st + math.sqrt(D))
        return c0, ct, RM.cfrom(RM.cvec(ct) + t * d), A0, d

    def expect(tag, v, jun):
        got = H.judge(v)
        ok(f"{tag}：順 {jun} に落ちる", got[0] == jun,
           dict(jun=got[0], why=got[2], **{q: v[q] for q in ("alpha0", "s", "a", "p", "lhs_a", "rhs_a")},
                **H.derive(v)))

    for tag, beta in (("組 1", 0.0), ("組 2", BETA)):
        c0, ct, c1, A0, d = make_set(beta)
        v = H.quantities(RM, curve, ct, c0, c1, A0)
        al, s, a, p = v["alpha0"], v["s"], v["a"], v["p"]
        # 対照 1
        expect(f"{tag} 対照 1 c1", v, 9)
        other = RM.cfrom(RM.cvec(c1) - (s / a) * d)
        vo = H.quantities(RM, curve, ct, c0, other, A0)
        expect(f"{tag} 対照 1 c1'", vo, 10)
        ok(f"{tag} c1'：A(c1') = A(c1)（道具）", abs(vo["p"] - p) <= D_LINE * A0, dict(rel=abs(vo["p"] - p) / A0))
        ok(f"{tag} c1'：s' = -s（道具）", abs(vo["s"] + s) <= D_LINE * abs(s), dict(rel=abs(vo["s"] + s) / abs(s)))
        # 対照 2
        t0 = 10 * H.ETA * A0 / al
        expect(f"{tag} 対照 2 面積の線", H.quantities(RM, curve, ct, c0, RM.cfrom(RM.cvec(c1) + t0 * d), A0), 7)
        # 対照 3：p だけを替える（A0 は元のまま）
        expect(f"{tag} 対照 3 実根なし", dict(v, p=s * s / (2 * a)), 7)
        # 対照 4：丸めの大きさ（目安）
        ok(f"{tag} 対照 4：|p'-p| <= eta A0、|s'+s| <= alpha0/4",
           abs(vo["p"] - p) <= H.ETA * A0 and abs(vo["s"] + s) <= al / 4, dict(dp=abs(vo["p"] - p), ds=abs(vo["s"] + s)))
        # 対照 5：|g.r| <= alpha0/4（目安。この対照の中だけで作る。判じの台本は出さない）
        MG, gA, dm = H.mgamma(RM, ct)
        gr = float(np.linalg.solve(MG, RM.gradA(c1)) @ (MG @ dm - gA))
        ok(f"{tag} 対照 5：|g.r| <= alpha0/4", abs(gr) <= al / 4, dict(gr_over_alpha0=gr / al))
        # 対照 6：d だけを c0 から作る。(a) は c~ のまま
        v6 = H.quantities(RM, curve, ct, c0, c1, A0, d=d_of(c0))
        expect(f"{tag} 対照 6 c0 の d", v6, 2)
        # 対照 7
        expect(f"{tag} 対照 7 s を 1+1e-6 倍", dict(v, s=s * (1 + 1e-6)), 4)
        expect(f"{tag} 対照 7 s の符号を逆", dict(v, s=-s), 4)
        # 平行移動：前の歩の c1 を格子の整数個ぶん動かす
        vs = H.quantities(RM, curve, ct, c0 + complex(*SHIFT) / H.N_GRID, c1, A0)
        ok(f"{tag} 平行移動：alpha0 と順・語が替わらない",
           abs(vs["alpha0"] - al) <= D_LINE * abs(al) and H.judge(vs) == H.judge(v),
           dict(rel=abs(vs["alpha0"] - al) / abs(al), jun=H.judge(vs)[0]))

    # ---- d_m そのもの：curve.evalz だけで、別の点（区間を 4 つに割った Gauss 32 点）に M_Gamma と grad A を組み直す ----
    gx, gw = np.polynomial.legendre.leggauss(32)
    sig = (np.arange(4 * H.NC_CURVE)[:, None] + (gx[None, :] + 1) / 2).ravel() / 4
    w = np.tile(gw / 8, 4 * H.NC_CURVE)
    Phi = np.stack([curve.evalz(e, sig).real for e in np.eye(H.NC_CURVE, dtype=complex)], 1)

    def independent(c):
        xp = curve.evalz(c, sig, 1)
        M = (Phi * (w * np.abs(xp))[:, None]).T @ Phi
        n = -1j * xp                                   # 反時計回りの曲線の外向きの法線 × |X'|
        M2, g = np.zeros((2 * H.NC_CURVE,) * 2), np.zeros(2 * H.NC_CURVE)
        for j, part in enumerate((n.real, n.imag)):
            M2[j::2, j::2] = M
            g[j::2] = (Phi * w[:, None] * part[:, None]).sum(0)
        return M2, g

    for tag, beta in (("組 1", 0.0), ("組 2", BETA)):
        ct = make_set(beta)[1]
        dd = d_of(ct)
        M2, g = independent(ct)
        res_rel = float(np.linalg.norm(M2 @ dd - g) / np.linalg.norm(g))
        alt = np.linalg.solve(M2, g)
        diff = float(np.linalg.norm(dd - alt) / np.linalg.norm(alt))
        ok(f"d_m {tag}：別の組み方の行列の残り（相対）", res_rel <= D_LINE, dict(rel=res_rel))
        ok(f"d_m {tag}：別の組み方で解いた d との差（相対）", diff <= D_LINE, dict(rel=diff))
        al_c, al_i = area(RM.cfrom(dd)), area(RM.cfrom(alt))
        ok(f"a = A(d_m) {tag}：別の組み方の d との差（相対）", abs(al_c - al_i) <= D_LINE * abs(al_i),
           dict(a=al_c, rel=abs(al_c - al_i) / abs(al_i)))

    # ---- 読む所（偽のファイル） ----
    c0, ct, c1, A0, d = make_set(0.0)
    s = float(RM.gradA(c1) @ d)
    other = RM.cfrom(RM.cvec(c1) - (s / area(RM.cfrom(d))) * d)
    ct2 = RM.cfrom(RM.cvec(c1))                        # 歩 2 の偽の予測の曲線（読む所だけに使う）
    c2 = RM.cfrom(RM.cvec(c1) + 1e-3 * d_of(ct2))

    def go(tag, name, M, steps, head_kw=None, end="done", junk=False, nohead=False, start=c0):
        d_ = f"{out}/{tag}/{name}"
        table = tM if name in H.M4_RUNS else tS
        head = None if nohead else make_head(name, M, table, head_kw or {})
        write_run(d_, head, start, steps, end, junk)
        return H.read_run(RM, curve, d_, name, table, M)

    good = [(ct, c1, 1), (ct2, c2, 2)]
    one = [good[0]]
    whys = lambda r: [r["steps"][k][0] for k in sorted(r["steps"])]
    near = lambda x, y: abs(x - y) <= D_LINE * max(abs(y), 1e-300)

    r = go("yomu", "S0_l_24_1", 2, good)
    v2 = r["steps"][2][1]
    ok("読む所：2 歩とも読め、終わりは done", whys(r) == [None, None] and r["end"] == "done")
    ok("読む所：歩 2 の alpha0 は前の歩の c1 から",
       v2 is not None and near(v2["alpha0"], float(RM.gradA(c1) @ d_of(ct2))))
    r = go("yomu_m4", "MA_l_24_1", 2, good)
    ok("読む所：M4 の頭（256 点・hyou.M4）が通る", whys(r) == [None, None])

    # 語の数え方（読む所から判じまで）
    for tag, steps, end, word in (("go_ita", one, "done", H.ITA), ("go_inai", [(ct, other, 1)], "done", H.INAI),
                                  ("go_paused", one, "paused", H.MIHAN)):
        q, rows = H.judge_run(go(tag, "S0_l_24_1", 1, steps, end=end))
        ok(f"走りの語：{tag} は {word}", q["word"] == word and len(rows) == 1 and len(rows[0]) == 1 + len(H.DM_COLS),
           dict(word=q["word"], n_mihan=q["n_mihan"]))

    # 版の照らし：落ちる走りは、npz を 1 つも開かない
    opened, real = [], H.loadz
    H.loadz = lambda path, key: (opened.append(key), real(path, key))[1]
    bad_sha = dict(tS[0], **{"stop.py": "0" * 64})
    no_stop = {k: v for k, v in tS[0].items() if k != "stop.py"}
    bad = [("sha", {"sha256": bad_sha}), ("nostop", {"sha256": no_stop}), ("ten", {"ten": 256}),
           ("name", {"name": "S0_h_24_1"}), ("hyou", {"hyou": "0" * 64}), ("M", {"M": 2}), ("N", {"N": 36}),
           ("kn", {"kn": False}), ("kazu", {"kazu": {}})]
    for tag, kw in bad:
        r = go("han_" + tag, "S0_l_24_1", 1, one, head_kw=kw, junk=True)
        ok("版：" + tag, whys(r) == ["版"] and r["end"] is None)
    r = go("han_nohead", "S0_l_24_1", 1, one, nohead=True, junk=True)
    ok("版：頭が無い", whys(r) == ["版"])
    r = go("han_m4_64", "MA_l_24_1", 1, one, head_kw={"ten": 64}, junk=True)
    ok("版：M4 の名で 64 点の頭", whys(r) == ["版"])
    ok("版で落ちた走りは npz を開かない", not opened, dict(opened=len(opened)))
    go("keys", "S0_l_24_1", 2, good)
    ok("開く欄は c1 と cm だけ", set(opened) == {"c1", "cm"}, sorted(set(opened)))
    H.loadz = real

    r = go("tochuu", "S0_l_24_1", 2, one, end="paused")
    ok("途中の走り：歩 2 は「走りが途中」", whys(r) == [None, "走りが途中"] and r["end"] == "paused")
    r = go("kake", "S0_l_24_1", 1, [(None, c1, 1)])
    ok("欄が無い：欄", whys(r) == ["欄"])
    r = go("kake_s000", "S0_l_24_1", 1, one, start=None)
    ok("s_000 が無い：欄", whys(r) == ["欄"])
    r = go("hiyuugen", "S0_l_24_1", 1, [(ct * np.nan, c1, 1)])
    ok("有限でない cm：欄", whys(r) == ["欄"])

    # 1 歩の時間（読む所と判じ。1 本の 320 歩と 12 本ぶんは掛け算の目安）
    d_ = f"{out}/yomu/S0_l_24_1"
    n = 10
    w0, t0 = time.perf_counter(), time.process_time()
    for i in range(n):
        H.judge(H.read_step(RM, curve, d_, 1 + i % 2, A0)[1])
    wall, cpu = (time.perf_counter() - w0) / n, (time.process_time() - t0) / n
    timing = dict(step_wall_s=wall, step_cpu_s=cpu, all_steps=len(H.RUNS) * H.M_STEPS,
                  all_cpu_core_h=cpu * len(H.RUNS) * H.M_STEPS / 3600)

    for r_ in res:
        print("ok " if r_["ok"] else "NG ", r_["control"])
    passed = all(r_["ok"] for r_ in res)
    print("controls:", sum(r_["ok"] for r_ in res), "of", len(res))
    print("timing:", json.dumps(timing))
    sha = lambda f: hashlib.sha256(open(f, "rb").read()).hexdigest()
    with open(f"{out}/taisho1352.json", "x", encoding="utf-8") as f:
        json.dump(dict(hanji_sha256=sha(H.__file__), taisho_sha256=sha(__file__), controls=res, timing=timing),
                  f, ensure_ascii=False, indent=1, default=float)
    for q in os.listdir(out):                      # 自分が作った偽の置き場だけを消す
        if q != "taisho1352.json":
            shutil.rmtree(os.path.join(out, q))
    return 0 if passed else 1


if __name__ == "__main__":
    try:
        sys.exit(main(sys.argv[1:]))
    except SystemExit:
        raise
    except BaseException as e:                     # 道を出さない
        tb = e.__traceback__
        while tb.tb_next is not None and os.path.basename(tb.tb_next.tb_frame.f_code.co_filename).endswith("1352.py"):
            tb = tb.tb_next
        print("stopped:", type(e).__name__, "at line", tb.tb_lineno, file=sys.stderr)
        sys.exit(3)
