"""#1352 の対照（紙の 7 節。判じの式に依らない所だけ：読む所・d_m・a・残り・c1' の作り）。走りの置き場と値は読まない。作った曲線と偽のファイルだけ。
まだ一度も流していない。

taisho1352.py --ki TREE --out OUT      OUT は新しい置き場（偽のファイルは OUT の下にだけ作る）。1 つでも落ちれば exit 1
許しの門（open_gate.py）は、ここでは呼ばない（走りを開かないので）。
"""
import argparse
import json
import os
import shutil
import sys
import time

import hanji1352 as H

D_LINE = 1e-8      # 道具の対照の相対の線（置いた値で、判じの線ではない。実の大きさは測っていない）


def make_head(run_name, steps_m, table, extra):
    sha, hyou = table
    key, ten = ("M4", 256) if run_name in H.M4_RUNS else ("SM", 64)
    h = dict(name=run_name, M=steps_m, N=H.N_GRID, Nc=H.NC_CURVE, ten=ten, hyou=hyou[key]["v"], kn=True, kazu=None,
             sha256=dict(sha))
    h.update(extra)
    return h


def write_run(d, head, c0, steps, end="done", junk=False):
    """steps = [(cm, c1, area, k)]。junk: npz の代わりに壊れた字を置く"""
    import numpy as np
    os.makedirs(d)
    with open(f"{d}/log", "w", encoding="utf-8") as f:
        if head is not None:
            f.write(json.dumps(dict(head=head)) + "\n")
        f.write(json.dumps(dict(rec=dict(k=0, area=0.0))) + "\n")
        for cm, c1, area, k in steps:
            f.write(json.dumps(dict(rec=dict(k=k, area=area))) + "\n")
        if end:
            f.write(json.dumps({end: True}) + "\n")
    if junk:
        for q in ["s_000"] + [f"{p}_{k:03d}" for *_, k in steps for p in ("s", "st")]:
            with open(f"{d}/{q}.npz", "w") as f:
                f.write("not an npz")
        return
    np.savez(f"{d}/s_000.npz", c1=c0)
    for cm, c1, area, k in steps:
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
    c0 = np.asarray(RM.make_c(H.NC_CURVE, (.31, .17), H.N_GRID), complex)
    A0 = area(c0)

    def advance(c, shift):
        """c を少し膨らませてずらし、d(c) の向きの Newton で面積を A0 に戻す（cm は c そのものを使う偽の歩）"""
        d = RM.space(c)["d"]
        pre = c.mean() + (c - c.mean()) * 1.001 + shift
        return RM.area_newton(RM.cvec(pre), d, A0)[1]

    c1 = advance(c0, .002 + .001j)
    c2 = advance(c1, .001 - .002j)
    v, d = H.quantities(RM, curve, c0, c0, c1, A0)
    quad = v["res_quad_1"] * A0
    al, s, a = v["alpha0"], v["s"], v["a"]
    p = area(c1) - A0
    ok("元の歩：a > 0、alpha0 > 0、s > 0", a > 0 and al > 0 and s > 0, dict(alpha0=al, s=s, a=a, p=p))
    # 歩ごとの d_m を見る量（線は未固定なので、値を出すだけで合否にしない）
    extra = {q: v[q] for q in H.DM_COLS}
    ok("d_m を見る量が有限（値は info。線は未固定）", all(x is not None and np.isfinite(x) for x in extra.values()),
       extra)

    # d_m そのものの対照（紙の 7 節の 2）：curve.evalz だけで、別の点（区間を 4 つに割った Gauss 32 点）に M_Gamma と grad A を組み直す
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

    for tag, c in (("c0", c0), ("c1", c1)):
        dd = RM.space(c)["d"]
        M2, g = independent(c)
        res_rel = float(np.linalg.norm(M2 @ dd - g) / np.linalg.norm(g))
        alt = np.linalg.solve(M2, g)
        diff = float(np.linalg.norm(dd - alt) / np.linalg.norm(alt))
        ok(f"d_m {tag}：別の組み方の行列の残り（相対）", res_rel <= D_LINE, dict(rel=res_rel))
        ok(f"d_m {tag}：別の組み方で解いた d との差（相対）", diff <= D_LINE, dict(rel=diff))
        al_c = float(curve.area_quad(RM.cfrom(dd)))
        al_i = float(curve.area_quad(RM.cfrom(alt)))
        ok(f"a = A(d_m) {tag}：別の組み方の d との差（相対）", abs(al_c - al_i) <= D_LINE * abs(al_i),
           dict(a=al_c, rel=abs(al_c - al_i) / abs(al_i)))
    # grad A の並びと向き：2 次の形式なので A(c1 + d) - A(c1) - A(d) = grad A(c1).d
    ok("grad A(c1).d = A(c1+d) - A(c1) - A(d)", quad <= D_LINE * abs(s), dict(rel=quad / abs(s)))

    # c1' の作り：c1' = c1 - (s/a) d は、面積が同じで s の符号だけが逆
    other = RM.cfrom(RM.cvec(c1) - (s / a) * d)
    p_o = area(other) - A0
    s_o = float(RM.gradA(other) @ d)
    ok("c1'：A(c1') = A(c1)", abs(p_o - p) <= D_LINE * A0, dict(rel=abs(p_o - p) / A0))
    ok("c1'：s' = -s", abs(s_o + s) <= D_LINE * abs(s), dict(rel=abs(s_o + s) / abs(s)))

    def go(tag, name, M, steps, head_kw=None, end="done", junk=False, nohead=False):
        d_ = f"{out}/{tag}/{name}"
        table = tM if name in H.M4_RUNS else tS
        head = None if nohead else make_head(name, M, table, head_kw or {})
        write_run(d_, head, c0, steps, end, junk)
        return H.read_run(RM, curve, d_, name, table, M)

    good = [(c0, c1, area(c1), 1), (c1, c2, area(c2), 2)]
    whys = lambda r: [r["steps"][k][0] for k in sorted(r["steps"])]
    near = lambda x, y: abs(x - y) <= D_LINE * max(abs(y), 1e-300)

    r = go("yomu", "S0_l_24_1", 2, good)
    v2 = r["steps"][2][1]
    ok("読む所：2 歩とも読め、終わりは done", whys(r) == [None, None] and r["end"] == "done")
    ok("読む所：歩 2 の alpha0 は前の歩の c1 から", v2 is not None and near(v2["alpha0"], float(RM.gradA(c1) @ RM.space(c1)["d"])))
    r = go("yomu_m4", "MA_l_24_1", 2, good)
    ok("読む所：M4 の頭（256 点・hyou.M4）が通る", whys(r) == [None, None])
    r = go("yomu_other", "S0_l_24_1", 1, [(c0, other, area(other), 1)])
    u = r["steps"][1][1]
    ok("読む所：c1' を読むと s だけ逆（前の歩との取り違えが無い）",
       u is not None and near(u["s"], -s) and near(u["alpha0"], al) and near(u["a"], a), u)

    # 版の照らし：落ちる走りは、npz を 1 つも開かない
    opened, real = [], H.loadz
    H.loadz = lambda path, key: (opened.append(key), real(path, key))[1]
    bad_sha = dict(tS[0], **{"stop.py": "0" * 64})
    no_stop = {k: v for k, v in tS[0].items() if k != "stop.py"}
    bad = [("sha", {"sha256": bad_sha}), ("nostop", {"sha256": no_stop}), ("ten", {"ten": 256}),
           ("name", {"name": "S0_h_24_1"}), ("hyou", {"hyou": "0" * 64}), ("M", {"M": 2}), ("N", {"N": 36}),
           ("kn", {"kn": False}), ("kazu", {"kazu": {}})]
    for tag, kw in bad:
        r = go("han_" + tag, "S0_l_24_1", 1, [good[0]], head_kw=kw, junk=True)
        ok("版：" + tag, whys(r) == ["版"] and r["end"] is None)
    r = go("han_nohead", "S0_l_24_1", 1, [good[0]], nohead=True, junk=True)
    ok("版：頭が無い", whys(r) == ["版"])
    r = go("han_m4_64", "MA_l_24_1", 1, [good[0]], head_kw={"ten": 64}, junk=True)
    ok("版：M4 の名で 64 点の頭", whys(r) == ["版"])
    ok("版で落ちた走りは npz を開かない", not opened, dict(opened=len(opened)))
    r = go("keys", "S0_l_24_1", 2, good)
    ok("開く欄は c1 と cm だけ", set(opened) == {"c1", "cm"}, sorted(set(opened)))
    H.loadz = real

    r = go("tochuu", "S0_l_24_1", 2, [good[0]], end="paused")
    ok("途中の走り：歩 2 は「走りが途中」", whys(r) == [None, "走りが途中"] and r["end"] == "paused")
    r = go("kake", "S0_l_24_1", 1, [(None, c1, area(c1), 1)])
    ok("欄が無い：欠け", whys(r) == ["欠け"])
    r = go("hiyuugen", "S0_l_24_1", 1, [(c0 * np.nan, c1, area(c1), 1)])
    ok("有限でない cm：有限でない", whys(r) == ["有限でない"])

    # 判じは未固定：呼ぶと止まる
    try:
        H.judge({})
        stopped = False
    except NotImplementedError:
        stopped = True
    ok("judge は未実装で、呼ぶと止まる", stopped and H.JUDGE_FIXED is False)

    # 1 歩の時間（読む所から。判じの時間は含まない。1 本の 320 歩と 12 本ぶんは掛け算の目安）
    d_ = f"{out}/yomu/S0_l_24_1"
    n = 10
    w0, t0 = time.perf_counter(), time.process_time()
    for i in range(n):
        H.read_step(RM, curve, d_, 1 + i % 2, A0)
    wall, cpu = (time.perf_counter() - w0) / n, (time.process_time() - t0) / n
    timing = dict(step_wall_s=wall, step_cpu_s=cpu, all_steps=len(H.RUNS) * H.M_STEPS,
                  all_cpu_core_h=cpu * len(H.RUNS) * H.M_STEPS / 3600)

    for r_ in res:
        print("ok " if r_["ok"] else "NG ", r_["control"])
    passed = all(r_["ok"] for r_ in res)
    print("controls:", sum(r_["ok"] for r_ in res), "of", len(res))
    print("timing:", json.dumps(timing))
    sha = lambda f: __import__("hashlib").sha256(open(f, "rb").read()).hexdigest()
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
