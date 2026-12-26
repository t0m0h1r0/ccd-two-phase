"""実の側の道具の行（厳密解を当てはめた場）。py_sp.sh で流す（scipy が要る）。実の走りの置き場は開かない。
  tools_real.py A          曲線・解析の行（空間を作らない。1 分の内）
  tools_real.py G N        格子 N で時刻 T/3 の厳密解を当てはめ、Q1 の元・Q2 を出す（JSON 1 行。N=24 で約 1 分、36・48 は長い：台帳）
  tools_real.py E DIR      格子 24：作り物の走りの置き場 DIR（s_NNN.npz・log・gate.jsonl）を、当てはめた場で作り、台本の --open の経路（9 欄の差）を流す
"""
import sys, os, json, math, shutil
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import real_kink1 as K


def A():
    rows = []; chk = lambda n, ok, info="": rows.append((n, bool(ok), info))
    x = np.linspace(0, 1, 9); chk("段 S：両端 0 と 1、中点 1/2", abs(K.smooth(np.array([0.]))[0]) == 0 and abs(K.smooth(np.array([1.]))[0] - 1) < 1e-14 and abs(K.smooth(np.array([.5]))[0] - .5) < 1e-14)
    h = 1e-3; d = lambda f, x0, k: np.polyval(np.polyfit(np.linspace(-1, 1, 15) * h + x0, f(np.linspace(-1, 1, 15) * h + x0), 14), x0)
    chk("段 S の微分は S' = (13!/(6!)²)(x(1-x))⁶ と合う", abs((K.smooth(np.array([.5 + 1e-6])) - K.smooth(np.array([.5 - 1e-6])))[0] / 2e-6 - K.dsmooth(np.array([.5]))[0]) < 1e-6)
    chk("S の 1〜6 階の微分が端で 0：S'(x)/x⁶ が有限（x→0）", abs(K.dsmooth(np.array([1e-3]))[0] / 1e-18 - math.factorial(13) / math.factorial(6) ** 2) < 1e-2 * math.factorial(13) / math.factorial(6) ** 2)
    chk("速度は界面で連続（g_L R = g_H R）", abs(K.gfun("L", K.RAD, 0.)[0] - K.gfun("H", K.RAD, 0.)[0]) < 1e-12 and abs(K.gfun("L", K.RAD, 0.)[0] - K.OMEGA) < 1e-12)
    chk("跳び a ≈ -7.9", abs(K.jump_a() - (-7.92)) < .02, f"a={K.jump_a():.4f}")
    # 勾配の解析の式を差分と照らす
    for ph in "LH":
        x0, z0, t = np.array([.62]), np.array([.55]), .02; e = 1e-6; g = K.exact_grad(ph, x0, z0, t)
        fd = ((K.exact_u(ph, x0 + e, z0, t)[0] - K.exact_u(ph, x0 - e, z0, t)[0]) / (2 * e), (K.exact_u(ph, x0, z0 + e, t)[0] - K.exact_u(ph, x0, z0 - e, t)[0]) / (2 * e), (K.exact_u(ph, x0 + e, z0, t)[1] - K.exact_u(ph, x0 - e, z0, t)[1]) / (2 * e), (K.exact_u(ph, x0, z0 + e, t)[1] - K.exact_u(ph, x0, z0 - e, t)[1]) / (2 * e))
        chk(f"{ph} の勾配の式が差分と合う", max(abs(a[0] - b[0]) for a, b in zip(g, fd)) < 1e-5, f"{max(abs(a[0] - b[0]) for a, b in zip(g, fd)):.2e}")
    chk("発散 0（ux + vy = 0）", all(abs(sum(K.exact_grad(ph, np.array([.6]), np.array([.7]), 0.)[i][0] for i in (0, 3))) < 1e-13 for ph in "LH"))
    # 界面の接線応力の連続：解析の勾配で、半径 R の円の上。n・t の向きの確かめ（符号を逆にすると r が 0 でなくなる）
    t = .02; n = 1024; th = np.arange(n) * 2 * math.pi / n; cc = K.centre(t); xx, zz = cc[0] + K.RAD * np.cos(th), cc[1] + K.RAD * np.sin(th); tt = np.c_[-np.sin(th), np.cos(th)]; nn = np.c_[np.cos(th), np.sin(th)]
    def tau(ph):
        ux, uy, vx, vy = K.exact_grad(ph, xx, zz, t); sxx, sxy, syy = 2 * ux, uy + vx, 2 * vy
        return tt[:, 0] * (sxx * nn[:, 0] + sxy * nn[:, 1]) + tt[:, 1] * (sxy * nn[:, 0] + syy * nn[:, 1])
    rm = K.MU["L"] * tau("L") - K.MU["H"] * tau("H"); rp = K.MU["L"] * tau("L") + K.MU["H"] * tau("H")
    chk("J_t = 0：μ_L τ_L - μ_H τ_H が丸めで 0（τ は t·(∇u + ∇uᵀ)n）", np.abs(rm).max() < 1e-12 * np.abs(rp).max(), f"差 {np.abs(rm).max():.2e}、和（取り違えの形）{np.abs(rp).max():.2e}")
    chk("符号を取り違えた形（μ_L τ_L + μ_H τ_H）は 0 にならない", np.abs(rp).max() > 1e-3)
    chk("n・t の向きを両方逆にしても r は同じ（双線形）", np.abs((K.MU["L"] * tau("L") - K.MU["H"] * tau("H"))).max() == np.abs(rm).max())
    # 曲線の欄：同心の円
    L = K.lib(24); t4 = L["t4"]; eps = .05; cs = {}
    for name, rad in (("a", K.RAD), ("b", K.RAD * (1 + eps))):
        t4.R0 = rad; cs[name] = np.asarray(t4.make_c(L["NC"], tuple((K.centre(0.) - .5) * 24), 24))
    t4.R0 = K.RAD
    from curve import evalz
    chk("曲線 c は半径 R の円（媒介の 1024 点の半径の幅）", np.ptp(np.abs(evalz(cs["a"], np.arange(1024) * L["NC"] / 1024) - complex(*K.centre(0.)))) < 1e-6 * K.RAD, f"{np.ptp(np.abs(evalz(cs['a'], np.arange(1024) * L['NC'] / 1024) - complex(*K.centre(0.)))):.1e}")
    chk("同じ曲線の界面の差が 0", K.dsnu_diff(cs["a"], cs["a"]) < 1e-12)
    chk("同心の円の界面の差が 0（半径の比 1.05。単位法線の向きの差の微分なら 0 でない）", K.dsnu_diff(cs["a"], cs["b"]) < 1e-6, f"{K.dsnu_diff(cs['a'], cs['b']):.2e}")
    for kk, eps in ((2, 1e-4), (3, 1e-4)):
        Nc = 64; ca = K.wavy_curve(Nc, K.RAD, 0., 1); cb = K.wavy_curve(Nc, K.RAD, eps, kk); want = math.sqrt(K.GAM) * eps * kk * math.sqrt(math.pi / K.RAD); got = K.dsnu_diff(ca, cb)
        chk(f"R + ε cos kθ（k={kk}）と円の差が √γ ε k (π/R)^(1/2)（ε の 1 次）", abs(got / want - 1) < 3e-3, f"得 {got:.6e} 答 {want:.6e}")
        got2 = K.dsnu_diff(ca, K.wavy_curve(Nc, K.RAD, 2 * eps, kk)); chk(f"  ε を 2 倍で 2 倍（k={kk}）", abs(got2 / got - 2) < 3e-3, f"{got2 / got:.5f}")
    q2, r = K.q2_resid(cs["a"], lambda ph, x, z: K.exact_grad(ph, x, z, 0.))
    chk("q2_resid：厳密な勾配で、曲線 c の上の r が小さい（曲線の近似の分だけ）", q2 < 1e-3 * K.MU["H"] * abs(K.jump_a()), f"{q2:.2e}")
    bad = 0
    for n_, ok, info in rows: print(("合 " if ok else "外 ") + n_ + (f"  [{info}]" if info else "")); bad += not ok
    print(f"A 行：{len(rows) - bad}/{len(rows)} が書いた答えと合う"); return bad


def G(N):
    c, P, y = K.fit_exact(N, K.TEND / 3); S = P["S"]; Lb = K.lib(N); q = Lb["G"].Pts(c, [(0, 0)]); verr = {}
    for ph in "LH":
        x, z, w = q.p[ph]; u, v, _ = K.vel_at(S, ph, y, x, z); a, b = K.exact_u(ph, x, z, K.TEND / 3); verr[ph] = float(np.sqrt(w @ ((u - a) ** 2 + (v - b) ** 2)))
    q1 = {p: math.sqrt(K.gradm(S, y, K.TEND / 3, p)) for p in "LH"}
    q2 = K.q2_of_state(N, c, y)
    # 重い相の外側の帯 r ≥ R₂ と内側 r < R₂ の分け（記録）
    print(json.dumps(dict(N=N, Q1L=q1["L"], Q1H=q1["H"], Q2raw=q2, Q2=q2 / K.MU["H"], verrL=verr["L"], verrH=verr["H"], ndof=int(S.ndof))))


def E(D):
    """作り物の走りの置き場：格子 24、M = 3 と 6（T/3・2T/3・T = 歩 1,2,3 と 2,4,6）、ref も M = 6。全部が時刻の厳密解の当てはめ。"""
    import read_kink1 as RK
    N = 24; K.lib(N); runs = {3: "a3", 6: "a6"}; fit = {}
    for j, t in enumerate((1, 2, 3), 1): fit[j] = K.fit_exact(N, K.TEND * j / 3)
    for M, name in runs.items():
        d = os.path.join(D, name); RK.mklog(d, N, M, 128, r=1000.)
        for k in range(1, M + 1):
            j = k * 3 // M if (k * 3) % M == 0 else None
            if j: np.savez(os.path.join(d, "s_%03d.npz" % k), c1=fit[j][0], y1=fit[j][2])
    B = RK.RealBackend()
    d0 = B.cols(os.path.join(D, "a3"), os.path.join(D, "a6"), os.path.join(D, "a6"))
    print("同じ厳密解の当てはめ同士の 9 欄の差：", {"/".join(k): v for k, v in d0.items()})
    # わざとずらす：b の y を (1+ε) 倍
    eps = .01; db = os.path.join(D, "b6"); RK.mklog(db, N, 6, 128, r=1000.)
    for k in (2, 4, 6):
        j = k // 2; np.savez(os.path.join(db, "s_%03d.npz" % k), c1=fit[j][0], y1=fit[j][2] * (1 + eps))
    d1 = B.cols(os.path.join(D, "a6"), db, os.path.join(D, "a6"))
    # 答え：eps ‖u‖（相ごと、ref の求積の点の上の独立な計算：当てはめた場の速度を点で読み直す）
    ok = True
    for j, T in enumerate(RK.TIMES, 1):
        c, P, y = fit[j]; S = P["S"]
        for ph in "LH":
            x, z, w = S.pts[ph]; u, v, _ = K.vel_at(S, ph, y, x, z); want = eps * math.sqrt(w @ (u * u + v * v)); got = d1[(T, ph)]
            ok &= abs(got / want - 1) < 1e-9
    print("ずらした場（y を 1+ε 倍）：速度の欄の差が ε‖u‖ と合う（独立の再計算）：", "合" if ok else "外", "；界面の欄（曲線は同じ）：", max(d1[(T, "I")] for T in RK.TIMES))
    # Q1・Q2 の経路（RealBackend.q）：M = 2 の置き場、段の状態 = T/3 の当てはめ、記録の grad_L・grad_H = 厳密解で組んだ gradm
    c, P, y = fit[1]; S = P["S"]; gl, gh = K.gradm(S, y, K.TEND / 3, "L"), K.gradm(S, y, K.TEND / 3, "H"); dq = os.path.join(D, "q24"); RK.mklog(dq, N, 2, 128, r=1000., extra=dict(grad_L=gl, grad_H=gh))
    for k in (1, 2): np.savez(os.path.join(dq, "st_%03d.npz" % k), cm=c, ym=y)
    q = B.q_here(dq); want = dict(Q1L=math.sqrt(K.TEND * gl), Q1H=math.sqrt(K.TEND * gh), Q2=K.q2_of_state(N, c, y) / K.MU["H"])
    okq = all(abs(q[k] / want[k] - 1) < 1e-12 for k in want); print("Q1・Q2 の経路（記録の grad・段の状態）：", "合" if okq else "外", {k: f"{q[k]:.4e}" for k in q})
    return 0 if ok and okq and max(abs(v) for v in d0.values()) < 1e-10 else 1


def S(files):
    """格子 24・36・48 の G の出力（JSON 1 行ずつ）から、Q1・Q2 が補間の次数で減る事の行。"""
    rows = [json.loads(open(f).read().strip().splitlines()[-1]) for f in files]; ok = True
    for name in ("Q1L", "Q1H", "Q2", "verrL", "verrH"):
        sl = [math.log(rows[i][name] / rows[i + 1][name]) / math.log(rows[i + 1]["N"] / rows[i]["N"]) for i in range(2)]
        good = all(x >= 3. for x in sl); ok &= good; print(("合 " if good else "外 ") + f"{name}: 傾き 24→36 {sl[0]:.2f}、36→48 {sl[1]:.2f}（補間の次数で減る：3 以上と置いた。線の 1.8 より厳しい）")
    return 0 if ok else 1


def P0(d):
    """実の走りの始めの状態 s_000.npz だけを読む（ほかの状態・結果の値は開かない）：始めの当てはめの誤差が小さい事、y の長さが走りの空間と同じ事。"""
    z = np.load(os.path.join(d, "s_000.npz")); c, y = z["c1"], z["y1"]; N = 2 * len(c) // 2 * 3 // 2 // 1 if False else int(round(len(c) * 3 / 2)); L = K.lib(N)
    P = L["RM"].space(c); S = P["S"]; q = L["G"].Pts(c, [(0, 0)]); out = dict(N=N, ndof=int(S.ndof), len_y=len(y), PAD=int(L["R"].Space.PAD))
    for ph in "LH":
        x, zz, w = q.p[ph]; u, v, _ = K.vel_at(S, ph, y, x, zz); a, b = K.exact_u(ph, x, zz, 0.)
        out["err_" + ph] = float(np.sqrt(w @ ((u - a) ** 2 + (v - b) ** 2))); out["size_" + ph] = float(np.sqrt(w @ (a * a + b * b)))
    print(json.dumps(out)); ok = out["ndof"] == out["len_y"] and all(out["err_" + p] < .1 * out["size_" + p] for p in "LH"); print("合" if ok else "外", "：実の s_000 を読み、空間の自由度が y の長さと同じで、始めの当てはめの誤差が場の大きさの 1/10 より小さい"); return 0 if ok else 1


if __name__ == "__main__":
    m = sys.argv[1]
    if m == "A": sys.exit(1 if A() else 0)
    if m == "G": G(int(sys.argv[2]))
    if m == "E": sys.exit(E(sys.argv[2]))
    if m == "P0": sys.exit(P0(sys.argv[2]))
    if m == "Q":
        import read_kink1 as RK; print(json.dumps(RK.RealBackend().q_here(sys.argv[2])))
    if m == "S": sys.exit(S(sys.argv[2:]))

