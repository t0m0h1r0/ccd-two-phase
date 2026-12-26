"""実の値の側の道具の行（kink2_real.py）。厳密解を当てはめた場（作り物の状態のファイル）を、main の書く側の関数（RM.space・G.Pts・G.solve＝ta_run.py の 23 行と同じ作り方）で作る。
使い方：PYSH=<入口> PYTHONPATH=<scipy を持つ場所> <入口> tools_real.py all   （N = 24・36・48 を 1 つずつ別の処理で流して、まとめて合否）
        <入口> tools_real.py one N   （1 つの N の値を JSON で出す）
実の走りの置き場は読まない。"""
import os, sys, json, math, subprocess, tempfile, shutil, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)


def chunks(n, m=12000):
    for a in range(0, n, m): yield slice(a, min(a + m, n))


def one(N):
    import kink2_real as K, exact_kink as E, read_kink2 as R
    X = K.Ctx(N); RM, G = X.RM, X.G; X.t4.R0 = E.R; NC = X.NC; c0 = np.asarray(RM.make_c(NC, (E.X0 - .5) * N, N)); P = X.space(c0); S, Z = P["S"], P["Z"]; out = dict(N=N)
    q = G.Pts(c0, [(0, 0)]); B = q.B(S, (0, 0)); tg = {p: np.concatenate(E.uref(q.p[p][0], q.p[p][1])) for p in q.p}
    y, _ = G.solve(Z.T @ q.gram(B).toarray() @ Z, Z, lambda y: q.load(B, {p: tg[p] - B[p] @ y for p in B}), np.zeros(S.ndof), 5); del q, B
    # 勾配の誤差（Q1 の被積分の形：w·Σ(∇y − ∇u)²。走りの grad_L・grad_H と同じ形を、自分の厳密解で）
    ge = {}
    for p in "LH":
        x, z, w = S.pts[p][:3]; tot = 0.
        for sl in chunks(len(x)):
            _, _, *d, cols = S.evalv(p, x[sl], z[sl], grads=True); qq = y[cols]; e = E.grad(p, x[sl], z[sl]); tot += float(w[sl] @ sum(((d[i] * qq).sum(1) - e[i]) ** 2 for i in range(4)))
        ge[p] = tot
    out["gerr"] = ge
    # (a) 同じ場の差は 0。(b) 係数を (1+ε) 倍：差 = ε‖場‖（その状態の速度を evalv で直に組んだ物で、桁の限り一致）。厳密解との比べは補間の次数の分だけ
    eps = 1e-3; Sr = S; res = {}
    for p in "LH":
        x, z, w = Sr.pts[p][:3]; uu, vv, cols = Sr.evalv(p, x, z); un = (uu * y[cols]).sum(1); vn = (vv * y[cols]).sum(1); res[p] = (float(np.sqrt(w @ (un ** 2 + vn ** 2))), float(np.sqrt(w @ (E.uref(x, z)[0] ** 2 + E.uref(x, z)[1] ** 2))))
    d0 = K.vel_diff(X, c0, y, c0, y, c0); d1 = K.vel_diff(X, c0, y, c0, (1 + eps) * y, c0)
    out["vel_same"] = d0; out["vel_scaled"] = dict(got=[d1[0], d1[1]], want_state=[eps * res["L"][0], eps * res["H"][0]], want_exact=[eps * res["L"][1], eps * res["H"][1]], badw=d1[2])
    # 界面の欄：同じ曲線は 0。円（半径 R(1+ε) と R）の答えの分かる差
    out["dsnu_same"] = K.dsnu(X, c0, c0); X.t4.R0 = E.R * 1.01; ca = np.asarray(RM.make_c(NC, (E.X0 - .5) * N, N)); X.t4.R0 = E.R
    out["dsnu_concentric"] = K.dsnu(X, ca, c0)          # 同心の円（半径比 1.01）：ν は一定 → 0
    from curve import phihat; th = 2 * math.pi / NC; jj = np.arange(NC); pm = lambda m: phihat(m * th)[0].real; kk, ee = 3, 5e-4
    ch = E.X0[0] + 1j * E.X0[1] + E.R * np.exp(1j * th * jj) / pm(1) + ee / 2 * (np.exp(1j * (kk + 1) * th * jj) / pm(kk + 1) + np.exp(1j * (1 - kk) * th * jj) / pm(1 - kk))
    out["dsnu_cos"] = dict(got=K.dsnu(X, c0, ch), want=math.sqrt(K.GAMMA) * ee * kk * math.sqrt(math.pi / E.R))        # R + ε cos kθ（対 R）
    # Q2：n・t の向き。厳密な勾配を曲線の点に置いた時の r（J_t = 0 が丸めで出る）、μ を入れ替えると O(1)。当てはめた場の Q2
    n = 1024; s = np.arange(n) * NC / n; z1 = X.evalz(c0, s, 1); sp = np.abs(z1); t = z1 / sp; nn = -1j * t; zc = X.evalz(c0, s); wq = sp * NC / n; Dn = {}
    for p in "LH": Dn[p] = K.traction(*E.grad(p, zc.real, zc.imag), t, nn)
    rex = lambda mL, mH: float(np.sqrt(wq @ (mL * Dn["L"] - mH * Dn["H"]) ** 2))
    out["r_exact_grad"] = dict(tangent=rex(E.MU_L, E.MU_H), swap_mu=rex(E.MU_H, E.MU_L), scale=E.MU_L * float(np.sqrt(wq @ Dn["L"] ** 2)))
    for var in ("tangent", "normal", "swap_mu"): r, w = K.stress_jump(X, c0, y, variant=var); out["Q2_" + var] = float(np.sqrt(w @ r ** 2)) / K.MU_H
    # 道具としての経路：置き場（M = 3 歩、3 つとも同じ状態）から CrestBackend で
    tmp = tempfile.mkdtemp(prefix="k2real_", dir=os.environ.get("K2TMP", HERE)); dirs = {}
    for nm, f in (("a", 1.), ("b", 1 + eps)):
        d = os.path.join(tmp, nm); os.makedirs(d)
        with open(d + "/log", "w") as fh: fh.write(json.dumps(dict(head=dict(N=N, M=3))) + "\n")
        for k in (1, 2, 3):
            np.savez("%s/s_%03d.npz" % (d, k), c1=c0, y1=f * y); np.savez("%s/st_%03d.npz" % (d, k), cm=c0, ym=f * y, t=0.)
        dirs[nm] = d
    bk = K.CrestBackend(X, R.read_log); da = bk.diff9(dirs["a"], dirs["a"], dirs["a"]); db = bk.diff9(dirs["a"], dirs["b"], dirs["a"])
    out["backend_same"] = max(abs(v) for v in da.values()); out["backend_scaled"] = {k: db[k] for k in db}; out["identical"] = (bk.identical(dirs["a"], dirs["a"]), bk.identical(dirs["a"], dirs["b"]))
    out["q2_of"] = K.q2_of(X, dirs["a"], 3, .025); shutil.rmtree(tmp, ignore_errors=True); out["eps"] = eps
    return out


def e2e(p=2.):
    """読む命令の全体（本物の差・門・読み）を、作り物の置き場（N = 24。M = 12・24・48・96・DEEP の 48）で通す。差は M^-2 で減る形に作る：答え「時間 2 次と合う」。"""
    import kink2_real as K, exact_kink as E
    N = 24; X = K.Ctx(N); RM, G = X.RM, X.G; NC = X.NC; tmp = tempfile.mkdtemp(prefix="k2e2e_", dir=os.environ.get("K2TMP", HERE)); runs = {}
    def curve(M): return np.asarray(RM.make_c(NC, (E.X0 - .5) * N, N, ax=1 + 5e-4 * M ** -p))      # 楕円（ν は一定でない）。差は M^-p
    c0 = curve(10 ** 9); P = X.space(c0); S, Z = P["S"], P["Z"]; q = G.Pts(c0, [(0, 0)]); B = q.B(S, (0, 0)); tg = {p: np.concatenate(E.uref(q.p[p][0], q.p[p][1])) for p in q.p}
    y, _ = G.solve(Z.T @ q.gram(B).toarray() @ Z, Z, lambda y: q.load(B, {p: tg[p] - B[p] @ y for p in B}), np.zeros(S.ndof), 5)
    for nm, M, f, cM in (("m12", 12, 5. * 12 ** -p, 12), ("m24", 24, 5. * 24 ** -p, 24), ("m48", 48, 5. * 48 ** -p, 48), ("m96", 96, 5. * 96 ** -p, 96), ("deep48", 48, 5. * 48 ** -p + 1e-12, 48)):
        d = os.path.join(tmp, nm); os.makedirs(d); runs[nm] = d; tau = .075 / M
        L = [dict(head=dict(N=N, Nc=NC, M=M, r=1000., mmu=100., NTH=256 * NC, T=.075, tau=tau, stop="tau_h4")), dict(rec=dict(k=0))]
        for k in range(1, M + 1): L.append(dict(rec=dict(k=k, grad_L=1e-6, grad_H=2e-6, ratio=[2.5, 2.9], W_kappa=.3, bad_w=0, stop={"curve": 1e-9}, stop_lines={"curve": 1e-8}))); np.savez("%s/s_%03d.npz" % (d, k), c1=curve(cM), y1=(1 + f) * y); np.savez("%s/st_%03d.npz" % (d, k), cm=curve(cM), ym=(1 + f) * y, t=0.)
        L.append(dict(done=True))
        with open(d + "/log", "w") as fh: [fh.write(json.dumps(x) + "\n") for x in L]
        with open(d + "/gate.jsonl", "w") as fh: [fh.write(json.dumps(dict(k=k, grad=.1, grad_y0=.1, eta=0., m=0., qend=0., kappa=[0., 0.], s=1e-12 / M, st=0., area=0., omega=[0., 0.], gap=[0., 0.])) + "\n") for k in range(1, M + 1)]
    return tmp, runs


def s000(N, path):
    """実の走りの始めの状態 s_000（始めの当てはめだけ。ほかのファイルは開かない）：空間の大きさ（PAD = 1）と始めの当てはめの誤差。"""
    import kink2_real as K, exact_kink as E
    X = K.Ctx(N); a = np.load(path); c, y = a["c1"], a["y1"]; S = X.space(c)["S"]; o = dict(ndof=int(S.ndof), ny=int(len(y)), pad=int(X.RM.R.Space.PAD) if hasattr(X.RM, "R") else None)
    for p in "LH":
        x, z, w = S.pts[p][:3]; u, v, _ = X.T3.vel(S, p, y, x, z); eu, ev = E.vel(p, x, z); o["rel_" + p] = float(np.sqrt(w @ ((u - eu) ** 2 + (v - ev) ** 2) / (w @ (eu ** 2 + ev ** 2))))
    return o


def slope(e, N):
    return [math.log(e[i] / e[i + 1]) / math.log(N[i + 1] / N[i]) for i in range(len(N) - 1)]


def main():
    if sys.argv[1] == "e2e":
        tmp, runs = e2e(float(sys.argv[2]) if len(sys.argv) > 2 else 2.); print(json.dumps(runs)); return
    if sys.argv[1] == "s000": print(json.dumps(s000(int(sys.argv[2]), sys.argv[3]))); return
    if sys.argv[1] == "one": print(json.dumps(one(int(sys.argv[2])), default=float)); return
    py = os.environ["PYSH"]; Ns = (24, 36, 48); V = {}
    for n in Ns: p = subprocess.run([py, os.path.abspath(__file__), "one", str(n)], capture_output=True, text=True, timeout=900); assert p.returncode == 0, p.stderr[-800:]; V[n] = json.loads(p.stdout.strip().splitlines()[-1])
    res = []
    def row(name, ok, info=""): res.append(bool(ok)); print(("OK   " if ok else "NG   ") + name + " : " + str(info))
    for n in Ns:
        v = V[n]; sc = v["vel_scaled"]
        row("N=%d 同じ場の速度の差は 0・係数の外の重み 0" % n, v["vel_same"] == [0., 0., 0.] or (abs(v["vel_same"][0]) < 1e-14 and abs(v["vel_same"][1]) < 1e-14 and v["vel_same"][2] == 0), v["vel_same"])
        row("N=%d (1+ε) 倍の差 = ε‖場‖（状態の速度で、相対 1e-9）" % n, all(abs(g / w - 1) < 1e-9 for g, w in zip(sc["got"], sc["want_state"])), (sc["got"], sc["want_state"]))
        row("N=%d (1+ε) 倍の差と厳密解の ε‖u‖ の比（補間の分、相対 3e-2 の内）" % n, all(abs(g / w - 1) < 3e-2 for g, w in zip(sc["got"], sc["want_exact"])), (sc["got"], sc["want_exact"]))
        row("N=%d 同じ曲線の界面の差は 0" % n, v["dsnu_same"] < 1e-8, v["dsnu_same"])
        row("N=%d 同心の円（半径比 1.01）の界面の欄 = 0" % n, v["dsnu_concentric"] < 1e-7, v["dsnu_concentric"])
        c = v["dsnu_cos"]; row("N=%d R + ε cos kθ（k=3, ε=5e-4）の界面の欄 = √γ ε k (π/R)^(1/2)（相対 2e-2）" % n, abs(c["got"] / c["want"] - 1) < 2e-2, c)
        r = v["r_exact_grad"]; row("N=%d 向き：厳密な勾配では r が丸め（接線応力が連続）、μ を入れ替えると O(1)" % n, r["tangent"] < 1e-9 * max(r["scale"], 1e-300) * 1e3 and r["swap_mu"] > 1e-2 * r["scale"], r)
        row("N=%d CrestBackend：同じ → 全 9 欄 0、(1+ε) 倍 → 速度の欄 ε 倍・界面 0、ビット比べ（同じ True・違う False）" % n,
            v["backend_same"] < 1e-12 and v["backend_scaled"]["I_T"] < 1e-12 and v["backend_scaled"]["L_T"] > 0 and all(abs(v["backend_scaled"][k] / sc["got"][i % 2] - 1) < 1e-9 for i, k in enumerate(("L_T/3", "H_T/3"))) and v["identical"] == [True, False], (v["backend_same"], v["identical"]))
        row("N=%d q2_of（3 歩とも同じ状態）= Q2 の単独の値" % n, abs(v["q2_of"] / v["Q2_tangent"] - 1) < 1e-12, (v["q2_of"], v["Q2_tangent"]))
    for pw, want in ((2., "時間 2 次と合う"), (1., "合わない（欄")):
        p = subprocess.run([py, os.path.abspath(__file__), "e2e", str(pw)], capture_output=True, text=True, timeout=300); assert p.returncode == 0, p.stderr[-500:]; runs = json.loads(p.stdout.strip().splitlines()[-1]); base = os.path.dirname(runs["m12"])
        cl = lambda *a: subprocess.run([py, os.path.join(HERE, "read_kink2.py"), *a], capture_output=True, text=True, timeout=300)
        c = cl("time", "--open", "--backend", "crest", "--same-answer-256", "8099999999", *sum([["--run", "%s=%s" % kv] for kv in runs.items()], []))
        row("読む命令（本物の差・門・読み）p=%g の作り物の置き場 → %s" % (pw, want), want in c.stdout, c.stdout.splitlines()[1] if len(c.stdout.splitlines()) > 1 else c.stderr[-300:])
        if pw == 2.:
            c = cl("g5q", "--open", "--backend", "crest", "--same-answer-256", "8099999999", "--run", "g24=" + runs["m24"]); o = json.loads(c.stdout.strip().splitlines()[-2]) if c.returncode == 0 else {}
            row("g5q（本物）：Q1 = sqrt(T·grad)、門が通る、Q2 が有限", bool(o) and o["gate"] is True and abs(o["Q1L"] - math.sqrt(.075 * 1e-6)) < 1e-12 and abs(o["Q1H"] - math.sqrt(.075 * 2e-6)) < 1e-12 and math.isfinite(o["Q2"]), c.stderr[-300:] if not o else (o["gate"], o["Q1L"], o["Q2"]))
        shutil.rmtree(base, ignore_errors=True)
    sp_ = os.environ.get("K2_S000")        # 例：N = 24 の実の走りの s_000.npz
    if sp_:
        p = subprocess.run([py, os.path.abspath(__file__), "s000", "24", sp_], capture_output=True, text=True, timeout=300); o = json.loads(p.stdout.strip().splitlines()[-1]) if p.returncode == 0 else {}
        row("実の s_000（N=24）：y の長さ = 空間の自由度（PAD = 1）、始めの当てはめの相対誤差が小さい（< 5e-2。値は始めの当てはめだけ）", bool(o) and o["ndof"] == o["ny"] and o["rel_L"] < 5e-2 and o["rel_H"] < 5e-2, o or p.stderr[-300:])
    Q2 = [V[n]["Q2_tangent"] for n in Ns]; Q1L = [math.sqrt(V[n]["gerr"]["L"]) for n in Ns]; Q1H = [math.sqrt(V[n]["gerr"]["H"]) for n in Ns]
    row("Q2（当てはめた場）が格子で減る：傾き 24→36・36→48（記録の値）", all(s > 0 for s in slope(Q2, Ns)), [round(x, 3) for x in slope(Q2, Ns)])
    row("Q1 の軽・重（当てはめた場）が格子で減る：傾き", all(s > 0 for s in slope(Q1L, Ns) + slope(Q1H, Ns)), [[round(x, 3) for x in slope(e, Ns)] for e in (Q1L, Q1H)])
    row("向き：当てはめた場で、n・t を取り違えない（接線 Q2 が μ 入れ替えより小さい：N=48）", V[48]["Q2_tangent"] < V[48]["Q2_swap_mu"], (V[48]["Q2_tangent"], V[48]["Q2_swap_mu"]))
    print("記録（当てはめた場）：Q2 =", Q2, "Q1L =", Q1L, "Q1H =", Q1H)
    print("行の数 %d、合う %d、外れ %d" % (len(res), sum(res), len(res) - sum(res))); sys.exit(0 if all(res) else 1)


if __name__ == "__main__":
    main()
