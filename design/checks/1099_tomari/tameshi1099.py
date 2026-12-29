"""#1099 の試し（作った状態だけ。走りの置き場・記録・状態は開かない）。tameshi1099.sh から流す。
tameshi1099.py OUT tameshi 名 [--kazu FILE]   紙 3.4 の作った状態での試し 5 つ（と、その対照）
tameshi1099.py OUT hakaru  名 [--kazu FILE]   再現の 1 歩・試験 1・試験 2（3 回）の秒とメモリ
状態：組の始めの曲線に、作った渦（走りの数ではない）の速度を入れ、s_002 の形で書く（歩の番号 3）。"""
import sys, os, json, time, resource; HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import numpy as np, tomari1099 as M
def tsukuru(Q, path):
    w = 2*np.pi; moto = Q.FIELD; Q.FIELD = lambda p, x, y: (.37*np.sin(w*x + 1.)*np.cos(w*y + .2), -.37*np.cos(w*x + 1.)*np.sin(w*y + .2)); P, y = Q.first(); Q.FIELD = moto
    np.savez(path, c1=P["c"], y1=y, cells=np.zeros(2, int))
def why_of(Q, stop, path):
    try: M.one_step(Q, stop, M.state(path), 2)
    except RuntimeError as e: return "RuntimeError: " + str(e)[:200]
    return None
def kiroku(log, name, why):
    with open(log, "w") as f: print(json.dumps(dict(head=dict(name=name, kn=True, sha256={}))), file=f); print(json.dumps(dict(died=3, why=why)), file=f)
BAD = []
def row(w, ok, o=None):
    BAD.extend([] if ok else [w]); print(("通る " if ok else "外れ ") + w + ("" if o is None else f" ：行 {o['row']}「{o['word']}」" + (f"（試験 2 へは行 {o['row_to_shiken2']}）" if "row_to_shiken2" in o else "")), flush=True)
def tameshi(Q, stop, d, name):
    import theta
    path, log = d + "/s_002.npz", d + "/log"; tsukuru(Q, path); line0, T3 = stop.line, Q.T3
    def run(tag):
        t = time.time(); o = M.judge(Q, stop, log, path); json.dump(o, open(f"{d}/{tag}.json", "w"), ensure_ascii=False, indent=1); print(f"  [{tag}] 経過 {time.time() - t:.0f} 秒 " + json.dumps({k: o.get(k) for k in ("v", "ell", "p", "bad", "gap0", "gap0_lim", "H", "G", "T", "D", "changed", "secs", "peak_GB")}, ensure_ascii=False), flush=True)
        for m, q in o.get("table", {}).items():
            a = q[o["p"] or "L"]; print(f"    m={m} 相 {o['p']} x6={a['x'][-1]:.4e} mu={a.get('mu', float('nan')):.4e} chi={a.get('chi', float('nan')):.4e} S6={a['S'][-1]:.4e} Q6={a['Q'][-1]:.4e}")
        return o
    # 対照と ①②：Theta の線だけを 1e-30 にして、止まる記録を作る（線を下げるのは、この試しの中だけ）
    stop.line = lambda k: 1e-30 if k == "theta" else line0(k); why = why_of(Q, stop, path); assert why and why.startswith(M.HEAD + "theta "); kiroku(log, name, why)
    o = run("taishou"); row("対照：そのままの記録は行 4・5 で止まらない", o["row"] not in (4, 5), o)
    v = why[len(M.HEAD):].split()[1]; kiroku(log, name, why.replace(v, ("2" if v[0] == "1" else "1") + v[1:], 1)); o = run("t1"); row("① 終わりの値を 1 桁替えた記録で行 4", o["row"] == 4, o)
    kiroku(log, name, why); sp = M.set_points; M.set_points = lambda *a: None; o = run("t2"); M.set_points = sp; row("② 点の数を替えない台本で行 5", o["row"] == 5 and any("配列の長さ" in b for b in o.get("bad", [])), o)
    stop.line = line0; ell = stop.line("theta")
    # ③④：c1 を外へ beta 押す。H0 は押す前の H（相 L、256 点）
    o1 = M.shiken1(Q, stop, M.state(path), 2); q = M.ryou(o1[256]["L"]["rec"])[0]; H0 = max(abs(q["mu"]), 7*q["chi"]); beta = max(4*ell, 100*H0); print(f"  押す前 H0 = {H0:.3e}、ell = {ell:.3e}、beta = {beta:.3e}", flush=True)
    moto = T3.fit_theta
    def push(Sm, ph, ym, c0, c1, tau, X, Z):
        t = np.roll(c1, -1) - np.roll(c1, 1); n = -1j*t/np.abs(t)
        if ((c1 - c1.mean())*np.conj(n)).real.sum() < 0: n = -n
        return moto(Sm, ph, ym, c0, c1 + beta*n, tau, X, Z)
    T3.fit_theta = push; why = why_of(Q, stop, path); assert why and why.startswith(M.HEAD + "theta "); kiroku(log, name, why)
    o = run("t3"); row("③ c1 を外へ押した状態で行 12 に入る", o.get("row_to_shiken2") == 12 or o["row"] == 12, o)
    fr = M.furu; M.furu = lambda c1, y1, seed: (c1, y1, 0); o = run("t4"); M.furu = fr; row("④ 係数を振らない台本で行 14", o["row"] == 14 and o.get("row_to_shiken2") is not None, o)
    T3.fit_theta = moto
    # ⑤：折れ 2 つ（二階の跳びが同じ、256 点の番号が奇数個離れ、次の標本まで .2）の隙間を、写しに直に入れる。写しは 1 次の形（平均と一番上の成分だけが残る）、地図は動かさない
    U = 1000*ell; M0 = 256*Q.NC; th = (np.array([0, M0//2 + 1]) - .2)/M0; K = U*M0**3/6; off, one = theta.offset, theta.one; n = [0]; keep = {}
    def offset(G, c):
        k = n[0] % 7; n[0] += 1; w = np.abs(G.d1); wb = w.sum()/G.n; sg = (-1.)**np.arange(G.n)
        if k == 0:
            t = np.arange(G.n)/G.n; f = 0*t
            for a in th: u = (t - a) % 1.; f -= K*((u - 1.5)*u + .5)*u
            e = f*wb/w; eb = (e*w).sum()/w.sum(); keep[0] = (eb, (sg*(e - eb)*w).sum()/G.n/wb); return e
        eb, ch = keep[0]; return eb - k*ch + sg*ch*wb/w
    theta.offset, theta.one = offset, lambda G, e, W, x: x
    why = why_of(Q, stop, path); assert why and why.startswith(M.HEAD + "theta "); kiroku(log, name, why); n[0] = 0; o = run("t5"); theta.offset, theta.one = off, one
    row("⑤ 折れ 2 つの隙間で行 11", o["row"] == 11, o)
    if "table" in o:
        for m in M.MS: a = o["table"][m][o["p"]]; print(f"    紙の単位 m={m} mu={a['mu']/U:+.5f} c_hat={a['c_hat'][0]/U:+.5f} S6={a['S'][-1]/U:.5f}")
    print("全部通った" if not BAD else "外れが在る")
def hakaru(Q, stop, d):
    path = d + "/s_002.npz"; tsukuru(Q, path); T3 = Q.T3; peak = lambda: resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/2**20
    def clock(w, f):
        a, b = time.perf_counter(), time.process_time(); r = f(); print(f"{w}: 経過 {time.perf_counter() - a:.1f} 秒、CPU {time.process_time() - b:.1f} 秒、ここまでの最大 {peak():.2f} GB", flush=True); return r
    print(f"NC={Q.NC} NTH={T3.NTH} 線 {stop.line('theta'):.3e}"); w = clock("再現の 1 歩", lambda: why_of(Q, stop, path)); print("  線に届かずに止まった" if w else "  歩は最後まで通った（止まらない）")
    o1 = clock("試験 1（256・512・1024 点、2 相）", lambda: M.shiken1(Q, stop, M.state(path), 2))
    for m in M.MS:
        for p in "LH": q = M.ryou(o1[m][p]["rec"])[0]; print(f"  m={m} {p} x6={q['x'][-1]:.3e} mu={q['mu']:.3e} chi={q['chi']:.3e} Q6={q['Q'][-1]:.3e}")
    r = clock("試験 2（256 点、3 回）", lambda: M.shiken2(Q, stop, path, 2, "L", 12, 1., o1[256]["L"]["rec"], M.ryou(o1[256]["L"]["rec"])[0]["mu"])); print("  値の替わった係数の数", r[3], "D", r[2])
if __name__ == "__main__":
    a = sys.argv[1:]; kazu = os.path.abspath(a[a.index("--kazu") + 1]) if "--kazu" in a else None; out, what, name = a[:3]; d = out.rstrip("/"); os.makedirs(d, exist_ok=True)
    M.limit_as(); Q, stop = M.load(name, kazu)
    tameshi(Q, stop, d, name) if what == "tameshi" else hakaru(Q, stop, d)
    sys.exit(bool(BAD))
