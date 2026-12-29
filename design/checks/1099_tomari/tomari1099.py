"""#1099：Theta の停止の線に届かずに止まった走り 1 本に、紙 design/checks/1091_kotae.md の 3 節（再現の 1 歩・試験 1・試験 2・表の行 1〜17）を当てる。tomari1099.sh から流す。
tomari1099.py OUT/名 記録(log) 状態(s_{n-1}.npz) [--kazu FILE]。KI = 走りの木（読むだけ）。名は走りの名（格子_位置まで）。OUT は走りの置き場の外。
crest/ と run980.py は替えず、読み込んだ後に外から包む。歩の順は run980.py の 56・60（at の形）・64・68・69 行のとおり。書くのは紙の「書いてよい欄」だけ（曲線・速度・エネルギー・運動量は書かない。例外は型の名だけ）。
【許し】本物の状態に当てるのは、止まりが出た後の P 統括の許しと、台帳が通った後だけ（紙 3.4）。この台本は許しを確かめない。"""
import sys, os, json, re, time, signal, hashlib, resource, platform, subprocess
import numpy as np
MS = (256, 512, 1024); SEEDS = (1, 2, 3); CPU1, CPU2 = .9*3600, .6*3600; GB = 6                    # 紙 3.4 の費用の上限（コア秒、GB）
HEAD = "RuntimeError: stop line not reached: "
class Cut(BaseException): pass                                                                  # 上限で切れた（歩の中の except Exception に取られない形）
def limit(kind, v):
    """soft の上限だけを v にする（呼ぶ側の hard より上げない）"""
    h = resource.getrlimit(kind)[1]; resource.setrlimit(kind, (v if h == resource.RLIM_INFINITY else min(v, h), h))
def limit_as(): limit(resource.RLIMIT_AS, GB*2**30)
def cpu_soft(v): limit(resource.RLIMIT_CPU, v)
class Owari(Exception): pass                                                                    # Theta の手前で取り終えた：歩は終わらせない
def _xcpu(*a):
    cpu_soft(int(time.process_time()) + 60); raise Cut
def budget(sec):
    """今から CPU sec 秒で Cut"""
    signal.signal(signal.SIGXCPU, _xcpu); cpu_soft(int(time.process_time() + sec) + 1)
def load(name, kazu=None, kn=True):
    """run980（中が重い滴の波と B は wb980 を通す）を読み、組を作る。1 つの過程で 1 回だけ"""
    sys.path.insert(0, os.environ["KI"] + "/design/checks/980_dai")
    if name.startswith(("B_", "W_h_")): import wb980; Q = wb980.tasu()
    else: import run980 as Q
    Q.KAZU = kazu; Q.prepare(name)
    if kn: Q.KN.install(Q.U)
    Q.KN.U = Q.U; np.seterr(divide="ignore", invalid="ignore"); import stop
    return Q, stop
def read_log(log):
    """head と died の行だけを読む（rec の行は開かない）"""
    head = died = None
    with open(log) as f:
        for l in f:
            if l.startswith('{"head"'): head = json.loads(l)["head"]
            elif l.startswith('{"died"'): died = json.loads(l)
    return head, died
def gyou123(died):
    """表の行 1〜3（記録だけで決まる）。(語 or None, v)"""
    why = died["why"]
    if not why.startswith(HEAD): return (1, "読めない（表の外：訳の字）"), None
    name, v = why[len(HEAD):].split()[:2]
    if name != "theta": return (2, "読めない（表の外：線の名）"), None
    v = float(v)
    if not np.isfinite(v): return (3, "読めない（有限でない数）"), v
    return None, v
def state(path, mod=None):
    q = np.load(path); c1, y1, cells = np.array(q["c1"]), np.array(q["y1"]), np.array(q["cells"])
    return mod(c1, y1) + (cells,) if mod else (c1, y1, cells)
def one_step(Q, stop, st, k):
    """run980.py の歩 k（0 始まり。k + 1 歩目）を、状態 st = (c1, y1, cells) から 1 度だけ"""
    D, T3 = Q.D, Q.T3; c, y, cells = st; stop.LOG.clear(); D.RESID.clear(); P, y, cells = Q.home(Q.RM.space(c), y, cells); Q.CELLS[:] = cells
    z = Q.MON.nami.curve(k*Q.TAU) if Q.MON.nami else Q.z0 + k*Q.TAU*complex(*Q.U) - complex(*cells)/Q.N
    D.ZEX.update(z=z, t=k*Q.TAU); D.STAGE.update(t=(k + .5)*Q.TAU, z=D.ZEX["z"], save="")
    T3.step(P, y, Q.A0, k*Q.TAU)
def saigen(Q, stop, st, k, why):
    """再現の 1 歩：何も替えない。(同じ字か, 列のリスト [L] か [L, H])"""
    got = None
    try: one_step(Q, stop, st, k)
    except (MemoryError, OSError): raise Cut
    except Exception as e: got = type(e).__name__ + ": " + str(e)[:200]
    return got == why, [[float(x) for x in a] for a in stop.LOG.get("theta_it", [])]
def set_points(T3, m, NC): T3.NTH = m*NC                                                        # 試験 1 で替えるのはこれだけ
def hakaru(stop, call):
    """写し 1 本（theta.fit を tol = 0・nmax = 6 にし、届いても止めない）。回ごとの (e, |z'|) と、写しの前の隣どうしが同じ点の数"""
    import theta; rec = []; same = []; off, fit = theta.offset, theta.fit
    def offset(G, c):
        e = off(G, c)
        if not rec: same.append(int((G.z == np.roll(G.z, -1)).sum()))
        rec.append((np.array(e, float), np.abs(G.d1).copy())); return e
    theta.offset, theta.fit = offset, lambda z, c, W, pts, tol=None, nmax=None: stop._f(z, c, W, pts, tol=0., nmax=6)
    try: call()
    finally: theta.offset, theta.fit = off, fit
    return rec, same[0]
def ryou(rec):
    """紙 3.1 の量。rec = 回ごとの (e, w)"""
    o = dict(x=[], e_bar=[], c=[], c_hat=[], S=[], Q=[], len=[]); R = []
    for e, w in rec:
        M = len(e); sg = (-1.)**np.arange(M); eb = (e*w).sum()/w.sum(); c = (sg*(e - eb)*w).sum()/M; r = e - (eb + sg*c/w)
        o["x"].append(float(np.abs(e).max())); o["e_bar"].append(float(eb)); o["c"].append(float(c)); o["c_hat"].append(float(c/(w.sum()/M)))
        o["S"].append(float(abs(eb) + np.abs(c/w).max())); o["Q"].append(float(np.abs(r).max())); o["len"].append(M); R.append(r)
    if len(rec) == 7: o["mu"] = float(o["e_bar"][6] + sum(o["c_hat"][:6])); o["chi"] = float(max(map(abs, o["c_hat"])))
    return o, R
def at_theta(Q, stop, st, k, fn):
    """Theta の手前まで 1 度。最初の fit_theta の所で fn(写しを呼ぶ口) を流し、歩を終えずに戻る"""
    T3 = Q.T3; moto, nth = T3.fit_theta, T3.NTH; out = []
    def hook(Sm, ph, ym, c0, c1, tau, X, Z):
        out.append(fn(lambda p: moto(Sm, p, ym, c0, c1, tau, X[:1], Z[:1]))); raise Owari        # 運ぶ点は列に入らないので 1 点
    T3.fit_theta = hook
    try: one_step(Q, stop, st, k)
    except Owari: pass
    finally: T3.fit_theta, T3.NTH = moto, nth
    return out[0]
def shiken1(Q, stop, st, k):
    """{m: {相: dict(rec, same)}}"""
    def fn(call):
        o = {}
        for m in MS:
            set_points(Q.T3, m, Q.NC); o[m] = {}
            for p in "LH": rec, same = hakaru(stop, lambda: call(p)); o[m][p] = dict(rec=rec, same=same)
        return o
    return at_theta(Q, stop, st, k, fn)
def hantei1(o1, NC, repro, ell):
    """表の行 5〜13。(行, 語, T, 相, 量の表)"""
    tab = {m: {} for m in MS}; bad5 = []
    for m in MS:
        for p in "LH":
            d = o1[m][p]; q, _ = ryou(d["rec"]); tab[m][p] = q; q["same"] = d["same"]
            if len(d["rec"]) != 7: bad5.append(f"欄が欠けた（{m} 点 {p}：回の数 {len(d['rec'])}）")
            if any(n != m*NC for n in q["len"]): bad5.append(f"配列の長さ（{m} 点 {p}：{sorted(set(q['len']))}、要る {m*NC}）")
            if d["same"]: bad5.append(f"隣どうしが同じ点（{m} 点 {p}：{d['same']}）")
    p = next((p for p in "LH" if not any(x <= ell for x in tab[256][p]["x"])), None)
    if p is None: bad5.append("相 p が無い")
    else:
        i = "LH".index(p)
        if len(repro) <= i or not np.array_equal(repro[i], tab[256][p]["x"], equal_nan=True): bad5.append("256 点の相 p の列が再現の列と違う")
    if bad5: return 5, "読めない（測りが動いていない）", None, p, tab, dict(bad=bad5)
    a, b, c = (tab[m][p] for m in MS); info = {}
    if not np.isfinite([v for q in (a, b, c) for key in ("x", "e_bar", "c", "Q") for v in q[key]]).all(): return 6, "読めない（有限でない数）", None, p, tab, info
    g = {m: float(np.abs(o1[m][p]["rec"][0][0] - o1[2*m][p]["rec"][0][0][::2]).max()) for m in (256, 512)}; lim = max(1e-3*a["x"][0], a["x"][6]); info.update(gap0_ok={m: v <= lim for m, v in g.items()})     # 照らしは合否だけ（紙 3.4）
    if not all(v <= lim for v in g.values()): return 7, "読めない（同じ始めから出ていない）", None, p, tab, info
    Q256, S256 = a["Q"][6], a["S"][6]; mu = [q["mu"] for q in (a, b, c)]; chi = [q["chi"] for q in (a, b, c)]; H = max(abs(mu[0]), 7*chi[0]); G = max(abs(mu[0]), chi[0]); info.update(H=H, G=G)
    if Q256 > S256:
        if a["Q"][6] <= .75*a["Q"][5] and a["Q"][5] <= .75*a["Q"][4]: return 8, "写しの反復の側（減っているが 6 回で切れた）", None, p, tab, info
        return 9, "試験 2 へ", Q256, p, tab, info
    if b["Q"][6] > a["x"][6]/8 or c["Q"][6] > a["x"][6]/8: return 10, "読めない（点を増やした側の写しが縮まない）", None, p, tab, info
    if abs(mu[1]) <= G/2 and abs(mu[2]) <= G/8 and chi[1] <= max(chi[0]/2, 2*abs(mu[0])) and chi[2] <= max(chi[0]/8, abs(mu[0])/2): return 11, "点の数の側", None, p, tab, info
    if all(abs(v) > H/2 for v in mu): return 12, "試験 2 へ", abs(mu[0]), p, tab, info
    return 13, "どれでもない", None, p, tab, info
def furu(c1, y1, seed):
    """始めの状態の係数（曲線 c1 の実部・虚部と、速度 y1）の 1 つずつに (1 ± 2^-52) を掛ける。(c1, y1, 値の替わった数)"""
    s = 1. + np.random.default_rng(seed).choice([-1., 1.], 2*len(c1) + len(y1))*2.**-52; n = len(c1)
    a, b, y = c1.real*s[:n], c1.imag*s[n:2*n], y1*s[2*n:]
    return a + 1j*b, y, int((a != c1.real).sum() + (b != c1.imag).sum() + (y != y1).sum())
def shiken2(Q, stop, path, k, p, gyou, T, moto_rec, mu0):
    """表の行 14〜17。(行, 語, D, 値の替わった数)"""
    _, R0 = ryou(moto_rec); Ds = []; changed = []; NC = Q.NC
    try:
        for seed in SEEDS:
            def mod(c1, y1, seed=seed): a, b, n = furu(c1, y1, seed); changed.append(n); return a, b
            st = state(path, mod)
            if changed[-1] == 0: return 14, "読めない（測りが動いていない）", None, changed
            def fn(call): set_points(Q.T3, 256, NC); return hakaru(stop, lambda: call(p))[0]
            rec = at_theta(Q, stop, st, k, fn); q, R = ryou(rec)
            if len(rec) != 7 or any(n != 256*NC for n in q["len"]) or not np.isfinite(q["x"] + q["e_bar"] + q["c"]).all(): return 14, "読めない（測りが動いていない）", None, changed
            Ds.append(float(np.abs(R[6] - R0[6]).max()) if gyou == 9 else abs(q["mu"] - mu0))     # 行 9：6 回の後の r_i の差の最大。行 12：mu の差
            if not np.isfinite(Ds[-1]): return 14, "読めない（測りが動いていない）", None, changed
    except (Exception, Cut) as e: return 14, "読めない（測りが動いていない）", None, changed, type(e).__name__
    D = max(Ds)
    if D >= T/2: return 15, "丸めの側", D, changed
    if D <= T/10: return 16, "写しの反復の側（振れでは動かない）" if gyou == 9 else "点でも振れでも下がらない側", D, changed
    return 17, "どれでもない", D, changed
def judge(Q, stop, log, path, ki=None):
    """1 本の判定。戻り = 書いてよい欄だけの dict"""
    head, died = read_log(log); n = died["died"]; ell = stop.line("theta"); g, v = gyou123(died)
    o = dict(name=head["name"], n=n, v=v, line=died["why"][len(HEAD):].split()[0] if died["why"].startswith(HEAD) else None, ell=ell, secs={}, python=platform.python_version(), numpy=np.__version__)
    o["retsu"] = "計算し直した物"
    def end(row, word): o.update(row=row, word=word, peak_GB=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/2**20); return o
    if g: return end(*g)
    if os.path.basename(path) != f"s_{n - 1:03d}.npz": raise RuntimeError("状態のファイルが s_{n-1} でない")
    if Q.T3.NTH != 256*Q.NC: raise RuntimeError("1 区間 256 点の走りでない（紙の表の外）")
    o["state_sha256"] = hashlib.sha256(open(path, "rb").read()).hexdigest()
    if ki:
        r = subprocess.run(["git", "-C", ki, "rev-parse", "HEAD"], capture_output=True, text=True, env=dict(os.environ, GIT_OPTIONAL_LOCKS="0")); o["run_tree"] = r.stdout.strip() or None
    got = {os.path.basename(f): hashlib.sha256(open(f, "rb").read()).hexdigest() for f in {getattr(m, "__file__", None) for m in list(sys.modules.values())} if f and f.startswith(os.environ.get("KI", "\0"))}
    o["files_differ_from_head"] = sorted(f for f, h in head.get("sha256", {}).items() if f in got and got[f] != h)     # 照らしだけ（表の行ではない）
    k = n - 1; t = time.process_time(); budget(CPU1); R = 5
    try:
        same, repro = saigen(Q, stop, state(path), k, died["why"]); o["secs"]["saigen"] = time.process_time() - t; o["saigen_same"] = same
        if not same: return end(4, "再現しなかった")
        o["saigen_x"] = dict(zip("LH", repro))
        t = time.process_time(); o1 = shiken1(Q, stop, state(path), k); o["secs"]["shiken1"] = time.process_time() - t
        row, word, T, p, tab, info = hantei1(o1, Q.NC, repro, ell)
    except (Exception, Cut) as e: o["exc"] = type(e).__name__; return end(R, "読めない（測りが動いていない）")
    o.update(p=p, table=tab, **info)
    if T is None: return end(row, word)
    o.update(row_to_shiken2=row, T=T); t = time.process_time(); budget(CPU2)
    r2, w2, D, changed, *exc = shiken2(Q, stop, path, k, p, row, T, o1[256][p]["rec"], tab[256][p]["mu"]); o["secs"]["shiken2"] = time.process_time() - t; o.update(D=D, changed=changed)
    if exc: o["exc"] = exc[0]
    return end(r2, w2)
def main(a):
    kazu = os.path.abspath(a[a.index("--kazu") + 1]) if "--kazu" in a else None; out, log, path = a[:3]; name = os.path.basename(out.rstrip("/"))
    if os.path.realpath(out).startswith(os.path.dirname(os.path.dirname(os.path.realpath(log))) + os.sep): print("止めた：OUT が走りの置き場の中"); return 3
    limit_as()
    try:
        head, died = read_log(log)
        if head["name"] != name or not died: raise RuntimeError("名が違う／died の行が無い")
        Q, stop = load(name, kazu, head["kn"]); o = judge(Q, stop, log, path, os.environ["KI"])
    except BaseException as e: print(f"止めた：{type(e).__name__}（中身は出さない）"); return 3
    os.makedirs(out, exist_ok=True); json.dump(o, open(out + "/tomari.json", "w"), ensure_ascii=False, indent=1)
    print(f"{name} {o['n']} 歩目：行 {o['row']}　{o['word']}"); return 0
if __name__ == "__main__":
    a = sys.argv[1:]
    if len(a) not in (3, 5): print("使い方：tomari1099.py OUT/名 log s_{n-1}.npz [--kazu FILE]"); sys.exit(2)
    sys.exit(main(a))
