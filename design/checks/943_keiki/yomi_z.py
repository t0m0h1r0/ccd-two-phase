"""z を、保存した状態から long double で評価し直す（線の紙 943_sen.md の版 592ea463 の 7 節 (イ)）。歩は進めない。走りと同じ環境で、環境の門を通して流す：
  python crest/step/envgate.py [--case ...] yomi_z.py 出力の場所 --only 格子|b3 --nashi 段A出力 --place 24:出力 --place 36:出力 --place 48:出力 [--b3 ...] [--ts 写し] [--err 知らせ ...]
計器の記録の無い状態（前の走り）から z だけを読む時（記録の頭と状態だけを読む。版は yomi_mon.states_check、門は yomi_mon.states_gate の差し込み口）：
  source crest/step/env.sh theoremA N 2; export SHIFT=0
  python -B -I crest/step/envgate.py yomi_z.py 出力の場所 --site 指定の-site-packages --states 24:場所 --states 36:場所 --states 48:場所 --only N
この道は 2 スレッド。始める前に numpy 2.5.5・scipy 1.18.1・sympy 1.14.0 の版を照らし、門 G1〜G4（yomi_mon.states_gate）を 3 格子に通す。照らし①は無く、替わりに状態の照らし（記録の rec の欄とビットで比べる。格子ごとに 1 回）。格子 24・36・48 の空間の組みは 49＋109＋193＝351 回。
1 回の流しで 1 つの格子（環境の N）。始めに yomi_mon.py の門を通る。出力は 出力の場所/z_<格子|b3>.jsonl（端末には値を出さない）。
照らし：①倍精度の hat.z(S, y)[0] が keiki.jsonl の z_0・z_mid・z_end とビットで同じ ②long double の仮数が 64 ビット（nmant 63） ③E の全部の成分が整数で、行の非 0 が 36 個以下 ④len(y) == S.ndof。
計算：外の行だけ z = y − E y_r と |E||y_r| を long double で。行の非 0 だけを足す（E を long double の密な行列にしない）。
出力の行：N, k, which(0|mid|end), n_out, z_ld, z_double, Ey_abs, F_y。終わりの行：done と、外れた照らしの名、‖z‖ ≤ Ey_abs（F_y が保証の上界である条件）を満たさない状態の数。"""
import json, os, sys
sys.dont_write_bytecode = True; HERE = os.path.dirname(os.path.abspath(__file__)); STEP = os.path.normpath(os.path.join(HERE, "..", "..", "..", "crest", "step")); STOP = os.path.join(STEP, "setups", "stop_tau_h4")
for p in (HERE, STEP, STOP): p in sys.path or sys.path.insert(0, p)
def early(a):
    """numpy より前：状態だけの道は 2 スレッド（走りと同じ）と、指定の site-packages（python -I は PYTHONPATH を読まない）。ほかは 1 スレッド"""
    import hitotsu
    site = os.path.abspath(a[a.index("--site") + 1]) if "--site" in a[:-1] else None
    if site: sys.path.insert(0, site)
    if "--states" not in a: hitotsu.fix(); return site
    if any(os.environ.get(k) != "2" for k in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS")): raise SystemExit("yomi_z: two threads (source crest/step/env.sh theoremA N 2), NOT STARTED")
    hitotsu.fix2(); return site
SITE = early(sys.argv) if __name__ == "__main__" else early([])
import numpy as np
VERSIONS = dict(numpy="2.5.5", scipy="1.18.1", sympy="1.14.0")
def versions(site, tameshi):
    """足しの紙の 2 節の版。違えば始めない。試しの他は --site が要る。場所は numpy・scipy だけを照らす（V の Minor 2。sympy は指す site-packages には無く、流す interpreter の物を版だけ照らす：Minor 3）"""
    import importlib; bad = [] if site or tameshi else ["--site is required"]
    for n, v in VERSIONS.items():
        m = importlib.import_module(n)
        if m.__version__ != v: bad.append(f"version of {n}")
        if n != "sympy" and site and not os.path.abspath(m.__file__).startswith(site + os.sep): bad.append(f"{n} was not loaded from --site")
    if bad: raise SystemExit("yomi_z: NOT STARTED: " + "; ".join(bad))
def same(a, b):
    """ビットの一致（float の 16 進の字）。列は長さと全部の要素"""
    if isinstance(a, (list, tuple)): return isinstance(b, list) and len(a) == len(b) and all(map(same, a, b))
    return isinstance(b, (int, float)) and float(a).hex() == float(b).hex()
def differ(got, rec): return [f"state check: {n}" for n, v in got.items() if not same(v, rec.get(n))]
def checker(rec, T, tau):
    """状態の照らし（照らし①の替わり）：状態と空間から、走りの部品の式をそのまま呼んで組み直し、記録の rec の欄とビットで比べる。名だけを返す"""
    from curve import evalz; D = T.D
    def check(k, which, q, P):
        if which == "mid":
            D.STAGE["t"] = (k - .5)*tau; T.GR.clear(); T.gradm(P, q["ym"]); o = D.leak(P, q["ym"], None, None, tau); got = dict(grad_L=T.GR["L"], grad_H=T.GR["H"], leak_K=o["leak_K"], leak_mean=o["leak_mean"])
        else:
            c = q["c1"]; m = D.meas(P, q["y1"], k*tau, evalz(c, np.arange(0, len(c), 1/32))); got = {n: m[n] for n in ("sat", "E", "mom", "mass_L", "mass_H")}
            if k: got["curve"] = [c.real.tolist(), c.imag.tolist()]
        return differ(got, rec[k])
    return check
F_Y = 2.1e-18
def evaluate(S, y):
    """(値の辞書 or None, 外れた照らしの名)"""
    import hat; bad = []
    if np.finfo(np.longdouble).nmant != 63: bad.append("nmant")
    if len(y) != S.ndof or y.ndim != 1: return None, bad + ["len(y)"]
    r = hat.kept(S); o = np.ones(S.ndof, bool); o[r] = False; E = S.E[o]; i, j = np.nonzero(E); v = E[i, j]
    if not np.array_equal(S.E, np.round(S.E)) or (len(i) and np.bincount(i).max() > 36): bad.append("E")
    ld = np.longdouble; t = v.astype(ld)*y[r].astype(ld)[j]; h = np.zeros(int(o.sum()), ld); a = np.zeros(int(o.sum()), ld); np.add.at(h, i, t); np.add.at(a, i, np.abs(t)); z = y[o].astype(ld) - h; Ey = float(np.sqrt((a*a).sum()))
    return dict(n_out=int(o.sum()), z_ld=float(np.sqrt((z*z).sum())), z_double=hat.z(S, y)[0], Ey_abs=Ey, F_y=F_Y*Ey), bad
def states(d, M):
    """(k, which, 状態のファイル, 係数の名, 曲線の名, keiki の行の番号, 欄)"""
    yield 0, "0", "s_000.npz", "y1", "c1", 1, "z_0"
    for k in range(1, M + 1): yield k, "mid", f"st_{k:03d}.npz", "ym", "cm", k, "z_mid"; yield k, "end", f"s_{k:03d}.npz", "y1", "c1", k, "z_end"
def write(out, d, N, M, space, instrument=True, check=None):
    """d の 2M + 1 個の状態を読み、out に書く。space：曲線の係数 → 空間の辞書 P。instrument=False：計器の記録を読まない（①の照らしは無い）。check：状態の照らし。
    out は、始めの比べの直前に作って頭の 1 行を書く（V の Minor 4）：out が在れば、比べは始まった。終わりの行が無ければ、比べた後に落ちた"""
    if os.path.exists(out): raise SystemExit("yomi_z: the output of this grid exists (the comparison is made once)")
    K = [json.loads(l) for l in open(os.path.join(d, "keiki.jsonl"))] if instrument else None; bad = set(); over = 0; f = None
    try:
        for k, which, name, yn, cn, line, col in states(d, M):
            q = dict(np.load(os.path.join(d, name))); P = space(q[cn]); v, b = evaluate(P["S"], q[yn]); bad.update(b)
            if f is None: f = open(out, "x"); f.write(json.dumps(dict(head=dict(N=N, M=M, nmant=int(np.finfo(np.longdouble).nmant), instrument=instrument, comparing="from here"))) + "\n"); f.flush(); os.fsync(f.fileno())
            if check: bad.update(check(k, which, q, P))
            if v is not None:
                if K and v["z_double"] != K[line][col][0]: bad.add("z_double differs from the instrument")
                over += not v["z_ld"] <= v["Ey_abs"]
            f.write(json.dumps(dict(N=N, k=k, which=which, **(v or {}))) + "\n"); f.flush()
        f.write(json.dumps(dict(done=True, failed=sorted(bad), z_over_Ey=over)) + "\n")
    finally:
        if f: f.close()
    return sorted(bad)
def main(a):
    if not a or a[0].startswith("--"): raise SystemExit(__doc__)
    out, a = os.path.abspath(a[0]), a[1:]
    alone_ = "--states" in a
    if alone_: versions(SITE, "--tameshi" in a)      # 比べる前に止まる
    import yomi_mon; o = yomi_mon.args(a, ("--only", "--site")); key = o["only"]; alone = bool(o["states"]); b3 = None
    if alone: places = o["states"]; w = yomi_mon.states_run(places, o["tameshi"])
    else: places = o["places"]; w, b3, _ = yomi_mon.run(o)
    if key == "b3" and b3: d, s = b3
    elif key and key.isdigit() and int(key) in places: d, s = places[int(key)], w[int(key)]
    else: raise SystemExit("yomi_z: --only is a grid of --place or --states, or b3")
    if os.environ.get("N") != str(s["N"]): raise SystemExit(f"yomi_z: the environment must be that of grid {s['N']}")
    os.makedirs(out, exist_ok=True); path = os.path.join(out, f"z_{key}.jsonl")
    if not alone:
        import fastA, r3t as T, hitotsu; hitotsu.check(); T.D.setup()
        bad = write(path, d, s["N"], s["steps"], T._space)      # T._space：fastA を読んだ後の RM.space（r3t の控えに残さない）
    else:
        # 走りの台本 tac.py の頭の順と設定のまま
        import fastA, r3t as T, t4, stop
        D, RM = T.D, T.RM; M = s["steps"]
        if D.M != M: raise SystemExit("yomi_z: M of the environment differs")
        D.a = D.a_ = T.T3.a = t4.R0 = s["R"]; D.CTR = np.array(s["center"]); D.T = s["tend"]; D.TAU = s["tend"]/M; D.setup()
        if not (D.TAU == s["tau"] == T.T3.TAU and T.T3.a == s["R"]): raise SystemExit("yomi_z: tau or R differs after setup")
        rec = {q["rec"]["k"]: q["rec"] for q in yomi_mon.log_rows(d) if "rec" in q}
        def space(c):
            P = RM.space(c); T.SP.clear(); return P      # 空間は RM.space(c)。控えは残さない（値は替わらない）
        bad = write(path, d, s["N"], M, space, False, checker(rec, T, D.TAU))
    print("written" if not bad else "written, checks failed: " + "; ".join(bad))
if __name__ == "__main__": main(sys.argv[1:])
