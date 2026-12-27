"""z を、保存した状態から long double で評価し直す（線の紙 943_sen.md の版 592ea463 の 7 節 (イ)）。歩は進めない。走りと同じ環境で、環境の門を通して流す：
  python crest/step/envgate.py [--case ...] yomi_z.py 出力の場所 --only 格子|b3 --nashi 段A出力 --place 24:出力 --place 36:出力 --place 48:出力 [--b3 ...] [--ts 写し] [--err 知らせ ...]
計器の記録の無い状態（前の走り）から z だけを読む時（記録の頭と状態だけを読む。版は yomi_mon.states_check、門は yomi_mon.states_gate の差し込み口）：
  python crest/step/envgate.py [--case ...] yomi_z.py 出力の場所 --states 24:場所 --states 36:場所 --states 48:場所 --only 格子
この道では①の照らしは無い。格子 24・36・48 の空間の組みは 49＋109＋193＝351 回。
1 回の流しで 1 つの格子（環境の N）。始めに yomi_mon.py の門を通る。出力は 出力の場所/z_<格子|b3>.jsonl（端末には値を出さない）。
照らし：①倍精度の hat.z(S, y)[0] が keiki.jsonl の z_0・z_mid・z_end とビットで同じ ②long double の仮数が 64 ビット（nmant 63） ③E の全部の成分が整数で、行の非 0 が 36 個以下 ④len(y) == S.ndof。
計算：外の行だけ z = y − E y_r と |E||y_r| を long double で。行の非 0 だけを足す（E を long double の密な行列にしない）。
出力の行：N, k, which(0|mid|end), n_out, z_ld, z_double, Ey_abs, F_y。終わりの行：done と、外れた照らしの名、‖z‖ ≤ Ey_abs（F_y が保証の上界である条件）を満たさない状態の数。"""
import json, os, sys
sys.dont_write_bytecode = True; HERE = os.path.dirname(os.path.abspath(__file__)); STEP = os.path.normpath(os.path.join(HERE, "..", "..", "..", "crest", "step")); STOP = os.path.join(STEP, "setups", "stop_tau_h4")
for p in (HERE, STEP, STOP): p in sys.path or sys.path.insert(0, p)
import hitotsu; hitotsu.fix()      # numpy より前
import numpy as np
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
def write(out, d, N, M, space, instrument=True):
    """d の 2M + 1 個の状態を読み、out に書く。space：曲線の係数 → 空間。instrument=False：計器の記録を読まない（①の照らしは無い）"""
    K = [json.loads(l) for l in open(os.path.join(d, "keiki.jsonl"))] if instrument else None; bad = set(); over = 0
    with open(out, "x") as f:
        f.write(json.dumps(dict(head=dict(N=N, M=M, nmant=int(np.finfo(np.longdouble).nmant), instrument=instrument))) + "\n")
        for k, which, name, yn, cn, line, col in states(d, M):
            q = np.load(os.path.join(d, name)); v, b = evaluate(space(q[cn]), q[yn]); bad.update(b)
            if v is not None:
                if K and v["z_double"] != K[line][col][0]: bad.add("z_double differs from the instrument")
                over += not v["z_ld"] <= v["Ey_abs"]
            f.write(json.dumps(dict(N=N, k=k, which=which, **(v or {}))) + "\n"); f.flush()
        f.write(json.dumps(dict(done=True, failed=sorted(bad), z_over_Ey=over)) + "\n")
    return sorted(bad)
def main(a):
    if not a or a[0].startswith("--"): raise SystemExit(__doc__)
    out, a = os.path.abspath(a[0]), a[1:]
    import yomi_mon; o = yomi_mon.args(a, ("--only",)); key = o["only"]; alone = bool(o["states"]); b3 = None
    if alone: places = o["states"]; w = yomi_mon.states_run(places, o["tameshi"])
    else: places = o["places"]; w, b3, _ = yomi_mon.run(o)
    if key == "b3" and b3: d, s = b3
    elif key and key.isdigit() and int(key) in places: d, s = places[int(key)], w[int(key)]
    else: raise SystemExit("yomi_z: --only is a grid of --place or --states, or b3")
    if alone:
        h = yomi_mon.head_of(d)
        if any(os.environ.get(k) is None or float(os.environ[k]) != float(h[q]) for k, q in (("RHO", "r"), ("RV", "mmu"))): raise SystemExit("yomi_z: RHO・RV of the environment differ from the head of the record")
    if os.environ.get("N") != str(s["N"]): raise SystemExit(f"yomi_z: the environment must be that of grid {s['N']}")
    import fastA, r3t as T; hitotsu.check(); T.D.setup()
    os.makedirs(out, exist_ok=True); bad = write(os.path.join(out, f"z_{key}.jsonl"), d, s["N"], s["steps"], lambda c: T._space(c)["S"], not alone)      # T._space：fastA を読んだ後の RM.space（r3t の控えに残さない）
    print("written" if not bad else "written, checks failed: " + "; ".join(bad))
if __name__ == "__main__": main(sys.argv[1:])
