"""粘性の跳びの組（密度比 1000・粘性比 100・1 区間 128 点）の読みの台本（V-842-kink2。2 人目用）。
表の字だけから作った：TABLE_KINK.md（b5d28772）・TABLE_MU.md・TABLE.md・TABLE3.md・G5 の DRAFT.md（5bed9e58）。前の読みの台本は使っていない。
値（誤差・差・状態）を開く命令は --open を付けた時だけ動く。どの鍵を読んだかを最後に出す。
走りの記録の鍵は crest/step/setups/ta_run.py の書く行から：head（24 行）・rec（24 行 k=0、27 行 k>=1）・stopped（28 行）・done（29 行）。
Python は 副の入口スクリプト（1 コア・CPU 60 秒・1.5 GB）で流す。"""
import sys, os, json, math, argparse

COLS = [(f, t) for f in ("L", "H", "I") for t in (1, 2, 3)]            # 速度の軽・重、界面 × T/3・2T/3・T
CN = lambda c: {1: "%s_T/3", 2: "%s_T2/3", 3: "%s_T"}[c[1]] % c[0]
GATE_KEYS = ("k", "bad_w", "stop", "stop_lines", "ratio", "W_kappa", "resid")       # 門の量（誤差でない）
KEYS_READ = set()
GOOD, BAD = 3.3, 2.83
RATIO_LO, RATIO_HI = 2.346, 3.066
M0 = {24: 24, 36: 54, 48: 96}
WORDS = dict(unreadable="読めない")


def need_open(args):
    if not args.open:
        print("--open が無い：値（誤差・差・状態）は開かない。終わり。"); sys.exit(2)


def rd(rec, key):
    KEYS_READ.add(key); return rec[key] if key in rec else None


def read_log(path):
    """log の行を head / rec / stopped / done に分ける。読めない行は数える（NaN を含む行は json が読む）。"""
    o = dict(head=None, recs={}, stopped=None, done=None, bad_lines=0, exists=os.path.exists(path))
    if not o["exists"]: return o
    for line in open(path):
        line = line.strip()
        if not line: continue
        try: d = json.loads(line)
        except Exception: o["bad_lines"] += 1; continue
        if "head" in d: o["head"] = d["head"]
        elif "rec" in d: o["recs"][d["rec"]["k"]] = d["rec"]
        elif "stopped" in d: o["stopped"] = d
        elif "done" in d: o["done"] = d
    return o


def finite(x):
    if isinstance(x, (list, tuple)): return all(finite(v) for v in x)
    if isinstance(x, dict): return all(finite(v) for v in x.values())
    try: return math.isfinite(float(x))
    except Exception: return False


def complete(lg, M):
    """値を見ずに：歩の数・止まり・停止の線を超えた歩・外の点（門の量だけ読む）。"""
    r = dict(state=None, steps=0, missing=[], over_stop=[], bad_w_steps=[], detail="")
    if not lg["exists"]: r["state"] = "記録なし"; return r
    ks = sorted(k for k in lg["recs"] if k >= 1); r["steps"] = len(ks)
    r["missing"] = [k for k in range(1, M + 1) if k not in lg["recs"]]
    for k in ks:
        rec = lg["recs"][k]; st, sl = rd(rec, "stop"), rd(rec, "stop_lines")
        if st is None or sl is None: r["over_stop"].append((k, "鍵なし")); continue
        if any((not finite(st.get(q))) or (q not in sl) or st[q] > sl[q] for q in st): r["over_stop"].append((k, "超え"))
        bw = rd(rec, "bad_w")
        if bw is None or (not finite(bw)) or bool(bw): r["bad_w_steps"].append(k)
    if lg["stopped"] is not None: r["state"] = "止まった（歩 %s）" % lg["stopped"].get("stopped")
    elif lg["done"] is None: r["state"] = "終わらない（done 行なし。途中か落ちた）"
    elif lg["done"].get("done") is not True: r["state"] = "止まった（done=false）"
    elif r["missing"] or lg["bad_lines"]: r["state"] = "欠け（歩 %s、読めない行 %d）" % (r["missing"], lg["bad_lines"])
    else: r["state"] = "終了"
    return r


def gate(lg, M, N, nth_per_interval, gradp_key=None, r_expect=1000., mmu_expect=100.):
    """時間の表・G5 の表の門（TABLE_MU 3 節の行と TABLE の行）。返す：(通る?, 行の一覧)。"""
    rows = []; c = complete(lg, M); h = lg["head"] or {}
    for k in ("N", "M", "NTH", "Nc", "tau", "T", "r", "mmu"): KEYS_READ.add("head." + k)
    rows.append(("終わる・歩がそろう", c["state"] == "終了", c["state"]))
    rows.append(("停止の線を超えた歩 0", not c["over_stop"], str(c["over_stop"][:5])))
    rows.append(("外の点 0（bad_w）", not c["bad_w_steps"], str(c["bad_w_steps"][:5])))
    rows.append(("head：N・M・T・密度比・粘性比", h.get("N") == N and h.get("M") == M and h.get("T") == .075 and h.get("r") == r_expect and h.get("mmu") == mmu_expect,
                 "N=%s M=%s T=%s r=%s mmu=%s" % tuple(h.get(q) for q in ("N", "M", "T", "r", "mmu"))))
    rows.append(("head：刻み τ = T/M", h.get("tau") is not None and abs(h["tau"] - .075 / M) < 1e-12, str(h.get("tau"))))
    rows.append(("head：Θ の標本 NTH = %d × Nc" % nth_per_interval, h.get("NTH") is not None and h.get("Nc") is not None and h["NTH"] == nth_per_interval * h["Nc"], "NTH=%s Nc=%s" % (h.get("NTH"), h.get("Nc"))))
    recs = [lg["recs"][k] for k in sorted(lg["recs"]) if k >= 1]
    def allrec(f): return bool(recs) and all(f(r) for r in recs)
    ok_ratio = allrec(lambda r: rd(r, "ratio") is not None and finite(r["ratio"]) and r["ratio"][0] >= RATIO_LO and r["ratio"][1] <= RATIO_HI)
    rows.append(("局所の比 [2.346, 3.066]", ok_ratio, ""))
    rows.append(("W·κ < 1（W_kappa）", allrec(lambda r: rd(r, "W_kappa") is not None and finite(r["W_kappa"]) and r["W_kappa"] < 1), ""))
    if gradp_key: rows.append(("(τ/2)max|∇P| < 1（鍵 %s）" % gradp_key, allrec(lambda r: rd(r, gradp_key) is not None and finite(r[gradp_key]) and r[gradp_key] < 1), ""))
    else: rows.append(("(τ/2)max|∇P| < 1", False, "未評価：この量の鍵が書く行に無い（SPEC の未決 3）。--gradp-key で名指す"))
    rows.append(("残り R ≤ .1h⁴（resid）", allrec(lambda r: rd(r, "resid") is not None and finite(r["resid"]) and r["resid"] <= .1 / N ** 4), ""))
    return all(x[1] for x in rows), rows


# ---- 差の取り方（バックエンド）。本物は未実装（SPEC の未決 1）。トイは道具の行用 ----
class ToyBackend:
    """道具の行用：走りの置き場 DIR/toy.json = {"cols": {"L_T/3": v, ...}, "bits": 文字列}。差 = 欄ごとの |va - vb|。"""
    def diff9(self, a, b, ref=None):
        A, B = json.load(open(a + "/toy.json")), json.load(open(b + "/toy.json")); KEYS_READ.add("toy.cols")
        return {CN(c): abs(A["cols"][CN(c)] - B["cols"][CN(c)]) for c in COLS}
    def identical(self, a, b):
        return json.load(open(a + "/toy.json")).get("bits") == json.load(open(b + "/toy.json")).get("bits")


class CrestBackend:
    def diff9(self, a, b, ref=None):
        raise NotImplementedError("本物の差は未実装：細かい側（ref）の求積の点の上で、2 つの状態 y1（s_%03d.npz）の場の差の L²（相ごと）と、2 本の曲線 c1 の √γ‖∂_sν‖ の差。"
                                  "粗い側の場を細かい側の点で読む部品と、係数の外に落ちる点の重み 0 の確かめが要る（SPEC の未決 1）")
    identical = diff9


def ok9(d):
    return all(finite(d[CN(c)]) for c in COLS)


# ---- 読み ----
def read_time(d1, d2, d3, gates, floor, one_pair_word=None):
    """TABLE_MU の読み。gates = {12,24,48,96: 通る?}。floor = True/False/"試していない"。"""
    if not all(gates[m] for m in (24, 48, 96)): return "読めない（24・48・96 歩の門が外れる／終わらない）", []
    if floor == "試していない": return "読まない（床の行：2 本の状態がビットまで同じ＝試していない）", []
    if floor is not True: return "読まない（床の行が外れた）", []
    cols = [CN(c) for c in COLS]; d = d2 if not gates[12] else None
    ds = (d2, d3) if not gates[12] else (d1, d2, d3)
    if not all(ok9(x) and all(x[q] > 0 for q in cols) for x in ds): return "読めない（差が 0 か有限でない：TABLE の門 3。TABLE_MU には明記なし＝SPEC の未決 6）", []
    r2 = {q: d2[q] / d3[q] for q in cols}
    notes = ["記録（語にしない）：d3 >= d2 の欄 = %s" % [q for q in cols if d3[q] >= d2[q]]]
    if not gates[12]:
        bad = [q for q in cols if r2[q] <= BAD]
        if bad: return "合わない（比 1 組。欄 %s）" % bad, notes
        return (one_pair_word or "読めない（比 1 組で全欄 r2 >= 3.3 の時の語を、表が決めていない＝SPEC の未決 5）"), notes
    r1 = {q: d1[q] / d2[q] for q in cols}
    if all(r1[q] >= GOOD and r2[q] >= GOOD for q in cols): return "時間 2 次と合う（この問題・格子 48・標本 128 点）", notes
    bad = [q for q in cols if r1[q] <= BAD and r2[q] <= BAD]
    if bad: return "合わない（欄 %s）" % bad, notes
    return "読めない（ほか）", notes


def read_floor(dfloor, d3, same_bits):
    if same_bits: return "試していない"
    return all(dfloor[CN(c)] <= d3[CN(c)] / 10 for c in COLS) if ok9(dfloor) and ok9(d3) else False


NTH_LINES = ["Θ の標本は基の設定と違う（128 点）。基の方式の測りとして要件の表に数えるかは未定（値の前にユーザーに伺う）",
             "記録：基の設定（64 点）では、この問題は格子 48 の 96 歩（16 歩目）と 24 歩（6 歩目）で、Θ の隙間が停止の線に届かずに止まった（A 8089138810）"]


def read_nth(d64_128, d3_128, gate64_ok):
    if not gate64_ok: return "比べられない（64 点の走りが門の外）"
    if not (ok9(d64_128) and ok9(d3_128)): return "読めない（差が有限でない）"
    bad = [CN(c) for c in COLS if d64_128[CN(c)] > d3_128[CN(c)] / 10]
    return "標本の数で替わらない" if not bad else "標本の数で替わる（欄 %s）。時間の語は 128 点の走りで出すが、基の設定の値としては読まない" % bad


SAME_D3 = {"L_T/3": 1.04e-5, "L_T2/3": 1.99e-5, "L_T": 2.02e-5, "H_T/3": 3.09e-6, "H_T2/3": 5.90e-6, "H_T": 1.01e-5,
           "I_T/3": 1.27e-6, "I_T2/3": 2.50e-6, "I_T": 3.63e-6}      # TABLE_KINK の字（8081319540 の d(24,48)）


def read_same(d_n24_128, gate128_ok):
    if not gate128_ok: return "合わない：128 点の走りが終わらない／門の外。粘性の跳びの結果は参考の記録 → B → ユーザー"
    if not ok9(d_n24_128): return "合わない（差が有限でない）：粘性の跳びの結果は参考の記録 → B → ユーザー"
    bad = [CN(c) for c in COLS if d_n24_128[CN(c)] > SAME_D3[CN(c)] / 10]
    return "合う（粘性の跳びの値を開いてよい）" if not bad else "合わない（欄 %s）：粘性の跳びの結果は参考の記録 → B → ユーザー" % bad


def q1(lg, which):
    """Q1 = (Σ_k τ·grad_which[k])^(1/2)。grad_L・grad_H は r3t.py の書く鍵（|∇(y_m − u)|² の相の積分と読んだ。SPEC の未決 8）。"""
    t = lg["head"]["tau"]; s = 0.
    for k in sorted(lg["recs"]):
        if k >= 1: s += t * rd(lg["recs"][k], "grad_" + which)
    return math.sqrt(s)


def q2(lg, key):
    """Q2 = 鍵 key の時間の 2 乗平均 ÷ μ_max（μ_max = μ_重 = .01）。鍵が無ければ None（SPEC の未決 9）。"""
    vs = [rd(lg["recs"][k], key) for k in sorted(lg["recs"]) if k >= 1]
    if not vs or any(v is None for v in vs): return None
    return math.sqrt(sum(v * v for v in vs) / len(vs)) / .01


def read_g5(vals, gates, thr=1.8):
    """vals = {N: {"Q1L":.., "Q1H":.., "Q2":..}}、N = 24・36・48。傾き = ln(E_a/E_b)/ln(N_b/N_a)。"""
    if not all(gates[n] for n in (24, 36, 48)): return "読めない（門が外れる・終わらない）", {}
    sl = {}
    for q in ("Q1L", "Q1H", "Q2"):
        for a, b in ((24, 36), (36, 48)):
            ea, eb = vals[a][q], vals[b][q]
            if ea is None or eb is None or not (finite(ea) and finite(eb)) or ea <= 0 or eb <= 0: return "読めない（%s の値が無い・有限でない・0 以下）" % q, sl
            sl["%s %d→%d" % (q, a, b)] = math.log(ea / eb) / math.log(b / a)
    bad = [k for k, v in sl.items() if v < thr]
    if not bad: return "この問題で、数値で線を超えた（6 つの傾き全部が 1.8 以上。置き方 1 つ）", sl
    return "超えない（%s）" % bad, sl


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("cmd", choices=["complete", "gate", "time", "nth", "same", "g5"])
    ap.add_argument("--open", action="store_true"); ap.add_argument("--run", action="append", default=[], help="名=置き場（log と状態が入る）")
    ap.add_argument("--backend", default="crest", choices=["crest", "toy"]); ap.add_argument("--gradp-key"); ap.add_argument("--q2-key")
    ap.add_argument("--same-answer-file"); ap.add_argument("--nth", type=int, default=128); ap.add_argument("--one-pair-word")
    a = ap.parse_args(); runs = dict(r.split("=", 1) for r in a.run); bk = ToyBackend() if a.backend == "toy" else CrestBackend()
    logs = {n: read_log(p + "/log") for n, p in runs.items()}
    def gt(name, M, N): return gate(logs[name], M, N, a.nth, a.gradp_key)
    if a.cmd == "complete":
        for n, lg in logs.items():
            M = (lg["head"] or {}).get("M") or 0; c = complete(lg, M); print(n, c["state"], "歩", c["steps"], "超え", c["over_stop"][:3], "外の点の歩", c["bad_w_steps"][:3])
    elif a.cmd == "gate":
        for n, lg in logs.items():
            h = lg["head"] or {}; ok, rows = gate(lg, h.get("M", 0), h.get("N", 0), a.nth, a.gradp_key); print("##", n, "門", "通る" if ok else "外れ")
            for r in rows: print("  ", "○" if r[1] else "×", r[0], r[2])
    else:
        need_open(a)
        if a.cmd != "same":
            sa = a.same_answer_file; assert sa and os.path.exists(sa) and open(sa).read().startswith("合う"), "同じ答えの確かめが『合う』になる前は、この問題の誤差の欄を開かない（ユーザーの条件）"
        if a.cmd == "same":
            ok = gate(logs["m128"], 24, 24, a.nth, a.gradp_key, r_expect=100., mmu_expect=1.)[0]; d = bk.diff9(runs["n24"], runs["m128"], runs["m128"]) if ok else None; w = read_same(d, ok); print(w); open(os.environ.get("SAME_OUT", "/dev/stdout"), "w").write(w + "\n")
        elif a.cmd == "time":
            Ms = (12, 24, 48, 96); g = {m: gt("m%d" % m, m, 48)[0] for m in Ms}; ref = runs["m96"]
            d1, d2, d3 = bk.diff9(runs["m12"], runs["m24"], ref) if g[12] and g[24] else None, bk.diff9(runs["m24"], runs["m48"], ref), bk.diff9(runs["m48"], runs["m96"], ref)
            fl = read_floor(bk.diff9(runs["m48"], runs["deep48"], ref), d3, bk.identical(runs["m48"], runs["deep48"]))
            w, notes = read_time(d1, d2, d3, g, fl, a.one_pair_word); print(w); [print(" ", x) for x in NTH_LINES + notes]
        elif a.cmd == "nth":
            g64 = gate(logs["m48_64"], 48, 48, 64, a.gradp_key)[0]; ref = runs["m96"]
            d = bk.diff9(runs["m48_64"], runs["m48"], ref); d3 = bk.diff9(runs["m48"], runs["m96"], ref); print(read_nth(d, d3, g64)); [print(" ", x) for x in NTH_LINES]
        elif a.cmd == "g5":
            Ms = {24: 24, 36: 54, 48: 96}; g = {n: gt("g%d" % n, Ms[n], n)[0] for n in Ms}
            vals = {n: dict(Q1L=q1(logs["g%d" % n], "L"), Q1H=q1(logs["g%d" % n], "H"), Q2=q2(logs["g%d" % n], a.q2_key) if a.q2_key else None) for n in Ms}; w, sl = read_g5(vals, g); print(w); [print("  ", k, "%.3f" % v) for k, v in sl.items()]
            print("  限り：置き方 1 つ／この解では (τ²/8)(û·n)a(∂_sû·t) の項が 0／「要件を満たした」ではない／標本は基の設定と違う（128 点）")
    print("読んだ鍵：", sorted(KEYS_READ))


if __name__ == "__main__":
    main()
