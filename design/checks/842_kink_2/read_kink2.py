"""粘性の跳びの組（密度比 1000・粘性比 100・1 区間の標本の数は記録の頭から読む）の読みの台本（V-842-kink2。2 人目用）。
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
    o = dict(head=None, recs={}, stopped=None, done=None, lines=None, bad_lines=0, exists=os.path.exists(path))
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
        elif "lines" in d: o["lines"] = d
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
        if sl is None and lg["lines"] is not None: KEYS_READ.add("lines.lines"); sl = lg["lines"].get("lines")      # A の走りの台本（tk.py）は線を別の行 lines に書く
        if st is None or sl is None: r["over_stop"].append((k, "鍵なし")); continue
        if any((not finite(st.get(q))) or (q in sl and st[q] > sl[q]) or (q not in sl and not q.endswith("_it")) for q in st): r["over_stop"].append((k, "超え"))
        bw = rd(rec, "bad_w")
        if bw is None or (not finite(bw)) or bool(bw): r["bad_w_steps"].append(k)
    if lg["stopped"] is not None: r["state"] = "止まった（歩 %s）" % lg["stopped"].get("stopped")
    elif lg["done"] is None: r["state"] = "終わらない（done 行なし。途中か落ちた）"
    elif lg["done"].get("done") is not True: r["state"] = "止まった（done=false）"
    elif r["missing"] or lg["bad_lines"]: r["state"] = "欠け（歩 %s、読めない行 %d）" % (r["missing"], lg["bad_lines"])
    else: r["state"] = "終了"
    return r


def read_gj(path):
    """gate.jsonl（tk_gate.py の書く行。1 歩 1 行）。無ければ None。"""
    if not os.path.exists(path): return None
    out = []
    for line in open(path):
        line = line.strip()
        if line:
            try: out.append(json.loads(line))
            except Exception: out.append({})
    return out


def R_of(gj, tau, N):
    """187 の 5.1 節の R = (Σ η²/τ)^(1/2) + Σ(m + ‖q′‖ + κ + τ h^(-3/2) κ + s + ‖σ·t‖_H1 + |α| + ‖ω‖ + ‖j止‖)。gate.jsonl の鍵：eta・m・qend・kappa・s・st・area・omega・gap。
    決めた所（SPEC の「前 → 今」）：κ_n ＝ kappa の 2 つ（段・終わり）の和、ω ＝ 相の和、‖j止‖ ＝ gap（|g|_L2 / (τh⁴)）× τh⁴ の相の和。全部、大きい側に倒した読み。"""
    h = 1. / N; need = ("eta", "m", "qend", "kappa", "s", "st", "area", "omega", "gap")
    for k in need: KEYS_READ.add("gate." + k)
    if not gj or any(k not in g for g in gj for k in need): return None
    e2 = sum(g["eta"] ** 2 for g in gj) / tau; R = math.sqrt(e2)
    for g in gj:
        kap = sum(g["kappa"]); R += g["m"] + g["qend"] + kap + tau * h ** -1.5 * kap + g["s"] + g["st"] + abs(g["area"]) + sum(g["omega"]) + sum(g["gap"]) * tau * h ** 4
    return R


def gate(lg, M, N, nth_per_interval, gj=None, r_expect=1000., mmu_expect=100., need_gj=True):
    """時間の表・G5 の表の門（TABLE_MU 3 節と TABLE の行、足し書きの決め）。返す：(通る?, 行の一覧)。行の 3 つ目に「未評価」を名指す。"""
    rows = []; c = complete(lg, M); h = lg["head"] or {}
    for k in ("N", "M", "NTH", "Nc", "tau", "T", "r", "mmu", "stop"): KEYS_READ.add("head." + k)
    rows.append(("終わる・歩がそろう", c["state"] == "終了", c["state"]))
    rows.append(("停止の線を超えた歩 0", not c["over_stop"], str(c["over_stop"][:5])))
    rows.append(("外の点 0（bad_w）", not c["bad_w_steps"], str(c["bad_w_steps"][:5])))
    rows.append(("head：N・M・T・密度比・粘性比", h.get("N") == N and h.get("M") == M and h.get("T") == .075 and h.get("r") == r_expect and h.get("mmu") == mmu_expect,
                 "N=%s M=%s T=%s r=%s mmu=%s" % tuple(h.get(q) for q in ("N", "M", "T", "r", "mmu"))))
    rows.append(("head：刻み τ = T/M", h.get("tau") is not None and abs(h["tau"] - .075 / M) < 1e-12, str(h.get("tau"))))
    npi = nth_per_interval if nth_per_interval is not None else (h["NTH"] // h["Nc"] if h.get("NTH") and h.get("Nc") and h["NTH"] % h["Nc"] == 0 else None)
    rows.append(("head：Θ の標本 NTH = (1 区間の点数) × Nc（Nc = 2N/3）。点数は記録の頭から%s" % ("（指定 %s と照らす）" % nth_per_interval if nth_per_interval is not None else ""),
                 npi in (64, 128, 256) and h.get("Nc") == 2 * N // 3 and h.get("NTH") == npi * h["Nc"], "NTH=%s Nc=%s → 1 区間 %s 点" % (h.get("NTH"), h.get("Nc"), npi)))
    if "stop" in h: rows.append(("停止の線の版：head.stop = tau_h4", h["stop"] == "tau_h4", str(h["stop"])))
    else:
        ln = lg["lines"]; rows.append(("停止の線の版：head に stop が無い。lines の行の CQ = .01 で代える", ln is not None and ln.get("CQ") == .01, "未評価" if ln is None else str(ln.get("CQ"))))
    recs = [lg["recs"][k] for k in sorted(lg["recs"]) if k >= 1]
    def allrec(f): return bool(recs) and all(f(r) for r in recs)
    rows.append(("局所の比 [2.346, 3.066]", allrec(lambda r: rd(r, "ratio") is not None and finite(r["ratio"]) and r["ratio"][0] >= RATIO_LO and r["ratio"][1] <= RATIO_HI), ""))
    rows.append(("W·κ < 1（W_kappa）", allrec(lambda r: rd(r, "W_kappa") is not None and finite(r["W_kappa"]) and r["W_kappa"] < 1), ""))
    if need_gj:
        if gj is None: rows.append(("(τ/2)max|∇P| < 1（grad と grad_y0 の両方）", False, "未評価：gate.jsonl が無い")); rows.append(("R ≤ .1h⁴（gate.jsonl の項から）", False, "未評価：gate.jsonl が無い"))
        else:
            for k in ("grad", "grad_y0"): KEYS_READ.add("gate." + k)
            gs = [(g.get("grad"), g.get("grad_y0")) for g in gj]
            rows.append(("(τ/2)max|∇P| < 1（grad と grad_y0 の両方。全歩の最大）", len(gj) == M and all(a is not None and b is not None and finite([a, b]) and a < 1 and b < 1 for a, b in gs), "最大 %s" % (max((g[0] for g in gs if g[0] is not None), default=None),)))
            R = R_of(gj, (h.get("tau") or .075 / M), N); rows.append(("R ≤ .1h⁴（gate.jsonl の項から）", R is not None and finite(R) and len(gj) == M and R <= .1 / N ** 4, "未評価：項の鍵が足りない" if R is None else "R/h⁴ = %.3g" % (R * N ** 4)))
    return all(x[1] for x in rows), rows


# ---- 差の取り方（バックエンド）。本物は未実装（SPEC の未決 1）。トイは道具の行用 ----
class ToyBackend:
    """道具の行用：走りの置き場 DIR/toy.json = {"cols": {"L_T/3": v, ...}, "bits": 文字列}。差 = 欄ごとの |va - vb|。"""
    def diff9(self, a, b, ref=None):
        A, B = json.load(open(a + "/toy.json")), json.load(open(b + "/toy.json")); KEYS_READ.add("toy.cols")
        return {CN(c): abs(A["cols"][CN(c)] - B["cols"][CN(c)]) for c in COLS}
    def identical(self, a, b):
        return json.load(open(a + "/toy.json")).get("bits") == json.load(open(b + "/toy.json")).get("bits")


def ok9(d):
    return all(finite(d[CN(c)]) for c in COLS)


# ---- 読み ----
def read_time(d1, d2, d3, gates, floor):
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
        return "読めない（比 1 組。「合う」とは言わない：TABLE.md 順 1）", notes + ["記録：r2 = %s" % {q: round(r2[q], 3) for q in cols}]
    r1 = {q: d1[q] / d2[q] for q in cols}
    if all(r1[q] >= GOOD and r2[q] >= GOOD for q in cols): return "時間 2 次と合う（この問題・格子 48・標本 256 点）", notes
    bad = [q for q in cols if r1[q] <= BAD and r2[q] <= BAD]
    if bad: return "合わない（欄 %s）" % bad, notes
    return "読めない（ほか）", notes


def read_floor(dfloor, d3, same_bits):
    if same_bits: return "試していない"
    return all(dfloor[CN(c)] <= d3[CN(c)] / 10 for c in COLS) if ok9(dfloor) and ok9(d3) else False


TABLE_NTH = 256          # 表の足し書き 3（fe9e0600）：この組は NTH = 256 Nc。ここ 1 か所だけ。64 は 64 点との比べの相手の走りだけ
OLD_SAME = "8089672120"   # 128 点の物。256 点の組の根拠にしない
NTH_LINES = ["1 区間 256 点の設定で（足し書き 4）。Θ の標本は基の設定と違う（256 点）。基の方式の測りとして数えるかは未定（答えの前は値を開かない）",
             "記録：128 点では、格子 24（4 歩目）と格子 36（1 歩目）が停止の線に届かずに止まった（A 8098919783）",
             "記録：基の設定（64 点）では、この問題は格子 48 の 96 歩（16 歩目）と 24 歩（6 歩目）で、Θ の隙間が停止の線に届かずに止まった（A 8089138810）"]


def read_nth(d64_128, d3_128, gate64_ok):
    if gate64_ok == "未評価": return "比べられない（64 点の走りの門に未評価の行が在る）"
    if not gate64_ok: return "比べられない（64 点の走りが門の外）"
    if not (ok9(d64_128) and ok9(d3_128)): return "読めない（差が有限でない）"
    bad = [CN(c) for c in COLS if d64_128[CN(c)] > d3_128[CN(c)] / 10]
    return "標本の数で替わらない" if not bad else "標本の数で替わる（欄 %s）。時間の語は 256 点の走りで出すが、基の設定の値としては読まない" % bad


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




def gate_state(rows):
    """True／False／"未評価"（落ちた行が全部「未評価」か「鍵なし」＝記録に鍵が無いだけ）。"""
    bad = [r for r in rows if not r[1]]
    if not bad: return True
    return "未評価" if all(("未評価" in r[2]) or ("鍵なし" in r[2]) for r in bad) else False


def nth_stop(logs, names, expect_by_name=None):
    """差を取る前の確かめ：各走りの頭が NTH = (期待の点数) Nc でなければ、読めない（理由つき）を返す。無ければ None。"""
    bad = []
    for n in names:
        h = logs[n]["head"] or {}; want = (expect_by_name or {}).get(n, TABLE_NTH); ok = h.get("NTH") is not None and h.get("Nc") and h["NTH"] == want * h["Nc"]
        if not ok: bad.append("%s: NTH=%s Nc=%s（%d 点でない）" % (n, h.get("NTH"), h.get("Nc"), want))
    return None if not bad else "読めない（頭の NTH が表の字 NTH = %d Nc と違う走りが在る。差を取る前に終わり。128 点は語に混ぜない）：%s" % (TABLE_NTH, "; ".join(bad))


def confirm_stop(num):
    """256 点の同じ答えの確かめの番号（足し書き 3）。無い・128 点の物なら開かない。"""
    if not num: return "開かない：256 点の同じ答えの確かめの番号（--same-answer-256）が無い。256 点の確かめが「合う」になるまで、256 点の走りの誤差の欄を開かない"
    if num.strip() == OLD_SAME or not num.strip().isdigit(): return "開かない：番号が 128 点の確かめ（%s）か、数字でない。256 点の組の根拠にしない" % OLD_SAME
    return None


def gj_of(path): return read_gj(path + "/gate.jsonl")


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("cmd", choices=["complete", "gate", "time", "nth", "g5q", "g5"])
    ap.add_argument("--open", action="store_true"); ap.add_argument("--run", action="append", default=[], help="名=置き場（log・gate.jsonl・状態が入る）")
    ap.add_argument("--backend", default="crest", choices=["crest", "toy"]); ap.add_argument("--q2-key", help="トイ：Q2 を記録の鍵から読む（本物は st_k から）")
    ap.add_argument("--nth", type=int, default=None, help="省くと記録の頭の NTH/Nc から読む。指定すれば、頭と同じでなければ外れ"); ap.add_argument("--json", action="append", default=[], help="g5：g5q の出力 3 つ"); ap.add_argument("--out"); ap.add_argument("--same-answer-256", help="256 点の同じ答えの確かめ（「合う」）の投稿の番号。無ければ開かない")
    a = ap.parse_args(); runs = dict(r.split("=", 1) for r in a.run); logs = {n: read_log(p + "/log") for n, p in runs.items()}
    def gt(name, M, N, nth=None, need_gj=True): return gate(logs[name], M, N, nth or a.nth, gj_of(runs[name]), need_gj=need_gj)
    def backend(N):
        if a.backend == "toy": return ToyBackend()
        import kink2_real as K; return K.CrestBackend(K.Ctx(N), read_log)
    if a.cmd == "complete":
        for n, lg in logs.items():
            M = (lg["head"] or {}).get("M") or 0; c = complete(lg, M); print(n, c["state"], "歩", c["steps"], "超え", c["over_stop"][:3], "外の点の歩", c["bad_w_steps"][:3])
    elif a.cmd == "gate":
        for n, lg in logs.items():
            h = lg["head"] or {}; ok, rows = gate(lg, h.get("M", 0), h.get("N", 0), a.nth, gj_of(runs[n])); print("##", n, "門", "通る" if ok else "外れ")
            for r in rows: print("  ", "○" if r[1] else "×", r[0], r[2])
            print("   記録（門にしない）：head の CASE・SGM・WT・build =", [(lg["head"] or {}).get(k) for k in ("CASE", "SGM", "WT", "build")])
    else:
        need_open(a); cs = confirm_stop(a.same_answer_256)
        if cs: print(cs); sys.exit(0)
        print("同じ答えの確かめ（256 点）：合う（%s）" % a.same_answer_256); print(NTH_LINES[0])
        if a.cmd == "time":
            ns = nth_stop(logs, ("m12", "m24", "m48", "m96", "deep48"))
            if ns: print(ns); sys.exit(0)
            Ms = (12, 24, 48, 96); N = logs["m96"]["head"]["N"]; g = {m: gt("m%d" % m, m, N, TABLE_NTH)[0] for m in Ms}
            bk = backend(N); ref = runs["m96"]
            lgd = logs["deep48"]; cd = complete(lgd, 48); deep_ok = cd["state"] == "終了" and not cd["bad_w_steps"]
            d1 = bk.diff9(runs["m12"], runs["m24"], ref) if g[12] and g[24] else None; d2 = bk.diff9(runs["m24"], runs["m48"], ref); d3 = bk.diff9(runs["m48"], runs["m96"], ref)
            fl = read_floor(bk.diff9(runs["m48"], runs["deep48"], ref), d3, bk.identical(runs["m48"], runs["deep48"])) if deep_ok else False
            w, notes = read_time(d1, d2, d3, g, fl); print(w); [print(" ", x) for x in NTH_LINES + notes + getattr(bk, "notes", []) + ["DEEP=1 の確かめは走りの環境の門の記録（*.env.json）で人が照らす", "head の CASE・SGM・WT は記録に並べる（門にしない）"]]
        elif a.cmd == "nth":
            ns = nth_stop(logs, ("m48_64", "m48", "m96"), {"m48_64": 64})
            if ns: print(ns); sys.exit(0)
            N = logs["m96"]["head"]["N"]; r64 = gate_state(gate(logs["m48_64"], 48, N, 64, gj_of(runs["m48_64"]))[1]); bk = backend(N); ref = runs["m96"]
            d = bk.diff9(runs["m48_64"], runs["m48"], ref); d3 = bk.diff9(runs["m48"], runs["m96"], ref); print(read_nth(d, d3, r64)); [print(" ", x) for x in NTH_LINES + getattr(bk, "notes", [])]
        elif a.cmd == "g5q":
            (n, p), = runs.items(); ns = nth_stop(logs, (n,))
            if ns: print(ns); sys.exit(0)
            lg = logs[n]; h = lg["head"]; N, M = h["N"], h["M"]; ok, rows = gate(lg, M, N, TABLE_NTH, gj_of(p))
            if a.backend == "crest": import kink2_real as K; Q2 = K.q2_of(K.Ctx(N), p, M, h["tau"])
            else: Q2 = q2(lg, a.q2_key) if a.q2_key else None
            o = dict(N=N, M=M, gate=ok, rows=[(r[0], r[1], r[2]) for r in rows], Q1L=q1(lg, "L"), Q1H=q1(lg, "H"), Q2=Q2, head={k: h.get(k) for k in ("CASE", "SGM", "WT", "build", "NTH")}); print(json.dumps(o, default=float))
            if a.out: json.dump(o, open(a.out, "w"), default=float)
        elif a.cmd == "g5":
            V = {}; G_ = {}; os_ = [json.load(open(f)) for f in a.json]
            bad = [(o["N"], o["head"].get("NTH"), 2 * o["N"] // 3) for o in os_ if o["head"].get("NTH") != TABLE_NTH * (2 * o["N"] // 3)]
            if bad or sorted(o["N"] for o in os_) != [24, 36, 48]: print("読めない（3 本の頭の NTH が表の字 NTH = %d Nc と違う、または格子が 24・36・48 でない。差を取る前に終わり。128 点は語に混ぜない）：" % TABLE_NTH, bad, sorted(o["N"] for o in os_)); sys.exit(0)
            for o in os_: V[o["N"]] = dict(Q1L=o["Q1L"], Q1H=o["Q1H"], Q2=o["Q2"]); G_[o["N"]] = bool(o["gate"])
            w, sl = read_g5(V, G_); print(w); [print("  ", k, "%.3f" % v) for k, v in sl.items()]
            print("  記録：T/3・2T/3 までの値、重い相の Q1 の分け・全領域の勾配は、走りの記録に鍵が無ければ記録なし（足し書き 9）")
            print("  限り：置き方 1 つ／この解では (τ²/8)(û·n)a(∂_sû·t) の項が 0／「要件を満たした」ではない／標本は基の設定と違う（256 点）"); [print(" ", x) for x in NTH_LINES]
    print("読んだ鍵：", sorted(KEYS_READ))


if __name__ == "__main__":
    main()
