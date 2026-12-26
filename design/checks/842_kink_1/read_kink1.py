"""粘性の跳びの組（密度比 1000・粘性比 100・1 区間の標本の数は記録の頭の NTH/Nc から読む）の読みの台本（1 人目）。仕様は SPEC.md。
流し方（Python は必ず py.sh 経由）：
  read_kink1.py --tools                       道具の行（作り物の記録だけ。実の走りの置き場は開かない）
  read_kink1.py --progress DIR [DIR ...]      走りがそろったか（値を見ずに：歩の数・停止・外の点・停止の線の超え）
  read_kink1.py --open --time D12 D24 D48 D96 DEEP48 [S64_48]   時間の次数（値を開く。--open 無しでは動かない）
  read_kink1.py --open --same                                    同じ答えの確かめ：済み（E 8089672120）を引くだけ
  read_kink1.py --open --g5 D24 D36 D48                         G5（Q1・Q2 の傾き）
  どの命令も、読んだ鍵を最後に出す。
書く側の行：crest/step の setups/ta_run.py 24（head）・26-28（rec・stopped・done）、r3o2.py 88-92（meas の鍵）、
r3t.py 25-30（ratio・grad_L・grad_H）、r3r_d.py 63（bad_w・its）、stop_lines.py（inf の stop・stop_lines）。"""
import sys, os, json, math, shutil, tempfile

READ = set()
TIMES = ("T/3", "2T/3", "T"); NAMES = ("L", "H", "I"); COLS = [(t, n) for t in TIMES for n in NAMES]
# 表（b5d28772）に書かれた d3（基の問題、密度比 100、格子 24→48 の差）：同じ答えの確かめの許しの元
D3_N24 = dict(zip(COLS, [1.04e-5, 3.09e-6, 1.27e-6, 1.99e-5, 5.90e-6, 2.50e-6, 2.02e-5, 1.01e-5, 3.63e-6]))
RATIO_BAND = (2.346, 3.066); R1, R2 = 3.3, 2.83; SLOPE = 1.8; CQ_LINE = .01
# 足し書き 3：この組は NTH = 256 N_c（格子 24・36・48 で 4096・6144・8192）。256 の字はここ 1 か所。128 点の走りは語・差・d3・傾きのどれにも混ぜない。
NTH_FIXED = 256
COUNT_LINE = f"1 区間 {NTH_FIXED} 点の設定で（足し書き 4。基の方式の測りに数えるかは、ユーザーの答えの前は「数えるか未定」で、答えの前は値を開かない）"
STOP_RECORD = "記録：128 点では、格子 24（4 歩目）と格子 36（1 歩目）が停止の線に届かずに止まった（A 8098919783）"


def g(d, scope, key):
    READ.add(f"{scope}.{key}"); return d[key]


def load_log(d):
    """log の行：head / rec / stopped / done（setups/ta_run.py 24, 26-28）。無ければ None。"""
    p = os.path.join(d, "log")
    if not os.path.isfile(p): return None
    L = dict(head=None, recs={}, stopped=None, done=None, lines=None)
    for line in open(p):
        line = line.strip()
        if not line: continue
        o = json.loads(line)
        if "head" in o: L["head"] = o["head"]
        elif "rec" in o: L["recs"][o["rec"]["k"]] = o["rec"]
        elif "lines" in o: L["lines"] = o
        elif "stopped" in o: L["stopped"] = o
        elif "done" in o: L["done"] = o["done"]
    return L


def load_gate(d):
    p = os.path.join(d, "gate.jsonl")
    return [json.loads(l) for l in open(p) if l.strip()] if os.path.isfile(p) else None


def R_of(gj, tau, N):
    """187 の 5.1 節：R = (Σ η²/τ)^(1/2) + Σ( m + ‖q'‖ + κ + τ h^(-3/2) κ + s + ‖σ·t‖_H1 + |α| + ‖ω‖ + ‖j止‖ )。
    gate.jsonl の鍵への写し（SPEC U11：表は写しを定めていない）：η=eta、m=m、q'=qend、κ=kappa の 2 つの和、s=s、‖σ·t‖=st、α=area、ω=omega の相の和、
    j止=gap の相の和 × τh^4（gap は τh^4 で割ってある）。"""
    h = 1. / N; tot = math.sqrt(sum(g(x, "gate", "eta") ** 2 for x in gj) / tau)
    for x in gj:
        kap = sum(g(x, "gate", "kappa"))
        tot += g(x, "gate", "m") + g(x, "gate", "qend") + kap + tau * h ** -1.5 * kap + g(x, "gate", "s") + g(x, "gate", "st") + g(x, "gate", "area") + sum(g(x, "gate", "omega")) + sum(g(x, "gate", "gap")) * tau * h ** 4
    return tot


def stop_over(L, k):
    """歩 k の stop（`_it` で終わる鍵を除く）が、log の lines の行の線を超えた鍵（lines の行は tk.py 24 の書く行）。"""
    ln = g(L["lines"], "lines", "lines"); s = g(L["recs"][k], "rec", "stop")
    return [n for n in s if not n.endswith("_it") and n in ln and s[n] > ln[n]]


def lines_ok(L):
    return L["lines"] is not None and g(L["lines"], "lines", "CQ") == CQ_LINE


def infer_nth(d):
    L = load_log(d); h = (L or {}).get("head")
    return None if not h else g(h, "head", "NTH") // g(h, "head", "Nc")


def progress(d):
    """値を見ずに：歩の数・止まった所・外の点・停止の線の超え。誤差の鍵は読まない。"""
    L = load_log(d)
    if L is None: return dict(dir=d, ok=False, why="log が無い")
    h = L["head"] or {}
    M = g(h, "head", "M") if h else None; ks = sorted(k for k in L["recs"] if k > 0)
    bad = [k for k in ks if g(L["recs"][k], "rec", "bad_w")]
    over = [k for k in ks if lines_ok(L) and stop_over(L, k)]
    st = L["stopped"]; ok = bool(L["done"]) and M is not None and ks == list(range(1, M + 1)) and not bad and not over and lines_ok(L)
    return dict(dir=d, ok=ok, steps=len(ks), M=M, N=h.get("N"), NTH=h.get("NTH"), lines_row=L["lines"] is not None, done=L["done"], stopped=(st or {}).get("stopped"),
                bad_w_steps=bad, over_line_steps=over, why=None if ok else "終わっていない・止まった・外の点・停止の線の超えのどれか")


def gate(d, N, M, nth, r=None):
    """走り 1 本の門。外れた理由の一覧（空なら通った）。"""
    L = load_log(d)
    if L is None: return ["log が無い（走りが無い）"]
    out = []; h = L["head"] or {}
    if g(h, "head", "N") != N: out.append(f"N={h.get('N')}（要 {N}）")
    if g(h, "head", "M") != M: out.append(f"M={h.get('M')}（要 {M}）")
    if nth is not None and g(h, "head", "NTH") != nth * g(h, "head", "Nc"): out.append(f"NTH={h.get('NTH')}（要 {nth}×Nc）")
    if not lines_ok(L): out.append("log の lines の行が無いか CQ が .01 でない（読めない：足し書き 14 の直し）")
    if r is not None and g(h, "head", "r") != r: out.append(f"密度比 r={h.get('r')}（要 {r}）")
    if not L["done"]: out.append("終わっていない（done 無し" + (f"・stopped={L['stopped']['stopped']}" if L["stopped"] else "・stopped 行も無い＝例外で止まった") + "）")
    ks = list(range(1, M + 1))
    if sorted(k for k in L["recs"] if k > 0) != ks: out.append("歩の数が足りない")
    for k in ks:
        r_ = L["recs"].get(k)
        if r_ is None: continue
        if g(r_, "rec", "bad_w"): out.append(f"外の点（歩 {k}）")
        lo, hi = g(r_, "rec", "ratio")
        if not (RATIO_BAND[0] <= lo and hi <= RATIO_BAND[1]): out.append(f"節点の比 [{lo:.3f},{hi:.3f}]（歩 {k}）")
        if not g(r_, "rec", "W_kappa") < 1: out.append(f"W·κ ≥ 1（歩 {k}）")
        if lines_ok(L):
            for n in stop_over(L, k): out.append(f"停止の線の超え {n}（歩 {k}）")
    gj = load_gate(d)
    if gj is None: out.append("未評価：gate.jsonl が無い（grad・grad_y0・R が読めない）" if (nth or 0) >= 128 else "未評価：gate.jsonl が無い")
    else:
        if sorted(x["k"] for x in gj) != ks: out.append("gate.jsonl の歩が足りない")
        mx = max((max(abs(g(x, "gate", "grad")), abs(g(x, "gate", "grad_y0"))) for x in gj), default=float("nan"))
        if not (max(g(x, "gate", "grad") for x in gj) < 1 and max(g(x, "gate", "grad_y0") for x in gj) < 1): out.append(f"(τ/2)max|∇P| ≥ 1（grad か grad_y0。最大 {mx:.3g}）")
        Rv = R_of(gj, g(h, "head", "tau"), N)
        if not Rv / (1. / N) ** 4 <= .1: out.append(f"R/h^4 = {Rv / (1. / N) ** 4:.3g} > .1")
    return out


# ---- 値の側（backend）。実の backend は読んだだけ（SPEC の「未実行」）。道具の行は作り物の backend ----
class FakeBackend:
    def _c(self, d): return json.load(open(os.path.join(d, "fake.json")))
    def cols(self, a, b, ref):
        ca, cb = self._c(a)["c"], self._c(b)["c"]; return {c: abs(ca["|".join(c)] - cb["|".join(c)]) for c in COLS}
    def bits_equal(self, a, b): return self._c(a)["bits"] == self._c(b)["bits"]
    def q(self, d): return self._c(d)["q"]


class RealBackend:
    """実の記録の側（real_kink1.py）。状態は DIR/s_NNN.npz（c1・y1）、段の状態は DIR/st_NNN.npz（cm・ym）。T/3・2T/3・T は歩 M/3・2M/3・M（U3）。
    速度の欄：組（粗 a・細 b）ごとに、ref（96 歩の走り）の同じ時刻の空間の求積の点で、同じ相の値の差の L²（密度は掛けない）。界面の欄：差の場のノルム dsnu(c_a, z_b)、√γ こみ。"""
    def __init__(s): s.sp = {}; s.cs = {}
    def _st(s, d, k):
        import numpy as np
        f = os.path.join(d, "s_%03d.npz" % k)
        if f not in s.cs: z = np.load(f); s.cs[f] = (z["c1"], z["y1"])
        return s.cs[f]
    def _S(s, N, c):
        import real_kink1 as K
        key = (N, c.tobytes())
        if key not in s.sp: s.sp[key] = K.space_of(N, c)
        return s.sp[key]
    def bits_equal(s, a, b):
        import numpy as np
        fa = sorted(f for f in os.listdir(a) if f.startswith("s_")); fb = sorted(f for f in os.listdir(b) if f.startswith("s_"))
        if fa != fb or not fa: return False
        for f in fa:
            x, y = np.load(os.path.join(a, f)), np.load(os.path.join(b, f))
            if not all(np.array_equal(x[k], y[k]) for k in ("c1", "y1")): return False
        return True
    def cols(s, a, b, ref):
        import real_kink1 as K
        N = load_log(a)["head"]["N"]; out = {}
        for j, T in enumerate(TIMES, 1):
            ca, ya = s._st(a, load_log(a)["head"]["M"] * j // 3); cb, yb = s._st(b, load_log(b)["head"]["M"] * j // 3); cr, _ = s._st(ref, load_log(ref)["head"]["M"] * j // 3)
            v = K.vel_diff(s._S(N, ca), ya, s._S(N, cb), yb, s._S(N, cr)); out[(T, "L")], out[(T, "H")] = v["L"], v["H"]; out[(T, "I")] = K.dsnu_diff(ca, cb)
        return out
    def q(s, d):
        """格子ごとに別の処理（crest/step は環境の N で大きさを決める）。"""
        import subprocess
        o = subprocess.run([sys.executable, "-I", os.path.join(os.path.dirname(os.path.abspath(__file__)), "tools_real.py"), "Q", d], capture_output=True, text=True, timeout=3000)
        if o.returncode: raise NotImplementedError("Q の計算が落ちた：" + o.stderr[-300:])
        return json.loads(o.stdout.strip().splitlines()[-1])
    def q_here(s, d):
        import real_kink1 as K
        L = load_log(d); h = L["head"]; N = h["N"]; M = h["M"]; rows = [L["recs"][k] for k in range(1, M + 1)]; q1 = K.q1_value(rows, h["tau"]); per = []
        for k in range(1, M + 1):
            z = __import__("numpy").load(os.path.join(d, "st_%03d.npz" % k)); per.append(K.q2_of_state(N, z["cm"], z["ym"]))
        return dict(Q1L=q1["L"], Q1H=q1["H"], Q2=K.q2_value(per))


def steps_of(d): return load_log(d)["head"]["M"]


def ratios(dd, K):
    """dd[(a,b)] の 9 欄 → d1/d2, d2/d3（欄ごと）。0/0・NaN は None。"""
    out = {}
    for c in COLS:
        d1, d2, d3 = (dd[k][c] for k in K)
        f = lambda x, y: None if (math.isnan(x) or math.isnan(y) or y == 0) else x / y
        out[c] = (f(d1, d2), f(d2, d3))
    return out


def pre_check(dirs, same_id):
    """差を取る前の入口（足し書き 3）：全部の走り（床の行を含む）の頭が NTH = 256·Nc でなければ「読めない」。256 点の同じ答えの確かめの番号が無ければ値を開かない。
    返り値：終わる時は (語, 行)、通る時は None。値の欄は 1 つも計算しない。"""
    head = [COUNT_LINE, STOP_RECORD]; bad = []
    for name, d in dirs:
        L = load_log(d); h = (L or {}).get("head")
        if not h: bad.append(f"{name}：log の頭が読めない"); continue
        n = g(h, "head", "NTH") // g(h, "head", "Nc")
        if n != NTH_FIXED: bad.append(f"{name}：NTH/Nc = {n}（要 {NTH_FIXED}）")
    if bad: return "読めない", head + ["全部の走りの頭が NTH = 256·Nc でない（128 点の走りは語に混ぜない）："] + bad
    if same_id is not None and (not str(same_id).isdigit() or str(same_id) == "8089672120"):
        return "開かない", head + [f"--same256 の値 {same_id!r} は使えない（数字だけの番号で、128 点の 8089672120 ではない）。256 点の確かめの番号を渡す"]
    if not same_id: return "開かない", head + ["256 点の同じ答えの確かめの番号が無い（足し書き 3：「合う」の番号が出るまで 256 点の組の誤差の欄を開かない）。--same256 <番号> で渡す"]
    return None


def time_read(B, D12, D24, D48, D96, DEEP, S64=None, same_id=None, N=48):
    pc = pre_check([("12 歩", D12), ("24 歩", D24), ("48 歩", D48), ("96 歩", D96), ("床の行の走り", DEEP)], same_id)
    if pc: return pc
    w, L = _time_read(B, D12, D24, D48, D96, DEEP, S64, NTH_FIXED, N); return w, [COUNT_LINE, STOP_RECORD, f"256 点の同じ答えの確かめ：番号 {same_id}（引数。この台本は中身を確かめない）"] + L


def _time_read(B, D12, D24, D48, D96, DEEP, S64=None, nth=NTH_FIXED, N=48):
    lines = []; runs = {12: D12, 24: D24, 48: D48, 96: D96}; word = None
    gt = {m: gate(d, N, m, nth) for m, d in runs.items()}
    for m in gt: lines.append(f"門 {m} 歩：" + ("通った" if not gt[m] else "外れ：" + "；".join(gt[m][:4])))
    pair_only = bool(gt[12]) and not (gt[24] or gt[48] or gt[96])
    if gt[24] or gt[48] or gt[96]: return "読めない", lines + ["24・48・96 歩のどれかの門が外れ（表の「12 歩だけ」の読み替えに当たらない）"]
    d = {(12, 24): B.cols(D12, D24, D96) if not pair_only else None, (24, 48): B.cols(D24, D48, D96), (48, 96): B.cols(D48, D96, D96)}
    d3 = d[(48, 96)]
    # 床の行：同じ 48 歩を DEEP=1 でもう 1 本。元の 48 歩との差が全部の欄で d3/10 以下。2 本の状態がビットまで同じなら「試していない」。
    ld = load_log(DEEP); hd = (ld or {}).get("head") or {}
    if ld is None or not ld["done"] or g(hd, "head", "M") != 48 or any(g(x, "rec", "bad_w") for k_, x in ld["recs"].items() if k_ >= 1): return "読めない", lines + ["床の行：DEEP の走りが 48 歩の全部を終えていない／外の点が在る（U6：ほかの門は記録）"]
    if B.bits_equal(D48, DEEP): return "読めない", lines + ["床の行：2 本の状態がビットまで同じ＝試していない"]
    fl = B.cols(D48, DEEP, D96); bad = [c for c in COLS if not (fl[c] <= d3[c] / 10)]
    lines.append("床の行：" + ("全部の欄が d3/10 以下" if not bad else "外れ：" + ",".join("/".join(c) for c in bad)))
    if bad: return "読めない", lines + ["床の行が外れたので読まない"]
    notdec = [c for c in COLS if not d3[c] < d[(24, 48)][c]]
    if notdec: lines.append("差が減らない欄（d3 ≥ d2。語は替えない）：" + ",".join("/".join(c) for c in notdec))
    if pair_only:
        rr = {c: (None, d[(24, 48)][c] / d3[c] if d3[c] else None) for c in COLS}; lines.append("12 歩が門を外す：比 1 組（TABLE.md 順 1 と同じ：「合う」とは言わない）")
    else:
        rr = ratios(d, [(12, 24), (24, 48), (48, 96)])
    if any(v is None for pair in rr.values() for v in (pair[1],) + (() if pair_only else (pair[0],))): return "読めない", lines + ["比が作れない欄（0 か NaN）"]
    ok = lambda p: p[1] >= R1 and (pair_only or p[0] >= R1)
    no = lambda p: p[1] <= R2 and (pair_only or p[0] <= R2)
    for c in COLS: lines.append(f"  {'/'.join(c)}: d1/d2={rr[c][0] if rr[c][0] is None else round(rr[c][0], 3)} d2/d3={round(rr[c][1], 3)}")
    if pair_only and all(ok(rr[c]) for c in COLS): word = "読めない（比 1 組：r2 が全欄 3.3 以上でも「合う」とは言わない。値は記録）"
    elif all(ok(rr[c]) for c in COLS): word = "時間 2 次と合う（この問題・格子 48）"
    elif any(no(rr[c]) for c in COLS): word = "合わない（欄：" + ",".join("/".join(c) for c in COLS if no(rr[c])) + "）" + ("（比 1 組）" if pair_only else "")
    else: word = "読めない"
    if S64 is not None:
        lines.append("標本の比べ：" + sample_read(B, S64, D48, D96, nth, N, d3))
    for m_, dd in runs.items(): hh = load_log(dd)["head"]; lines.append(f"head {m_} 歩：build={hh.get('build')} stop={hh.get('stop')} CASE={hh.get('CASE')} SGM={hh.get('SGM')} WT={hh.get('WT')}（門にしない）")
    lines.append(f"標本の数：1 区間 {nth} 点（記録の頭の NTH/Nc から）。結果には必ず「1 区間 {nth} 点の設定で」と書く（基の方式の測りに数えるかは、ユーザーの答え待ち＝数えるか未定）")
    return word, lines


def sample_read(B, S64, D48, D96, nth, N, d3):
    if gate(S64, N, 48, 64): return "比べられない（64 点の走りが読めない：" + gate(S64, N, 48, 64)[0] + "）"
    x = B.cols(S64, D48, D96); bad = [c for c in COLS if not (x[c] <= d3[c] / 10)]
    return "標本の数で替わらない" if not bad else "標本の数で替わる（欄：" + ",".join("/".join(c) for c in bad) + "）。時間の語は細かい標本の走りで出すが基の設定の値としては読まない"


def same_read(B=None, same_id=None):
    """256 点の同じ答えの確かめ（足し書き 3）は、A の走りと E の読みの結果の番号を引数で受ける。128 点の「合う」（8089672120）は根拠にしない。無ければ値を開かない。"""
    if same_id is not None and (not str(same_id).isdigit() or str(same_id) == "8089672120"): return "開かない", [COUNT_LINE, f"--same256 の値 {same_id!r} は使えない（数字だけの番号で、128 点の 8089672120 ではない）"]
    if not same_id: return "開かない", [COUNT_LINE, "256 点の同じ答えの確かめの番号が無い（128 点の 8089672120 は 256 点の組の根拠にしない）"]
    return f"番号 {same_id} を 256 点の確かめとして引く（中身は確かめない）", [COUNT_LINE]


def g5_read(B, D24, D36, D48, same_id=None):
    pc = pre_check([("格子 24", D24), ("格子 36", D36), ("格子 48", D48)], same_id)
    if pc: return pc
    w, L = _g5_read(B, D24, D36, D48); return w, [COUNT_LINE, STOP_RECORD, f"256 点の同じ答えの確かめ：番号 {same_id}（引数）"] + L


def _g5_read(B, D24, D36, D48):
    nth = NTH_FIXED
    spec = {24: (D24, 24), 36: (D36, 54), 48: (D48, 96)}; lines = []
    for N, (d, M) in spec.items():
        gg = gate(d, N, M, nth, r=1000.)
        if gg: lines.append(f"門 N={N}：" + gg[0])
    if lines: return "読めない", lines
    try: q = {N: B.q(d) for N, (d, _) in spec.items()}
    except NotImplementedError as e: return "読めない", [str(e)]
    bad = []
    for name in ("Q1L", "Q1H", "Q2"):
        for a, b in ((24, 36), (36, 48)):
            ea, eb = q[a][name], q[b][name]; s = math.log(ea / eb) / math.log(b / a) if ea > 0 and eb > 0 else float("nan")
            lines.append(f"  {name} {a}→{b}: 傾き {s:.3f}")
            if math.isnan(s): return "読めない", lines + ["傾きが作れない（0 か NaN）"]
            if not s >= SLOPE: bad.append(f"{name} {a}→{b}")
    return ("この問題で、数値で線を超えた" if not bad else "超えない（" + "、".join(bad) + "）"), lines


# ---- 道具の行（作り物の記録だけ） ----
def mklog(d, N, M, nth, r=1000., done=True, stop_at=None, over=None, bad_w_at=None, ratio=(2.5, 2.9), resid=1e-12, wk=.1, nlast=None, grad=.1, grad_y0=.1, eta=1e-12, nogate=False, extra=None, no_lines=False, cq=.01, over_it=False):
    """実の記録の形（tk.py 24・setups/ta_run.py 26-29）：head に stop・build が無く、歩 0 の rec に bad_w・stop が無く、歩 0 の後に lines の行、各歩の stop は線の行と比べる。"""
    os.makedirs(d, exist_ok=True); Nc = 2 * N // 3; w = open(os.path.join(d, "log"), "w")
    if not nogate:
        with open(os.path.join(d, "gate.jsonl"), "w") as gf:
            for k in range(1, M + 1): gf.write(json.dumps(dict(k=k, grad=grad, grad_y0=grad_y0, eta=eta, m=0., qend=0., kappa=[0., 0.], s=0., st=0., area=0., omega=[0., 0.], gap=[0., 0.])) + "\n")
    w.write(json.dumps(dict(head=dict(N=N, Nc=Nc, M=M, r=r, mmu=100., theta=.08, NTH=nth * Nc, CASE="tgs", WT="mass", WL=1e-3, SGM=.1, R=.26, T=.075, tau=.075 / M))) + "\n")
    last = nlast if nlast is not None else M
    for k in range(0, last + 1):
        rec = dict(k=k, e_L=1., E=1.)
        if k > 0:
            rec.update(ratio=list(ratio), W_kappa=wk, bad_w=1 if k == bad_w_at else 0, resid=resid, stop={"curve": 1e-14, "solve": 1e-12, "theta": 1e-12, "solve_it": 99}, e_GX=1.)
            if over == k: rec["stop"]["theta"] = 1e-9
            if over_it == k: rec["stop"]["solve_it"] = 1e9
            if extra: rec.update(extra)
        w.write(json.dumps(dict(rec=rec)) + "\n")
        if k == 0 and not no_lines: w.write(json.dumps(dict(lines=dict(curve=2.6e-14, solve=9.4e-11, theta=3.7e-11, map=8.9e-16), CQ=cq)) + "\n")
    if stop_at: w.write(json.dumps(dict(stopped=stop_at, bad_w=1)) + "\n")
    elif done and last == M: w.write(json.dumps(dict(done=True)) + "\n")
    w.close()


def mkfake(d, fn, bits, q=None):
    json.dump(dict(c={"|".join(c): fn(c) for c in COLS}, bits=bits, q=q), open(os.path.join(d, "fake.json"), "w"))


def tools():
    tr = lambda *a, **k: time_read(*a, same_id="9", **k); gr = lambda *a, **k: g5_read(*a, same_id="9", **k)
    T = tempfile.mkdtemp(prefix="k1tool_"); B = FakeBackend(); rows = []; P = lambda *a: os.path.join(T, *a)
    def chk(name, got, want): rows.append((name, got == want, got, want))
    def setup(p=2., Mfun=None, nth=256, N=48, mods=None, tag="a", scale=None):
        e = lambda M: (1. / M) ** p
        sc = scale or (lambda c: 1.)
        for M in (12, 24, 48, 96):
            d = P(tag + str(M)); mklog(d, N, M, nth, **((mods or {}).get(M, {}))); mkfake(d, lambda c, M=M: sc(c) * e(M), f"b{M}{tag}")
        d = P(tag + "deep"); mklog(d, N, 48, nth); mkfake(d, lambda c: sc(c) * (e(48) + 1e-3 * (e(48) - e(96))), "deep" + tag)
        return [P(tag + s) for s in ("12", "24", "48", "96", "deep")]
    W = lambda r: r[0].split("（")[0] if r[0] != "読めない" else "読めない"
    r = tr(B, *setup(2., tag="p2"));  chk("T1 2 次の誤差", W(r), "時間 2 次と合う")
    r = tr(B, *setup(1., tag="p1")); chk("T2 1 次の誤差", W(r), "合わない")
    r = tr(B, *setup(1.65, tag="p15"))
    chk("T3 比 2.83〜3.3 の間（p=1.65 は比 3.14）", W(r), "読めない")
    r = tr(B, *setup(2., tag="s12", mods={12: dict(done=False, nlast=7)})); chk("T4 12 歩が止まる：比 1 組で読む", r[0], "読めない（比 1 組：r2 が全欄 3.3 以上でも「合う」とは言わない。値は記録）")
    r = tr(B, *setup(2., tag="s24", mods={24: dict(done=False, nlast=7)})); chk("T5 24 歩が止まる", r[0], "読めない")
    r = tr(B, *setup(2., tag="g1", mods={96: dict(over=5)})); chk("T6a 停止の線の超え", r[0], "読めない")
    r = tr(B, *setup(2., tag="g2", mods={48: dict(bad_w_at=3)})); chk("T6b 外の点", r[0], "読めない")
    r = tr(B, *setup(2., tag="g3", mods={48: dict(ratio=(2.2, 2.9))})); chk("T6c 節点の比", r[0], "読めない")
    r = tr(B, *setup(2., tag="g4", mods={48: dict(eta=1.)})); chk("T6d R/h^4", r[0], "読めない")
    r = tr(B, *setup(2., tag="g7", mods={48: dict(grad_y0=1.2)})); chk("T6g grad_y0 ≥ 1", r[0], "読めない")
    r = tr(B, *setup(2., tag="g8", mods={96: dict(nogate=True)})); chk("T6h gate.jsonl 無し＝未評価", r[0], "読めない")
    ss = setup(2., tag="g5"); mklog(ss[2], 48, 48, 128); chk("T6e 走りの間で NTH が違う（96 歩は 256、48 歩は 128）", tr(B, *ss)[0], "読めない")
    class NoCalls(FakeBackend):
        n = 0
        def cols(self, *a): NoCalls.n += 1; return super().cols(*a)
        def bits_equal(self, *a): NoCalls.n += 1; return super().bits_equal(*a)
        def q(self, *a): NoCalls.n += 1; return super().q(*a)
    NB = NoCalls(); n0 = NoCalls.n
    r = time_read(NB, *setup(2., tag="n128", nth=128), same_id="9"); chk("T6e2 128 点の組（作り物）は差を取る前に読めない（値の欄の計算 0 回）", (r[0], NoCalls.n - n0), ("読めない", 0))
    ss = setup(2., tag="d128"); mklog(ss[4], 48, 48, 128); r = time_read(NB, *ss, same_id="9"); chk("T6e5 床の行の走りだけ 128 点：読めない（計算 0 回）", (r[0], NoCalls.n - n0, any("床の行の走り" in l for l in r[1])), ("読めない", 0, True))
    r = time_read(NB, *setup(2., tag="nid"), same_id=None); chk("T6e6 256 点の確かめの番号が無い：開かない（計算 0 回）", (r[0], NoCalls.n - n0), ("開かない", 0))
    r = time_read(NB, *setup(2., tag="b128"), same_id="8089672120"); chk("T6e9 --same256 に 128 点の番号 8089672120：開かない（計算 0 回）", (r[0], NoCalls.n - n0), ("開かない", 0))
    r = time_read(NB, *setup(2., tag="bxx"), same_id="abc"); chk("T6e10 --same256 が数字でない：開かない（計算 0 回）", (r[0], NoCalls.n - n0), ("開かない", 0))
    g128 = {}
    for N_, M_ in ((24, 24), (36, 54), (48, 96)): g128[N_] = P(f"g128_{N_}"); mklog(g128[N_], N_, M_, 128); mkfake(g128[N_], lambda c: 0, "g", q=dict(Q1L=1., Q1H=1., Q2=1.))
    r = g5_read(NB, g128[24], g128[36], g128[48], same_id="9"); chk("T6e7 G5 も 128 点の組は読めない（計算 0 回）", (r[0], NoCalls.n - n0), ("読めない", 0))
    chk("T6e8 読みの行に「1 区間 256 点の設定で」と、128 点で止まった記録（A 8098919783）が出る（読めない時も）", all(any(x in l for l in r[1]) for x in ("1 区間 256 点の設定で", "格子 24（4 歩目）と格子 36（1 歩目）", "8098919783")), True)
    chk("T6e3 256 点の組（作り物）", tr(B, *setup(2., tag="n256", nth=256))[0].startswith("時間 2 次と合う"), True)
    chk("T6e4 NTH を頭から読んだと出る", any("1 区間 256 点" in l for l in tr(B, *setup(2., tag="n256b", nth=256))[1]), True)
    chk("T6i lines の行が無い", tr(B, *setup(2., tag="nl", mods={24: dict(no_lines=True)}))[0], "読めない")
    chk("T6j CQ が .01 でない", tr(B, *setup(2., tag="cq", mods={24: dict(cq=.1)}))[0], "読めない")
    chk("T6k stop の _it の鍵は線と比べない", tr(B, *setup(2., tag="it", mods={48: dict(over_it=3)}))[0].startswith("時間 2 次と合う"), True)
    chk("T6l 実の形：歩 0 に bad_w・stop が無くても落ちない（progress・gate・DEEP）", progress(P("n256b48"))["ok"], True)
    r = tr(B, *setup(2., tag="g6", mods={96: dict(wk=2.)})); chk("T6f W·κ", r[0], "読めない")
    r = tr(B, *setup(2., tag="nn", scale=lambda c: float("nan") if c == ("T", "I") else 1.)); chk("T7 NaN の欄", r[0], "読めない")
    # 床の行
    fl = setup(2., tag="f1"); mkfake(fl[4], lambda c: (1. / 48) ** 2 + 5 * ((1. / 48) ** 2 - (1. / 96) ** 2), "dd"); chk("T8 床が外れる", tr(B, *fl)[0], "読めない")
    fl = setup(2., tag="f2"); mkfake(fl[4], lambda c: (1. / 48) ** 2, "b48f2"); chk("T9 状態がビットまで同じ＝試していない", tr(B, *fl)[1][-1].startswith("床の行：2 本の状態がビットまで同じ"), True)
    # 標本の比べ
    s = setup(2., tag="m1"); sd = P("m1s64"); mklog(sd, 48, 48, 64); mkfake(sd, lambda c: (1. / 48) ** 2 + 1e-4 * ((1. / 48) ** 2 - (1. / 96) ** 2), "s64")
    chk("T10 標本で替わらない", any("標本の数で替わらない" in l for l in tr(B, *s, sd)[1]), True)
    mkfake(sd, lambda c: (1. / 48) ** 2 + (5. if c == ("2T/3", "H") else 1e-4) * ((1. / 48) ** 2 - (1. / 96) ** 2), "s64b")
    chk("T11 標本で替わる（欄 2T/3/H）", any("標本の数で替わる（欄：2T/3/H）" in l for l in tr(B, *s, sd)[1]), True)
    shutil.rmtree(sd); chk("T12 64 点の走りが無い", any("比べられない" in l for l in tr(B, *s, sd)[1]), True)
    # 同じ答えの確かめ
    chk("S1 256 点の確かめの番号が無ければ開かない（128 点の 8089672120 は根拠にしない）・あれば引く", (same_read()[0], same_read(same_id="77")[0].startswith("番号 77")), ("開かない", True))
    # G5
    g = {}
    for N, M in ((24, 24), (36, 54), (48, 96)): g[N] = P(f"g5_{N}"); mklog(g[N], N, M, 256); mkfake(g[N], lambda c: 0, "g", q=dict(Q1L=N ** -2., Q1H=N ** -2., Q2=N ** -2.))
    chk("G1 傾き 2", gr(B, g[24], g[36], g[48])[0], "この問題で、数値で線を超えた")
    mkfake(g[48], lambda c: 0, "g", q=dict(Q1L=48 ** -2., Q1H=48 ** -1.5, Q2=48 ** -2.)); chk("G2 重い相の傾きが 1.8 未満", gr(B, g[24], g[36], g[48])[0].startswith("超えない（Q1H 36→48"), True)
    mkfake(g[48], lambda c: 0, "g", q=dict(Q1L=0., Q1H=1., Q2=1.)); chk("G3 0 の誤差は傾きが作れない", gr(B, g[24], g[36], g[48])[0], "読めない")
    mklog(g[36], 36, 54, 256, done=False, nlast=3); chk("G4 36 が止まる", gr(B, g[24], g[36], g[48])[0], "読めない")
    # 進み具合（値を見ずに）
    pr = progress(P("s1212")); chk("P1 歩の数・止まり", (pr["ok"], pr["steps"]), (False, 7))
    pr = progress(P("g248")); chk("P2 外の点の歩を言う", pr["bad_w_steps"], [3])
    pr = progress(P("g196")); chk("P3 停止の線の超えの歩を言う", pr["over_line_steps"], [5])
    chk("P4 log が無い", progress(P("nothing"))["ok"], False)
    shutil.rmtree(T)
    bad = 0
    for n, ok, got, want in rows:
        print(("合 " if ok else "外 ") + n + ("" if ok else f"  得 {got!r} 答 {want!r}")); bad += not ok
    print(f"道具の行：{len(rows) - bad}/{len(rows)} が書いた答えと合う"); return bad


def main(a):
    if "--tools" in a: sys.exit(1 if tools() else 0)
    if "--progress" in a:
        for d in a[a.index("--progress") + 1:]: print(json.dumps(progress(d), ensure_ascii=False))
        print("読んだ鍵：", sorted(READ)); return
    if "--open" not in a: print("値を開く命令は --open を付けた時だけ動く。--tools か --progress を使う。"); sys.exit(2)
    B = RealBackend(); i = a.index("--open"); mode = a[i + 1]; ds = a[i + 2:]
    try:
        sid = None
        if "--same256" in ds: k = ds.index("--same256"); sid = ds[k + 1]; ds = ds[:k] + ds[k + 2:]
        if mode == "--time": w, L = time_read(B, *ds, same_id=sid)
        elif mode == "--same": w, L = same_read(B, sid)
        elif mode == "--g5": w, L = g5_read(B, *ds, same_id=sid)
        else: print("未知の形"); sys.exit(2)
    except NotImplementedError as e: w, L = "読めない", [str(e)]
    print(w); [print(l) for l in L]; print("読んだ鍵：", sorted(READ))


sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
if __name__ == "__main__": main(sys.argv[1:])
