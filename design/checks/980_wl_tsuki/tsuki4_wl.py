"""a（0b900995）と b（4924c8c9）を同じ作った入力に当てて、札・語・線の内外・数を比べる。2 本は 1 字も替えない。
WL_KI：流す台本 Y＝f14db4ff と 2 本の写しの木。WL_OKI：空の置き場。WL_OUT：結果の json。
記録は全部「無傷」＝ 流れ 0 の比の 6 欄が毎歩 Infinity の形（P 統括 8173613033）。期待も 8173613033 に合わせた。"""
import os, sys, json, math, copy, collections, time, numpy as np; T0 = time.process_time()
KI, OKI, OUT = (os.environ[k] for k in ("WL_KI", "WL_OKI", "WL_OUT")); sys.path[:0] = [KI + "/design/checks/980_wl_yomi_a", KI + "/design/checks/980_wl_yomi_b"]
import tsukuru4 as K, yomu_wla as A, yomi as B
K.HYOU = __import__("hashlib").sha256(open(os.environ.get("WL_HYOU", KI + "/hyou.md"), "rb").read()).hexdigest(); assert K.HYOU == A.HYOU_SHA == B.HYOU
A.kariru(KI); EV, ANSB, _ = B.shared(KI + "/design/checks/980_dai", KI + "/crest/step"); ANSA = [A.a_kotae(t) for t in np.arange(16)/40]
FUKASA = dict(a=1e-10, a_ans=1e-10, Delta=1e-9, E=1e-8, hazure=1e-7, F_a=1e-12); SA = collections.defaultdict(float)
def sa(k, x, y):
    if x is None or y is None: return
    d = float(np.max(np.abs(np.asarray(x, float) - np.asarray(y, float)))); SA[k] = max(SA[k], d)
sa("a_ans", ANSA, ANSB); sa("a_ans", ANSA, K.ANS)
# ---- 作る a(t)
t = K.TJ; SK = A.atehame(K.ANS[1:], t[1:]); Mx = np.c_[np.exp(SK*t[1:]).real, -np.exp(SK*t[1:]).imag]; C0 = complex(*np.linalg.lstsq(Mx, K.ANS[1:], rcond=None)[0]); rms = lambda x: math.sqrt(np.mean(np.square(x)))
nami = lambda om=0., ga=0.: (C0*np.exp(complex(SK.real*(1 + ga), SK.imag*(1 + om))*t)).real
U1 = np.r_[0., np.cos(11*t[1:] + .4)]; U1 /= rms(U1[1:])
def yon(d=(1.6e-4, 4e-5, 1e-5), b=None): b = nami() if b is None else b; x = {480: b, 240: b + d[2]*U1}; x[120] = x[240] + d[1]*U1; x[60] = x[120] + d[0]*U1; return x
D6 = [f"W_l_48_{p}{s}" for s in ("_60", "_120", "_240", "") for p in "123"]; NA = ["W_l_24_1", "W_l_36_1"] + D6; STEP = lambda n: K.bunkai(n)[2]; WARU = K.EPS*math.sqrt(8*math.pi*K.GAM*K.R)
def dual(name, F): return F*WARU/STEP(name)/2.5      # e_n = 2 dual_s + dual_e（dual_e = dual_s/2）、ほかに g(theta + map) の小さい分
KZ = [0]; DAI = OKI + "/dai"; os.makedirs(DAI)
def basho(): KZ[0] += 1; r = f"{OKI}/r{KZ[0]}"; os.makedirs(r); return r
def yomu(root, name): return A.hashiri(root, name), B.load(f"{root}/{name}", name, EV)
def ippon(name, a=None, F=1e-8, st=True, f=None, g=None):
    r = basho(); K.oku(r, DAI, name, (BASE[name] if a is None else a), dual(name, F), st, f, g); return {name: yomu(r, name)}
BASE = {"W_l_24_1": nami(3e-3, -4e-3) + 1e-4*U1, "W_l_36_1": nami(3e-4, 1e-3)}; [BASE.__setitem__(n, yon()[STEP(n)]) for n in D6]
ZEN = {}; ROOTN = basho(); ROOTJ = basho()
for n in NA:
    K.oku(ROOTJ, DAI, n, BASE[n], dual(n, 1e-8), True)
    ZEN[n] = yomu(ROOTJ, n)
S0D = K.oku_s0(basho()); S0A, S0B = A.yomu_s0(S0D), B.load_s0(S0D); assert S0A[0] == S0B[0]; sa("S0", S0A[1], S0B[1])
def hon(Q, s0=S0A[1]):
    """(a の形, b の形)。形：run 名 -> 札、unit -> 札、kumi"""
    oa = A.hantei({n: Q[n][0] for n in NA}, 2, ("S0_l_48_1", s0), ANSA); ob = B.judge(B.cross({n: copy.deepcopy(Q[n][1]) for n in NA}), ANSB, s0); x, y = {}, {}; px, py = {}, {}
    for n in NA:
        q, w = oa["hashiri"][n], ob["runs"][n]
        x[n] = q["fuda"] if q["fuda"] != "読める" else "行 2" if q["gyou2"] else "行 5" if q.get("atehame") == "収束しない" else {"FAIL": "FAIL 行 4", "内": "内"}.get(q.get("sen11"), "記録")
        y[n] = {"判定不能（行 2）": "行 2", "判定不能（行 5）": "行 5", "FAIL（行 4）": "FAIL 行 4", "線の内": "内", "記録（線は単位で）": "記録"}.get(w["label"], w["label"])
        if n in B.LINE11: px[n] = q.get("sen11_naigai"); l = w.get("line11"); py[n] = None if l is None else "外" if "外" in l.values() else "内"
        yom = q["fuda"] == "読める" and w["state"] == "OK"; T = lambda k: k if yom else k + "（読めない走り）"
        if all(v is not None for v in q["a"]) and "a" in w: sa(T("a"), q["a"], w["a"]); sa(T("E"), q["E"], w.get("E")); sa(T("hazure"), q.get("omega"), w.get("freq_off")); sa(T("hazure"), q.get("gensui"), w.get("decay_off")); sa(T("a0"), q["a0_hazure"], w["a0_off"])
        if q.get("F_a_zenbu") and "F_a" in w: sa(T("F_a"), q["F_a"], w["F_a"]); sa(T("F_a"), q["F_a_nokori"], w["F_sum_part"])
        sa(T("menseki"), q.get("menseki"), w.get("area_drift"))
    for p in "123":
        for i in (1, 2):
            q, w, k = oa["tani"][f"{p}:{i}"], ob["units"][f"10t_pos{p}_d{i}d{i + 1}"], f"{p}:{i}"; x[k] = {"合格": "内", "未達": "FAIL 行 6"}.get(q["go"], q["go"]); y[k] = {"線の内": "内", "FAIL（行 6）": "FAIL 行 6", "判定不能（行 5）": "間", "語を付けない（P 統括へ）": "付けない"}.get(w["label"], w["label"]); px[k], py[k] = q["ryoutan"], w.get("inout")
            D_ = "Delta" if x[k] == y[k] and q["go"] not in ("INVALID", "NOT RUN") else "Delta（読めない単位）"; sa(D_, q["A"], w["delta"][0]); sa(D_, q["B"], w["delta"][1])
            if x[k] == y[k] and q["go"] not in ("INVALID", "NOT RUN") and "F" in w: sa("F", q["F"], w["F"]); w["low"] is not None and sa("hashi", [q["shita"], q["ue"]], [w["low"], w["high"]])
    g = ob["group"]; kk = lambda s: "付けない" if "付けない" in s else s; x["(イ)・G4"], y["(イ)・G4"] = [f"{kk(q['i'])}・{kk(q['G4'])}" for q in (oa, g)]; x["14 本の文"], y["14 本の文"] = oa["kumi"] == "線の内", "sentence" in g
    return x, y, px, py, oa, ob
ROWS = []; wrong = collections.Counter()
def case(kind, what, kw, want=None):
    """kind：正（壊れていない）・壊。want：{単位: 表と決めの札}（書いた物だけ照らす）"""
    x, y, px, py, oa, ob = hon({**ZEN, **kw}); d = {k: (x[k], y[k]) for k in x if x[k] != y[k]}; e = {k: (px[k], py[k]) for k in px if px[k] != py[k]}; r = dict(kind=kind, what=what, ware=d, sankou=e, wake={n: (kw[n][0]["wake"][:3], kw[n][1]["why"][:3]) for n in kw if x[n] != y[n] or x[n] in ("INVALID", "NOT RUN")}, want=want, a_chigau={k: x[k] for k, v in (want or {}).items() if x[k] != v}, b_chigau={k: y[k] for k, v in (want or {}).items() if y[k] != v}, a={k: x[k] for k in x if x[k] not in ("内", "記録")}); ROWS.append(r)
    print(f"{'割' if d else '同'} {len(ROWS):3d} [{kind}] {what}" + ("".join(f"\n      {k}：a {v[0]}／b {v[1]}" for k, v in d.items()) if d else "") + (f"\n      表と違う：a {r['a_chigau']}、b {r['b_chigau']}" if r["a_chigau"] or r["b_chigau"] else "") + (f"\n      読めた量だけの違い {e}" if e else "") + ("".join(f"\n      訳 {n}：a {v[0]}／b {v[1]}" for n, v in r["wake"].items()) if d else ""), flush=True)
def ichi(p, d=(1.6e-4, 4e-5, 1e-5), b=None, F=1e-8, FF=None): x = yon(d, b); o = {}; [o.update(ippon(n, x[STEP(n)], (FF or {}).get(STEP(n), F))) for n in D6 if K.bunkai(n)[1] == p]; return o
exec(open("baai4.py").read())
json.dump(dict(rows=ROWS, sa=dict(SA), fukasa=FUKASA, jitsu=JITSU, ran=RAN), open(OUT, "w"), ensure_ascii=False, indent=1, default=str)
print("\n数の差の最大（幅）："); [print(f"  {k}：{v:.1e}" + (f"（幅 {FUKASA[k]:.0e}）" if k in FUKASA else "")) for k, v in sorted(SA.items())]
c = collections.Counter((r["kind"], bool(r["ware"])) for r in ROWS); print({f"{k[0]}・{'割れ' if k[1] else '一致'}": v for k, v in c.items()}, f"CPU {time.process_time() - T0:.0f} 秒")
