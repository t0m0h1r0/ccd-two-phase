"""段 2 の読みの台本 a（yomu_g7d2a.py）の試し。段 1 の台本 a の試し（791bedce）に、走りの版と --mae の試しを足した物。作った入力と偽の門だけ。走りの名の頭に nise_ を付ける（main の 1 件だけ、名を受け取る口が無いので付かない）。
始めに、本物の門と git の呼び出しを必ず失敗する物に替え、偽の門が呼ばれる事と、断られたら置き場の物を 1 つも開かない事を確かめてから、残りを流す。"""
import copy, contextlib, io, json, math, os, shutil, subprocess, sys, tempfile, numpy as np; HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import importlib.util, yomu_g7d2a as Y, d_g7a as DG
kazu = [0, 0]; HIRAITA = []; sys.addaudithook(lambda e, a: HIRAITA.append(str(a[0])) if e in ("open", "os.listdir", "os.scandir") else None)
def tsuji(na, ok, *w):
    kazu[0 if ok else 1] += 1; ok or print("外れ", na, *w, flush=True)
    if not ok and os.environ.get("G7D2A_HAYAME"):      # kiku の時だけ：1 つ目の外れで終える（時間の節約）
        shutil.rmtree(T, True); "M1" in globals() and shutil.rmtree(M1.HERE_MOTO, True); print(f"試し：通る {kazu[0]}、外れ {kazu[1]}（1 つ目で止めた）", flush=True); os._exit(1)
def dame(*a, **k): raise AssertionError("本物の門か git が呼ばれた")
MON = []
def nise_mon(han, kumi): MON.append((han, kumi)); return "0"*40
def nise_kotowaru(han, kumi): MON.append((han, kumi)); raise Y.open_gate.NotOpen("開かない：偽の門")
Y.open_gate._git = dame; Y.open_gate.require_open = dame; N_ = "nise_"
T = tempfile.mkdtemp(prefix="tmp_y_", dir=HERE); BASE = T + "/base"
E0 = dict(PS_l=3.5e-7, PL_l=2.9e-9, PSe_l=3.5e-5, PS_h=9.6e-5, PL_h=3.7e-8, PSm_l=3.5e-7, PSm_h=9.6e-5); LN = dict(curve=1.7e-11, solve=1.7e-10, theta=6.6e-11, map=8.9e-16)
def moto_E(n):
    k, d, g, M, m, a = Y.kata(n); t = np.arange(M + 1)/M; return E0[f"{k}_{d}"]*np.exp(-2*t) if a else 1e-13*np.sin(9*t + 1)
def tsukuru(d, n, E=None, K=None, hi=None, head={}, rec=None, end=None, moji=None, ugoki=1.2, c=None, nise=N_, npz=True):
    """作った走り 1 本。E = 𝓔′ の列、K = K_n の列（work_e_U で入れる）、hi = 速度の差 ÷ |U| の列、rec(k, a)・end(e)・moji(行の並び) は書き換え"""
    k, dr, g, M, m, a = Y.kata(n); E = moto_E(n) if E is None else np.array(E, float); K = np.zeros(M) if K is None else np.zeros(M) + K; hi = (np.full(M + 1, 1e-3) if a else np.full(M + 1, 1e-12)) if hi is None else np.array(hi, float); c = [int(1.2*g), int(.6*g)] if c is None else list(c); su = 1e-14*np.sin(np.arange(M + 1.)); mi, mo = Y.MU[dr, m]
    h = dict(name=nise + n, kind=k, drop=dr, pos="1", kazu=None, hyou=Y.HYOU, notes={}, ten=256, kn=True, U=[1.2, .6], N=g, Nc=2*g//3, M=M, r=1000. if dr == "l" else .001, WL=.001/1.001 if dr == "l" else 1000./1001., WT="mass", CQ=.01, DEEP=0, rL=.001 if dr == "l" else 1000., rH=1., muL=mi, muH=mo, theta=.08, NTH=256*(2*g//3), SGM=.1, R=.26, center=[.5, .5], T=1., tau=1/M, force=False, load=False, sha256=dict(Y.y_sha())); h.update(head); h = {p: v for p, v in h.items() if v != "KESU"}
    L = [json.dumps(dict(head=h)), json.dumps(dict(lines=LN, CQ=.01))]
    for j in range(M + 1):
        q = dict(k=j, surf_U=su[j], dumax_L=.5*hi[j]*Y.UA, dumax_H=hi[j]*Y.UA)
        if j: q.update(cells=c if j > M//2 else [0, 0], dsurf=0., bad_w=0., E_step=dict(before=1., after=1., visc=0.), stop={p: .5*v for p, v in LN.items()}, kn=dict(before_U=E[j - 1] - su[j - 1], after_U=E[j - 1] - su[j - 1], work_s_U=0., work_e_U=K[j - 1] - (2*E[j - 1] - 2*su[j - 1])*0, sg=.1, mu=3., dA=0., n_pts=0, n_curve=0, L0=1.6, L1=1.6, dual_s=1e-16, dual_e=1e-16))
        if rec: rec(j, q)
        L.append(json.dumps(dict(rec=q), default=float))
    e = dict(done=True, secs=1., E_next=[1., float(E[M] - su[M])]); end and end(e); L.append(json.dumps(e, default=float)); L = moji(L) if moji else L; o = f"{d}/{nise}{n}"; os.makedirs(o); open(o + "/log", "w").write("\n".join(L) + "\n")
    if npz: z = np.exp(2j*np.pi*np.arange(16)/16)*.26 + complex(.5 + ugoki - c[0]/g, .5); np.savez(f"{o}/s_{M:03d}.npz", c1=z, y1=np.zeros(5), cells=np.array(c))
DYO = []
def nise_D(d0, runs, N, M, rho, ga, Rr): DYO.append((os.path.basename(d0), tuple(runs), N, M, rho["L"])); return {n: list(2e-6*np.exp(-np.arange(M + 1.)/M)) for n in runs}
bango = [0]
def moto():
    """段 1 の台本 a（791bedce）を git から別の場所に出して読み込む（--mae に重ねる結果は、この台本の出力だけを受ける）"""
    m = tempfile.mkdtemp(prefix="tmp_moto_", dir=HERE + "/..")
    try:
        for q in ("yomu_g7a.py", "d_g7a.py"): open(f"{m}/{q}", "wb").write(subprocess.run(["git", "-C", Y.ROOT, "show", "791bedceef2a6ce7de33dc721487521ea79ec13e:design/checks/980_g7_yomi_a/" + q], capture_output=True, check=True).stdout)
        s = importlib.util.spec_from_file_location("yomu_g7a", m + "/yomu_g7a.py"); z = importlib.util.module_from_spec(s); s.loader.exec_module(z); z.SHA = {q: __import__("hashlib").sha256(open(f"{m}/{q}", "rb").read()).hexdigest() for q in ("yomu_g7a.py", "d_g7a.py")}; z.HERE_MOTO = m; return z
    except BaseException: shutil.rmtree(m); raise
M1 = moto()
def yomu(kae={}, dan=1, D=nise_D, mae=None, nashi=(), gate=nise_mon, Z=Y):
    """基の組の、kae = {名: 作り方} の走りだけを替えて読む"""
    bango[0] += 1; d = f"{T}/k{bango[0]}"; os.makedirs(d)
    for n in Y.DAN[dan]:
        if n in kae: tsukuru(d, n, **kae[n])
        elif n not in nashi: os.symlink(f"{BASE}/{N_}{n}", f"{d}/{N_}{n}")
    for n in Y.DAN[1] if dan == 2 and mae else ():      # --mae を渡す段 2 は、段 1 の記録の頭も見る。kae に段 1 の名を書けば、--mae を作った時と同じ作りにする
        if n in kae: tsukuru(d, n, **kae[n])
        else: os.symlink(f"{BASE}/{N_}{n}", f"{d}/{N_}{n}")
    r = json.loads(json.dumps(Y.kiyoi(Z.yomu(d, dan, mae, gate, D, N_)), allow_nan=False)); shutil.rmtree(d); return r
def miru(na, n, f, g, hoka="7", wake=None, dan=1, **k):
    """n の札が (f, 行 g)。ほかの走りは、hoka = "7" なら全部 行 7"""
    r = yomu(dan=dan, **k); h = r["hashiri"][n]; ok = (h["fuda"], h["gyou"]) == (f, g) and (wake is None or any(wake in w for w in h["wake"])) and (hoka != "7" or all(q["gyou"] == 7 for p, q in r["hashiri"].items() if p != n)); tsuji(na, ok, h["fuda"], h["gyou"], h["wake"], {p: q["gyou"] for p, q in r["hashiri"].items()}); return r
def kaeru(j, *p, v=None, kesu=False):
    """歩 j の欄 p を v にする（kesu なら消す）"""
    def f(k, a):
        if k != j: return
        for q in p[:-1]: a = a[q]
        if kesu: a.pop(p[-1])
        else: a[p[-1]] = v
    return f
def main():
    for d in (1, 2):
        for n in Y.DAN[d]: tsukuru(BASE, n)
    # ---- 0. 偽の門が使われる事（ほかの全部より先）
    HIRAITA.clear(); w = ""
    try: Y.yomu(BASE, 1, None, nise_kotowaru, nise_D, N_)
    except SystemExit as e: w = str(e)
    if MON != [(Y.HAN, "980-G7-256-dan1")] or "偽の門" not in w or any(T in f for f in HIRAITA): sys.exit("偽の門が使われていないか、断られた後に置き場を開いた：試しを止める")
    tsuji("偽の門が使われ、断られたら 1 つも開かない", True); w = ""
    try: Y.yomu(BASE, 1, None, None, nise_D, N_)
    except AssertionError as e: w = str(e)
    tsuji("門を渡さなければ、本物の門の名を呼ぶ（試しでは必ず失敗）", "本物の門" in w and not any(T in f for f in HIRAITA))
    # ---- 1. 基の組
    r1 = yomu(); tsuji("段 1 の基：4 本とも行 7", all(h["gyou"] == 7 for h in r1["hashiri"].values()) and r1["dan_no_go"] == "全部線の内" and r1["juuyon"]["go"] == "判定不能" and len(r1["juuyon"]["mada"]) == 10 and r1["G7"]["go"] == "判定不能" and "kaite_yoi" not in r1["G7"], r1["fuda"])
    DYO.clear(); r2 = yomu(dan=2); tsuji("段 2 の基：10 本とも行 7", all(h["gyou"] == 7 for h in r2["hashiri"].values()) and len(r2["hashiri"]) == 10, r2["fuda"]); tsuji("D の組：同じ滴・格子・粘性比", sorted(DYO) == sorted([(N_ + "P0_h_36_1", ("PS_h_36_1", "PL_h_36_1"), 36, 720, 1000.), (N_ + "P0_l_36_1", ("PS_l_36_1", "PL_l_36_1"), 36, 720, .001), (N_ + "P0m_l_36_1", ("PSm_l_36_1",), 36, 720, .001), (N_ + "P0m_h_36_1", ("PSm_h_36_1",), 36, 720, 1000.)]), DYO)
    DYO.clear(); yomu(); tsuji("D の組：段 1 は PSe も P0_l_24_1 と", DYO == [(N_ + "P0_l_24_1", ("PS_l_24_1", "PL_l_24_1", "PSe_l_24_1"), 24, 320, .001)], DYO)
    # ---- 2. 段：段 1 を読む時、段 2 の走りを開かない（在っても）
    HIRAITA.clear(); Y.yomu(BASE, 1, None, nise_mon, nise_D, N_); a = {f[len(BASE):].split("/")[1] for f in HIRAITA if f.startswith(BASE + "/")}; tsuji("段 1 だけを開く", a == {N_ + n for n in Y.DAN[1]}, a); MON.clear(); HIRAITA.clear(); Y.yomu(BASE, 2, None, nise_mon, nise_D, N_); a = {f[len(BASE):].split("/")[1] for f in HIRAITA if f.startswith(BASE + "/")}; tsuji("段 2 だけを開き、段 2 の組の名で門を通る", a == {N_ + n for n in Y.DAN[2]} and MON == [(Y.HAN, "980-G7-256-dan2")], a)
    # ---- 3. 段 1 の結果を重ねる
    r1m = yomu(Z=M1); f1 = T + "/dan1.json"; json.dump(r1m, open(f1, "w")); r = yomu(dan=2, mae=f1); tsuji("14 本とも線の内 → G7 は判定不能、書いてよい字だけ", r["juuyon"]["go"] == "全部線の内" and r["G7"]["go"] == "判定不能" and r["G7"].get("kaite_yoi") == "P・Pε・Pμ の 14 本は、全部線の内" and not r["tomeru"])
    e = moto_E("PS_h_36_1"); e[700] = 1.002*e[0]; r = yomu({"PS_h_36_1": dict(E=e)}, dan=2, mae=f1); tsuji("段 2 の 1 本が FAIL → 未達・止める", r["G7"]["go"] == r["juuyon"]["go"] == "未達" and r["tomeru"])
    q = copy.deepcopy(r1m); q["fuda"]["PL_l_24_1"] = "FAIL"; json.dump(q, open(f1, "w")); tsuji("段 1 の FAIL を重ねても未達", yomu(dan=2, mae=f1)["G7"]["go"] == "未達"); q["fuda"]["PL_l_24_1"] = "読めない"; json.dump(q, open(f1, "w")); tsuji("段 1 の「読めない」→ 判定不能", yomu(dan=2, mae=f1)["juuyon"]["go"] == "判定不能")
    q["fuda"]["PL_l_24_1"] = "条件付き"; json.dump(q, open(f1, "w")); r = yomu(dan=2, mae=f1); tsuji("条件付きが混ざる → 14 本は条件付き、G7 は判定不能", r["juuyon"]["go"] == "条件付き" and r["G7"]["go"] == "判定不能" and r["G7"]["jouken"] == ["PL_l_24_1"])
    for na, k in (("別の台本の結果", dict(daihon_sha256={})), ("段が違う", dict(dan=2)), ("別の紙", dict(hyou="0"))):      # 重ねる前の照らし
        json.dump({**r1m, **k}, open(f1, "w"))
        try: yomu(dan=2, mae=f1); ok = False
        except SystemExit: ok = True
        tsuji("重ねない：" + na, ok)
    # ---- 4. 線 12
    PS, PL, P0, F, H = "PS_l_24_1", "PL_l_24_1", "P0_l_24_1", "FAIL", "達成済み"
    def E12(j, x, n=PS): e = moto_E(n); e[j] = x*e[0]; return e
    for na, j, x, f, g in (("途中 1.002", 100, 1.002, F, 5), ("途中 1.0005", 100, 1.0005, H, 7), ("1 歩め 1.00101", 1, 1.00101, F, 5), ("1 歩め 1.00099", 1, 1.00099, H, 7), ("最後（E_next）1.002", 320, 1.002, F, 5), ("最後（E_next）1.0005", 320, 1.0005, H, 7)):
        r = miru("線 12 " + na, PS, f, g, kae={PS: dict(E=E12(j, x))}); s = r["hashiri"][PS]["sen"]["12"]; tsuji("線 12 の pass と worst " + na, s["pass"] == (f == H) and abs(s["worst"] - x) < 1e-9 and (f == H or s["soto_k"] == [j]), s)
    k = 9e-5/320; x = 1.001 + 9e-5*100/320; miru("線 12 の許し ΣK_n（k = 100 の内）", PS, H, 7, kae={PS: dict(E=E12(100, x - 2e-7), K=k*E0["PS_l"])}); miru("線 12 の許し ΣK_n（k = 100 の外。1 歩先の K は足さない）", PS, F, 5, kae={PS: dict(E=E12(100, x + 2e-7), K=k*E0["PS_l"])}); miru("線 12 は無しの走りに当てない", P0, H, 7, kae={P0: dict(E=np.linspace(1e-13, 0, 321)*np.r_[1, np.full(320, 2.)])})
    # ---- 5. 行 4・線 13・行 3
    for x, f, g in ((1.01, "読めない", 4), (.99, H, 7)): miru(f"行 4：ΣK_n が線の {x} 倍", PL, f, g, kae={PL: dict(K=x*E0["PL_l"]/1e4/320)})
    miru("行 4 は無しの走りに当てない", P0, H, 7, kae={P0: dict(K=1e-10)})
    for j in (0, 77, 320):
        for x, f, g in ((1.01e-9, F, 5), (.99e-9, H, 7)): v = np.full(321, 1e-12); v[j] = x; r = miru(f"線 13：歩 {j} で {x}", P0, f, g, kae={P0: dict(hi=v)}); s = r["hashiri"][P0]["sen"]["13"]; tsuji(f"線 13 の worst：歩 {j} {x}", abs(s["worst"]/x - 1) < 1e-12 and s["k"] == j and s["pass"] == (g == 7))
    v = np.full(321, 1e-12); r = miru("線 13：軽い相だけの外れ", P0, F, 5, kae={P0: dict(rec=kaeru(9, "dumax_L", v=1.01e-9*Y.UA))}); miru("線 13 は乱れつきに当てない", PS, H, 7, kae={PS: dict(hi=np.full(321, .5))})
    for x, g in ((1.01, 3), (.99, 7)): e = moto_E(P0); e[50] = -x*E0["PL_l"]/1000; r = miru(f"行 3：無しの 𝓔′ に負の大きい値（境の {x} 倍）", PL, "試しにならない" if g == 3 else H, g, kae={P0: dict(E=e)})
    e = moto_E(P0); e[320] = 1.01*E0["PL_l"]/1000; miru("行 3：無しの最大が終わりの欄", PL, "試しにならない", 3, kae={P0: dict(E=e)})
    for n in (PS, P0):
        for x, f, g in ((.9999, "試しにならない", 3), (1.0001, H, 7)): miru(f"行 3：{n} の動き {x}", n, f, g, kae={n: dict(ugoki=x)})
    miru("行 3 は行 5 より先（外れは注意に残る）", PS, "試しにならない", 3, kae={PS: dict(ugoki=.5, E=E12(9, 1.1))}); r = yomu({PS: dict(ugoki=.5, E=E12(9, 1.1))}); tsuji("隠れた線 12 の外れを書く", any("線 12 の外" in c for c in r["hashiri"][PS]["chuui"]) and r["hashiri"][PS]["P_toukatsu_he"])
    # ---- 6. 行 6
    t = np.arange(321)/320; up = E0["PS_l"]*(1 + 5e-4*t); miru("行 6：終わりでずっと増える", PS, "条件付き", 6, kae={PS: dict(E=up)}); e = up.copy(); e[281] = e[280]; miru("行 6：1 つでも増えない差が在れば行 7", PS, H, 7, kae={PS: dict(E=e)}); e = up.copy(); e[239] = e[240]*1.0001; miru("行 6：k = 240 より前の減りは見ない", PS, "条件付き", 6, kae={PS: dict(E=e)}); e = up.copy(); e[240] = e[241]; miru("行 6：k = 240→241 の差は見る", PS, H, 7, kae={PS: dict(E=e)})
    e = np.where(t < .5, 1 - t, .5 + .4*(t - .5))*E0["PS_l"]; miru("行 6：増えても始めより小さければ行 7", PS, H, 7, kae={PS: dict(E=e)}); miru("行 6：無しの走りにも当てる", P0, "条件付き", 6, kae={P0: dict(E=1e-13*(1 + t))}); r = yomu({PS: dict(E=up)}); tsuji("条件付きの段の語", r["dan_no_go"] == "条件付き")
    # ---- 7. 線 15・外の点
    for p in Y.TOMARU:
        for x, f, g in ((1.0001, F, 2), (1., H, 7)): miru(f"線 15：stop.{p} が線の {x} 倍", PS, f, g, kae={PS: dict(rec=kaeru(200, "stop", p, v=x*LN[p]))})
    r = miru("外の点", P0, F, 2, kae={P0: dict(rec=kaeru(320, "bad_w", v=1e-20))}); tsuji("線 15 の pass と worst", r["hashiri"][P0]["sen"]["15"]["pass"] is False and abs(r["hashiri"][PS]["sen"]["15"]["worst"] - .5) < 1e-12 and r["hashiri"][PS]["sen"]["15"]["pass"] is True)
    E12_ = lambda n: (lambda e: (e.__setitem__(100, 1.1*e[0]), e)[1])(moto_E(n))
    # ---- 8. died・有限でない数・壊れた記録・頭の違い（読みの順）
    shinu = lambda j, k="solve": lambda L: L[:3 + j] + [json.dumps(dict(died=j + 1, why=f"RuntimeError: stop line not reached: {k}"))]; nashi = "比べる無しの走り"
    r = miru("died：後の欄が無くても FAIL", PS, F, 2, wake="RuntimeError", kae={PS: dict(moji=shinu(2), npz=False)}); tsuji("died → 段も G7 も未達、止める", r["G7"]["go"] == r["dan_no_go"] == "未達" and r["tomeru"] and r["hashiri"][PS]["tomatta"]["k"] == 3); miru("died：1 歩めで", PS, F, 2, kae={PS: dict(moji=shinu(0), npz=False)}); miru("died：最後の歩（rec はそろう）", PS, F, 2, kae={PS: dict(moji=shinu(320))})
    miru("died ＋ 欄が欠ける", PS, F, 2, kae={PS: dict(moji=shinu(5), rec=kaeru(3, "kn", "mu", kesu=True))}); miru("died ＋ 壊れた行", PS, F, 2, kae={PS: dict(moji=lambda L: L[:9] + ['{"rec": {"k": 7, "surf'] + [L[9]] + [shinu(9)(L)[-1]])}); miru("died の行そのものが壊れた", PS, F, 2, kae={PS: dict(moji=lambda L: L[:9] + ['{"died": 8, "why": "Runt'])}); miru("died ＋ 頭が無い", PS, F, 2, kae={PS: dict(moji=lambda L: shinu(9)(L)[1:])}); miru("died ＋ 頭に ten が無い", PS, F, 2, kae={PS: dict(moji=shinu(9), head=dict(ten="KESU"))}); miru("died ＋ done", PS, F, 2, kae={PS: dict(moji=lambda L: L + ['{"died": 320, "why": "x"}'])}); r = miru("died ＋ 頭の設定の違い", PS, F, 2, wake="SGM", kae={PS: dict(moji=shinu(9), head=dict(SGM=.2))}); tsuji("頭の設定の違い（FAIL でも）→ 組の語を付けない", r["dan_no_go"] is r["juuyon"]["go"] is r["G7"]["go"] is None and r["settei_chigai"] == [PS] and r["hashiri"][PS]["P_toukatsu_he"], r["G7"]); r = miru("NaN ＋ 頭の設定の違い", PS, F, 2, wake="SGM", kae={PS: dict(rec=kaeru(9, "surf_U", v=math.nan), head=dict(SGM=.2))}); tsuji("同（NaN）→ 組の語を付けない", r["G7"]["go"] is None); r = miru("done も died も無い ＋ 頭の設定の違い → INVALID", PS, "INVALID", 1, wake="SGM", kae={PS: dict(moji=lambda L: L[:90], npz=False, head=dict(SGM=.2))}); tsuji("同（途中）→ 組の語を付けない", r["G7"]["go"] is None); r = yomu({P0: dict(head=dict(SGM=.2)), PL: dict(E=E12_(PL))}); tsuji("無しの走りの頭の設定の違い → 比べる走りも INVALID、ほかの超えが在っても語は付けない、始めない", set(r["fuda"].values()) == {"INVALID"} and r["G7"]["go"] is None and r["hajimenai"] and r["koe_no_hashiri"] == [PL], r["fuda"])
    for p, v in (("ten", 64), ("hyou", "751e6b916381969b827a81363010d22032bec4177f373a34e8df2e188a32e390")):
        r = miru(f"{p} 違い", PS, "INVALID", 1, wake=p, kae={PS: dict(head={p: v})}); tsuji(f"{p} 違い：値を書かず P 統括へ", "kurabe" not in r["hashiri"][PS] and r["hashiri"][PS]["P_toukatsu_he"]); r = miru(f"{p} 違い ＋ died → INVALID が先", PS, "INVALID", 1, wake="died も在る", kae={PS: dict(head={p: v}, moji=shinu(9))}); miru(f"{p} 違い ＋ NaN → INVALID が先", PS, "INVALID", 1, kae={PS: dict(head={p: v}, rec=kaeru(9, "surf_U", v=math.nan))}); r = yomu({P0: dict(head={p: v})}); tsuji(f"無しの走りの {p} 違い → 比べる走りも INVALID", all(h["fuda"] == "INVALID" for h in r["hashiri"].values()))
    for na, k in (("ten が無い", dict(ten="KESU")), ("ten が真偽値", dict(ten=True)), ("U が無い", dict(U="KESU")), ("r が無い", dict(r="KESU")), *((p + " が無い", {p: "KESU"}) for p in Y.HOUSHIKI)): r = miru("頭の欠け：" + na, PS, "INVALID", 1, kae={PS: dict(head=k)}); tsuji("頭の欠けは設定の違いでない：" + na, r["G7"]["go"] == "判定不能" and not r["settei_chigai"])
    for na, k in (("N", dict(N=36)), ("M", dict(M=321)), ("NTH", dict(NTH=1024)), ("粘性", dict(muH=.02)), ("密度", dict(rL=1.)), ("密度比 r", dict(r=1e6)), ("密度比 r が逆", dict(r=.001)), ("重み WL", dict(WL=.5)), ("theta", dict(theta=.1)), ("WT", dict(WT="half")), ("CQ", dict(CQ=.005)), ("DEEP", dict(DEEP=1)), ("U", dict(U=[1.2, .5])), ("名", dict(name="nise_PL_l_24_1")), ("kn", dict(kn=False)), ("試しの数", dict(kazu={"file": "x"})), ("力", dict(force=True))): r = miru("頭の設定の違い：" + na, PS, "INVALID", 1, wake="設定", kae={PS: dict(head=k)}); tsuji("組の語を付けない：" + na, r["dan_no_go"] is r["juuyon"]["go"] is r["G7"]["go"] is None and "kaite_yoi" not in r["G7"])
    r = yomu({PS: dict(head=dict(ten=64, NTH=1024))}); tsuji("64 点の走り（ten と NTH）：INVALID、語は判定不能", r["fuda"][PS] == "INVALID" and r["G7"]["go"] == "判定不能")
    for na, k in (("before_U", ("kn", "before_U")), ("surf_U", ("surf_U",)), ("work_e_U", ("kn", "work_e_U")), ("n_pts", ("kn", "n_pts")), ("visc", ("E_step", "visc")), ("dsurf", ("dsurf",)), ("dumax_H", ("dumax_H",)), ("stop.map", ("stop", "map")), ("bad_w", ("bad_w",))):
        miru(f"NaN：{na}（died なし）", PS, F, 2, wake="有限でない", kae={PS: dict(rec=kaeru(100, *k, v=math.nan))}); miru(f"欠け：{na}", PS, "INVALID", 1, kae={PS: dict(rec=kaeru(100, *k, kesu=True))})
    for p in ("dual_s", "L0"): miru(f"記録だけの欄 {p}：NaN", PS, "INVALID", 1, wake=p, kae={PS: dict(rec=kaeru(100, "kn", p, v=math.nan))}); miru(f"記録だけの欄 {p}：欠け", PS, "INVALID", 1, wake=p, kae={PS: dict(rec=kaeru(100, "kn", p, kesu=True))})
    for p in ("L0", "L1"): miru(f"無しの走りの {p} の欠けは数えない", P0, H, 7, kae={P0: dict(rec=kaeru(100, "kn", p, kesu=True))}); miru(f"無しの走りの {p} の NaN は数えない", P0, H, 7, kae={P0: dict(rec=kaeru(100, "kn", p, v=math.nan))})
    miru("無しの走りの dual_s の欠けは数える（残りの和）", P0, "INVALID", 1, kae={P0: dict(rec=kaeru(100, "kn", "dual_s", kesu=True))})
    miru("inf：E_next", PS, F, 2, kae={PS: dict(end=lambda e: e.update(E_next=[1., math.inf]))}); miru("欠け：E_next", PS, "INVALID", 1, kae={PS: dict(end=lambda e: e.pop("E_next"))}); miru("NaN ＋ ほかの欄の欠け", PS, F, 2, kae={PS: dict(rec=lambda k, a: (kaeru(100, "surf_U", v=math.nan)(k, a), kaeru(50, "kn", "mu", kesu=True)(k, a)))}); miru("NaN ＋ done なし", PS, F, 2, kae={PS: dict(rec=kaeru(9, "dumax_L", v=-math.inf), moji=lambda L: L[:30])}); miru("NaN が抜けた歩の後の、読めた行", PS, F, 2, kae={PS: dict(rec=kaeru(100, "surf_U", v=math.nan), moji=lambda L: L[:50] + L[51:200])}); miru("真偽値の欄は欠け", PS, "INVALID", 1, kae={PS: dict(rec=kaeru(9, "kn", "mu", v=True))}); r = miru("NaN：無しの走り", P0, F, 2, hoka="", kae={P0: dict(rec=kaeru(9, "surf_U", v=math.nan))}); tsuji("無しの走りの 𝓔′ が NaN → 比べる走りは INVALID", r["hashiri"][PS]["fuda"] == "INVALID")
    miru("壊れた行（途中の字切れ）", PS, "INVALID", 1, wake="壊れた行", kae={PS: dict(moji=lambda L: L[:50] + [L[50][:40]] + L[51:])}); miru("壊れた行（知らない種類）", PS, "INVALID", 1, kae={PS: dict(moji=lambda L: L[:5] + ['{"x": 1}'] + L[5:])}); miru("歩が 1 つ抜けた", PS, "INVALID", 1, kae={PS: dict(moji=lambda L: L[:50] + L[51:])}); miru("最後の歩が無い（done は在る）", PS, "INVALID", 1, wake="行のはず", kae={PS: dict(moji=lambda L: L[:-2] + L[-1:])}); miru("resumed・paused の行は壊れと見ない", PS, H, 7, kae={PS: dict(moji=lambda L: L[:50] + ['{"paused": 47, "secs": 1.0}', '{"resumed": 47}'] + L[50:])}); miru("空の記録", PS, "NOT RUN", None, kae={PS: dict(moji=lambda L: [])}); miru("lines の行が無い", PS, "INVALID", 1, kae={PS: dict(moji=lambda L: L[:1] + L[2:])}); miru("lines が NaN", PS, F, 2, kae={PS: dict(moji=lambda L: [L[0], L[1].replace("8.9e-16", "NaN")] + L[2:])}); miru("書きかけの行で終わる（done なし）", PS, "NOT RUN", None, kae={PS: dict(moji=lambda L: L[:90] + [L[90][:33]], npz=False)}); miru("書きかけの done", PS, "NOT RUN", None, kae={PS: dict(moji=lambda L: L[:-1] + ['{"done": tr'])}); miru("頭も無い、done も無い（頭の 1 行目が読めない：8190009453 の 3）", PS, "INVALID", 1, kae={PS: dict(moji=lambda L: L[2:9], npz=False)})
    # ---- 8a. 壊れた行の中の有限でない数（P 統括 8171322057）
    kowasu = lambda ji: (lambda L: L[:-1] + [ji] + L[-1:], lambda L: L[:60] + [ji])
    for ji, na in (('{"rec": {"k": 321, "dumax_L": NaN, "du', "dumax_L"), ('{"rec": {"k": 58, "stop": {"theta": Infinity, "ma', "stop.theta"), ('{"rec": {"kn": {"dA": -Infinity', "dA が行の終わり"), ('{"done": true, "E_next": [1.0, NaN', "E_next の 2 つめ")):
        for m, d in zip(kowasu(ji), ("done あり", "done なし")): miru(f"壊れた行の中の NaN：{na}（{d}）→ FAIL", PS, F, 2, wake="壊れた行", kae={PS: dict(moji=m)})
    miru("壊れた行の中の NaN ＋ ten 違い → INVALID", PS, "INVALID", 1, kae={PS: dict(head=dict(ten=64, NTH=1024), moji=kowasu('{"rec": {"surf_U": NaN,')[0])})
    for ji, na in (('rf_U": NaN, "dumax_L": 1.0}}', "名の頭が切れた"), ('NaN, 1.0]}', "名が無い"), ('{"rec": {"k": 58, "surf_U" NaN', "コロンが無い")):
        for m, d, f, g in zip(kowasu(ji), ("done あり", "done なし"), ("INVALID", "NOT RUN"), (1, None)): r = miru(f"欄の名が決まらない切れ端：{na}（{d}）", PS, f, g, wake="欄の名が決まらない", kae={PS: dict(moji=m)}); h = r["hashiri"][PS]; tsuji(f"同：行の字を並べ、P へ {na}（{d}）", h["kirehashi"][0]["ji"] == ji and h["P_toukatsu_he"] and not r["tomeru"])
    for ji, na in (('{"rec": {"kn": {"L0": NaN, "L1', "L0"), ('{"rec": {"kin_U": NaN, "x', "kin_U"), ('{"rec": {"mom": [1.0, NaN', "mom の並び"), ('{"rec": {"curve": [[NaN, 1.0', "曲線の係数の並び"), ('{"done": true, "E_next": [NaN, 1.0', "E_next の 1 つめ")):
        for m, f, g in zip(kowasu(ji), ("INVALID", "NOT RUN"), (1, None)): r = miru(f"壊れた行の中の NaN：線に使わない {na} → {f}", PS, f, g, kae={PS: dict(moji=m)}); tsuji(f"同：注意に書く {na}", any("線に使わない欄" in c for c in r["hashiri"][PS]["chuui"]) and not r["hashiri"][PS]["kirehashi"])
    for na, k, v in (("surf_U の NaN", ("surf_U",), True), ("work_e_U の NaN", ("kn", "work_e_U"), True), ("stop.map の NaN", ("stop", "map"), False), ("bad_w の NaN", ("bad_w",), False)): r = miru(f"線 15 の pass：{na}", PS, F, 2, kae={PS: dict(rec=kaeru(100, *k, v=math.nan))}); tsuji(f"同：{na} → {v}", r["hashiri"][PS]["sen"]["15"]["pass"] is v)
    r = yomu({PS: dict(rec=kaeru(100, "stop", "map", kesu=True))}); tsuji("線 15 の pass：stop の欄の欠け → 偽", r["hashiri"][PS]["sen"]["15"]["pass"] is False); r = yomu({PS: dict(rec=kaeru(100, "kn", "mu", kesu=True))}); tsuji("線 15 の pass：ほかの欄の欠けでは替わらない", r["hashiri"][PS]["sen"]["15"]["pass"] is True)
    for p, v in (("theta", .1), ("WT", "half"), ("CQ", .005), ("DEEP", 1)):
        for na, k in (("died", dict(moji=shinu(9))), ("NaN", dict(rec=kaeru(9, "surf_U", v=math.nan)))): r = miru(f"{na} ＋ {p} の違い → FAIL、組の語は付けない", PS, F, 2, wake=p, kae={PS: dict(head={p: v}, **k)}); tsuji("同", r["dan_no_go"] is r["juuyon"]["go"] is r["G7"]["go"] is None and r["settei_chigai"] == [PS])
    # ---- 8b. 超えを並べる（P 統括 8170934305）
    KO = lambda r, n: [(x["sen"], x["k"], x["ran"]) for x in r["hashiri"][n]["koe"]]; kesu = kaeru(50, "kn", "mu", kesu=True); futatsu = lambda *f: lambda k, a: [g(k, a) for g in f]
    for na, k, w, n in (("停止の線", dict(rec=kaeru(100, "stop", "theta", v=1.)), ("15", 100, "stop.theta"), PS), ("外の点", dict(rec=kaeru(100, "bad_w", v=1e-9)), ("15", 100, "bad_w"), PS), ("線 12", dict(E=E12_(PS)), ("12", 100, "𝓔′"), PS), ("線 13", dict(rec=kaeru(100, "dumax_H", v=1e-6)), ("13", 100, "dumax_H ÷ |U|"), P0)):
        g = k.get("rec", lambda k, a: None); hoka = "7" if n == PS else ""
        r = miru(f"done ＋ 欠け ＋ {na}の超え → INVALID で並べる", n, "INVALID", 1, hoka="", wake="の超え", kae={n: {**k, "rec": futatsu(g, kesu)}}); h = r["hashiri"][n]; tsuji(f"同：超えの並び {na}", KO(r, n) == [w] and r["hajimenai"] and not r["tomeru"] and r["koe_no_hashiri"] == [n] and h["P_toukatsu_he"] and h["koe"][0]["chi"] > h["koe"][0]["sen_no_chi"] and r["G7"]["go"] == "判定不能", h["koe"])
        r = miru(f"done なし ＋ {na}の超え → NOT RUN で並べる", n, "NOT RUN", None, hoka="", wake="の超え", kae={n: {**k, "moji": lambda L: L[:110] + [L[110][:20]], "npz": False}}); tsuji(f"同：超えの並び {na}（途中）", KO(r, n) == [w] and r["hajimenai"] and not r["tomeru"] and r["hashiri"][n]["P_toukatsu_he"], KO(r, n))
    r = yomu({PS: dict(moji=lambda L: L[:110], npz=False)}); tsuji("超えの無い NOT RUN は、止める字も始めない字も出さない", not r["hajimenai"] and not r["tomeru"] and not r["hashiri"][PS]["P_toukatsu_he"]); r = miru("抜けた歩の後の、読めた行の超え", PS, "INVALID", 1, wake="stop.map", kae={PS: dict(rec=kaeru(200, "stop", "map", v=1.), moji=lambda L: L[:50] + L[51:])}); tsuji("同：歩の番号", KO(r, PS) == [("15", 200, "stop.map")])
    r = miru("頭が違う ＋ 超え：INVALID で並べ、始めない", PS, "INVALID", 1, kae={PS: dict(head=dict(ten=64, NTH=1024), rec=kaeru(9, "stop", "map", v=1.))}); tsuji("同", r["hajimenai"] and KO(r, PS) == [("15", 9, "stop.map")]); r = miru("done ＋ 停止の線の超え ＋ D が出せない → INVALID", PS, "INVALID", 1, wake="stop.map", kae={PS: dict(rec=kaeru(9, "stop", "map", v=1.))}, D=lambda *a: {**nise_D(*a), PS: DG.Kake("無い")}); e = E12_(PS); e[320] = 2*e[0]; r = miru("線 12 の外の歩が全部 koe に在る", PS, F, 5, kae={PS: dict(E=e, K=1e-6*e[0]/320)}); tsuji("同：sen の歩と同じ", [x[1] for x in KO(r, PS)] == r["hashiri"][PS]["sen"]["12"]["soto_k"] == [100, 320] and r["tomeru"] and r["hajimenai"])
    q = yomu({PS: dict(rec=futatsu(kaeru(9, "stop", "map", v=1.), kesu))}, Z=M1); json.dump(q, open(f1, "w")); r = yomu({PS: dict(rec=futatsu(kaeru(9, "stop", "map", v=1.), kesu))}, dan=2, mae=f1); tsuji("段 1 の、超えの在る INVALID を重ねる → 始めない", r["hajimenai"] and r["koe_no_hashiri"] == [PS] and r["juuyon"]["go"] == "判定不能"); json.dump(yomu({PS: dict(head=dict(SGM=.2))}, Z=M1), open(f1, "w")); r = yomu({PS: dict(head=dict(SGM=.2))}, dan=2, mae=f1); tsuji("段 1 の頭の設定の違いを重ねる → 14 本と G7 の語を付けない", r["juuyon"]["go"] is r["G7"]["go"] is None and r["dan_no_go"] == "全部線の内")
    def niban(d, n, k, c): z = np.exp(2j*np.pi*np.arange(16)/16)*.26 + .5; np.savez(f"{d}/{N_}{n}/s_{k:03d}.npz", c1=z, y1=np.zeros(5), cells=np.array(c))
    for na, c, f in (("合う", [0, 0], H), ("違う", [1, 0], "INVALID")): d = f"{T}/c_{na}"; [tsukuru(d, n) for n in Y.DAN[1]]; niban(d, PS, 7, c); r = json.loads(json.dumps(Y.kiyoi(Y.yomu(d, 1, None, nise_mon, nise_D, N_)))); tsuji(f"途中の歩の状態と記録の cells が{na}", r["fuda"][PS] == f and r["fuda"][PL] == H, r["hashiri"][PS]["wake"]); shutil.rmtree(d)
    miru("走りの間の cells の違いは数えない", PS, H, 7, kae={PS: dict(c=[30, 15])})
    # ---- 9. 欠けた走り・途中の走り・状態
    r = yomu(nashi=(P0,)); tsuji("無しの走りが無い → NOT RUN、比べる 3 本は INVALID", r["fuda"] == {P0: "NOT RUN", PS: "INVALID", PL: "INVALID", "PSe_l_24_1": "INVALID"} and r["dan_no_go"] == "判定不能", r["fuda"]); r = yomu(nashi=(PL,)); tsuji("乱れつきが 1 本無い → NOT RUN、ほかは読む", r["fuda"][PL] == "NOT RUN" and r["fuda"][PS] == H and r["dan_no_go"] == "判定不能"); r = yomu(nashi=Y.DAN[1]); tsuji("段が丸ごと無い → 全部 NOT RUN", set(r["fuda"].values()) == {"NOT RUN"} and r["G7"]["go"] == "判定不能")
    miru("途中まで（done も died も無い）→ NOT RUN", PS, "NOT RUN", None, kae={PS: dict(moji=lambda L: L[:100], npz=False)}); r = yomu({P0: dict(moji=shinu(9), npz=False)}); tsuji("無しの走りが died → FAIL、比べる 3 本は INVALID、未達", r["fuda"] == {P0: F, PS: "INVALID", PL: "INVALID", "PSe_l_24_1": "INVALID"} and r["G7"]["go"] == "未達" and any(nashi in w for w in r["hashiri"][PS]["wake"]), r["fuda"])
    v = np.full(321, 1e-12); v[3] = 2e-9; r = yomu({P0: dict(hi=v)}); tsuji("無しの走りが線 13 の外でも、終わっていれば比べる", r["fuda"][P0] == F and r["fuda"][PS] == H); miru("終わりの状態が無い", PS, "INVALID", 1, wake="状態 320", kae={PS: dict(npz=False)}); miru("終わりの状態の cells が記録と違う", PS, "INVALID", 1, kae={PS: dict(rec=kaeru(320, "cells", v=[1, 1]))}); r = yomu({PS: dict(npz=False, E=E12(9, 1.1))}); tsuji("INVALID に隠れた線 12 の外れを書く", r["fuda"][PS] == "INVALID" and any("線 12 の超え" in c for c in r["hashiri"][PS]["wake"]) and r["hajimenai"])
    D1 = lambda x: lambda *a: {**nise_D(*a), PS: x}; miru("D が出せない → INVALID", PS, "INVALID", 1, wake="D(t)", D=D1(DG.Kake("状態 7 が無い"))); miru("状態に有限でない数 → 記録の欠け", PS, "INVALID", 1, D=D1(DG.HiYuugen("状態 7"))); miru("D が途中まで → INVALID", PS, "INVALID", 1, D=D1([1., 2.])); miru("D の比が大きくても線は無い", PS, H, 7, D=D1(list(1 + np.arange(321.))))
    # ---- 10. 式：でたらめな欄と、別に書いた和（二重の輪）
    rng = np.random.default_rng(7); M = 320; e = E0["PS_l"]*np.exp(-3*np.arange(321)/320)*(1 + .01*rng.standard_normal(321)); e[0] = E0["PS_l"]; e[300:] *= 3; R = []
    def zure(k, a):
        if k: a.update(dsurf=1e-9*rng.standard_normal()); a["E_step"]["visc"] = 1e-9*rng.random(); a["kn"].update(after_U=a["kn"]["before_U"] + 1e-11*rng.standard_normal(), work_s_U=1e-15*rng.standard_normal(), work_e_U=1e-15*rng.standard_normal(), dA=1e-15*rng.standard_normal(), mu=.385, n_pts=80000 + k, n_curve=1200 + k, L0=1.6 + 1e-9*rng.standard_normal(), L1=1.6 + 1e-9*rng.standard_normal(), dual_s=1e-14*rng.random(), dual_e=1e-14*rng.random())
        R.append(copy.deepcopy(a))
    r = yomu({PS: dict(E=e, rec=zure)}); h = r["hashiri"][PS]; g = h["kiroku"]; k = [q.get("kn") for q in R]
    KK = [(abs(k[j]["before_U"]) + k[j]["after_U"] + abs(R[j]["dsurf"]) + abs(R[j]["E_step"]["visc"]))*(k[j]["n_pts"] + 2*k[j]["n_curve"])/2**53 + 2*abs(k[j]["work_s_U"]) + abs(k[j]["work_e_U"]) + abs(.1*k[j]["mu"]*k[j]["dA"]) for j in range(1, M + 1)]; same = lambda a, b, tol=1e-9: abs(a - b) <= tol*abs(b)
    tsuji("ΣK_n の式", same(g["ΣK_n"], math.fsum(KK)) and same(h["kurabe"]["SK"][7], math.fsum(KK[:7])), g["ΣK_n"], math.fsum(KK)); tsuji("𝓔′ の列", all(same(a, b) for a, b in zip(h["kurabe"]["E"], e)))
    b = max((e[y] - e[x] - math.fsum(KK[x:y]), x, y) for x in range(M) for y in range(x + 1, M + 1)); q = g["戻り"]; tsuji("戻り（二重の輪と同じ組）", (q["j"], q["k"]) == b[1:] and same(q["sa"], b[0]) and same(q["warE0"], b[0]/e[0]) and same(q["warEj"], b[0]/e[b[1]]), q, b)
    en = e[M] - R[M]["surf_U"]; z = [k[j + 1]["before_U"] - k[j]["after_U"] + .1*(k[j + 1]["L0"] - k[j]["L1"]) for j in range(1, M)] + [en - k[M]["after_U"]]; q = g["継ぎ目の足しの和 ÷ 𝓔′(0)"]; tsuji("継ぎ目の和", same(q["wa"], math.fsum(z)/e[0], 1e-6) and same(q["sei_no_wa"], math.fsum(x for x in z if x > 0)/e[0], 1e-6), q)
    z = math.fsum(2*k[j]["dual_s"] + k[j]["dual_e"] + math.sqrt(1.*R[j]["E_step"]["visc"]/((1/320)*.01))*(R[j]["stop"]["theta"] + R[j]["stop"]["map"]) for j in range(1, M + 1)); tsuji("残りの和 Σe_n", same(g["残りの和 Σe_n"], z), g["残りの和 Σe_n"], z); q = g["減り"]; tsuji("減り", all(same(x, e[80*i]/e[0]) for i, x in enumerate(q["t = 0・.25・.5・.75・1"])) and same(q["saishou"], e.min()/e[0]) and q["k"] == int(e.argmin()))
    e = np.concatenate([np.geomspace(1, 1e-6, 161), np.geomspace(1e-6, 1e-4, 161)[1:]])*E0["PS_l"]; r = miru("減った後の 100 倍の戻り：線 12 は内", PS, H, 7, kae={PS: dict(E=e)}); q = r["hashiri"][PS]["kiroku"]["戻り"]; tsuji("戻りの欄に出る", q["j"] == 160 and q["k"] == 320 and same(q["warEj"], 99., 1e-6), q)
    e = moto_E(PS); e[200:] = -1e-12; r = yomu({PS: dict(E=e)}); q = r["hashiri"][PS]["kiroku"]; tsuji("割る数が 0 以下 →「割れない」、欠けに数えない", q["戻り"]["warEj"] == "割れない" or q["戻り"]["j"] < 200, q["戻り"]); e = -moto_E(PS); r = yomu({PS: dict(E=e)}); tsuji("𝓔′(0) が負 → 行 3、「割れない」", r["hashiri"][PS]["gyou"] == 3 and r["hashiri"][PS]["kiroku"]["戻り"]["warE0"] == "割れない", r["hashiri"][PS]["wake"])
    q = r1["hashiri"]; tsuji("無しの走りの記録は「当てない」", all(q[P0]["kiroku"][x] == "当てない" for x in ("減り", "戻り", "継ぎ目の足しの和 ÷ 𝓔′(0)", "D の比の最大"))); tsuji("合う幅：無しは一番小さい乱れつきの 𝓔′(0)", same(q[P0]["kurabe"]["haba"]["E"], 1e-9*E0["PL_l"]) and same(q[PS]["kurabe"]["haba"]["SK"], 1e-9*E0["PS_l"])); tsuji("点ごとの速度の差・D の比", same(q[PS]["kiroku"]["点ごとの速度の差の最大"]["saidai"], 1e-3*Y.UA) and same(q[PS]["kiroku"]["点ごとの速度の差の最大"]["nashi_onaji_toki"], 1e-12*Y.UA) and q[PS]["kiroku"]["D の比の最大"]["hi"] == 1.); tsuji("cells が 0 でない走りの名", r1["cells_naru"] == sorted(Y.DAN[1]))
    # ---- 11. 本物の D の口（作った状態 2 つ、残りの歩は写し）
    import tameshi_d_g7a as TD; d = T + "/hontou"; c0 = TD.en(24); y0 = TD.kakari(c0, 24, (1.2, .6), (1.2, .6))[0]; C = dict(P0_l_24_1=(c0, y0), PS_l_24_1=(TD.en(24, lambda t: 1e-4*np.cos(2*t)), None), PL_l_24_1=(c0, TD.kakari(c0, 24, (1.2, .6), (1.2, .601))[0]), PSe_l_24_1=(c0, y0*np.nan)); C[PS] = (C[PS][0], TD.kakari(C[PS][0], 24, (1.2, .6), (1.2, .6))[0])
    for n in Y.DAN[1]: tsukuru(d, n); [np.savez(f"{d}/{N_}{n}/s_{j:03d}.npz", c1=C[n][0], y1=C[n][1], cells=np.zeros(2, int)) for j in (0, 1)]
    def Dh(*a): o = DG.retsu(*a, ks=range(2)); return {n: v + v[-1:]*319 if isinstance(v, list) else v for n, v in o.items()}
    r = json.loads(json.dumps(Y.kiyoi(Y.yomu(d, 1, None, nise_mon, Dh, N_)), allow_nan=False))["hashiri"]; w = .5*1e-6*(1 - np.pi*.26**2); tsuji("本物の D：手の答え", same(r[PL]["kiroku"]["D の比の最大"]["D0"], w, 1e-5) and same(r[PS]["kiroku"]["D の比の最大"]["D0"], .05*1e-8*np.pi*3/.26, 1e-2), r[PL]["kiroku"]["D の比の最大"], w); tsuji("本物の D：状態の NaN → INVALID", r["PSe_l_24_1"]["fuda"] == "INVALID")
    # ---- 12. 紙の字・main
    g = lambda v: subprocess.run(["git", "-C", Y.ROOT, "show", v], capture_output=True, check=True).stdout.decode(); K = g(Y.KAMI["この紙"]) + g(Y.KAMI["元の表"]); tsuji("必ず添える字は、元の紙の字のまま", all(t in K for _, t in Y.SOERU), [t for _, t in Y.SOERU if t not in K]); a = {tuple(x["hashiri"]) for x in r1["soeru"] if x["hashiri"] != "全部"}; tsuji("添える字の当たる走り", a == {("P0m_l_36_1", "PSm_l_36_1", "P0m_h_36_1", "PSm_h_36_1"), ("P0m_h_36_1", "PSm_h_36_1"), ("PL_l_24_1", "PL_l_36_1")}, a); tsuji("14 本の名と数が表のとおり", len(set(Y.DAN[1] + Y.DAN[2])) == 14 and sum(Y.kata(n)[5] is None for n in Y.DAN[1] + Y.DAN[2]) == 5)
    hankata(r1m)
    atamakata()
    d = T + "/main"; [tsukuru(d, n, nise="") for n in Y.DAN[1] + Y.DAN[2]]; fm = T + "/main_dan1.json"; json.dump(json.loads(json.dumps(Y.kiyoi(M1.yomu(d, 1, None, nise_mon, nise_D, "")), allow_nan=False)), open(fm, "w")); Y.open_gate.require_open = nise_mon; a, Y.tashikame, b, DG.retsu = Y.tashikame, lambda: None, DG.retsu, nise_D; MON.clear(); o = io.StringIO(); f = T + "/kekka.json"
    with contextlib.redirect_stdout(o): Y.main([d, "--mae", fm, "--out", f])
    r = json.load(open(f)); tsuji("main：偽の門を 1 回通り、JSON を書き、画面は語だけ", MON == [(Y.HAN, "980-G7-256-dan2"), (Y.HAN, "980-G7-256-dan1")] and r["dan_no_go"] == "全部線の内" and "e-" not in o.getvalue(), o.getvalue())
    try: Y.main([d, "--mae", fm, "--out", f]); ok = False
    except SystemExit: ok = True
    tsuji("main：結果を上書きしない", ok); Y.open_gate.require_open = nise_kotowaru; HIRAITA.clear()
    try: Y.main([d, "--mae", fm, "--out", T + "/x.json"]); ok = False
    except SystemExit: ok = not os.path.exists(T + "/x.json") and not any(q.startswith(d) for q in HIRAITA)
    tsuji("main：門が断れば開かず、書かない", ok); Y.open_gate.require_open = nise_mon
    try: Y.main([d, "--dan", "1", "--mae", fm, "--out", T + "/y.json"]); ok = False
    except SystemExit: ok = not os.path.exists(T + "/y.json")
    tsuji("main：段 1 は読めない（--dan の口が無い）", ok)
    try: Y.main([d, "--out", T + "/z.json"]); ok = False
    except SystemExit: ok = not os.path.exists(T + "/z.json")
    tsuji("main：--mae は必ず要る", ok); Y.tashikame, DG.retsu = a, b
def hankata(r1m):
    """走りの版の照らしと、--mae の受け方"""
    PS, PH, f1 = "PS_l_36_1", "PS_h_36_1", T + "/dan1h.json"; json.dump(r1m, open(f1, "w")); Z2 = Y.DAN[2]; w = Y.y_sha()
    tsuji("Y の名は 17、kotei980.json は前の版の定数と同じ、段 1 の台本の SHA は定数と同じ", len(w) == 17 and w["kotei980.json"] == Y.KOTEI and M1.SHA == Y.DAN1_DAIHON)
    g = lambda *a: subprocess.run(["git", "-C", Y.ROOT, *a], capture_output=True, check=True).stdout.decode(); names = [p for p in g("ls-tree", "-r", "--name-only", Y.Y_BAN, "crest/step", "design/checks/980_dai").split()]; tsuji("17 の名は、Y の中で 1 つの道だけに当たる（stop.py も）", all([p for p in names if p.rsplit("/", 1)[1] == n] == [q] for n, q in Y.Y_DOUGU.items()))
    src = g("show", Y.Y_BAN + ":design/checks/980_dai/run980.py"); tsuji("run980.py の頭の一覧の字", "for m in (os.path.abspath(__file__), KO.FILE, start145, KO, MO, HERE + \"/nami980.py\", KN, stop, fastA, fastA.fastpy, T, D, T3, T3.R, RM, G, T.theta)}" in src)
    def waru(x, n="run980.py"): return dict(head=dict(sha256={**w, n: x}))
    def nashi_go(na, kae, soto, mae=f1, fail=()):
        r = yomu(kae, dan=2, mae=mae); ok = sorted(r["han"]["chigai"]) == sorted(soto) and r["dan_no_go"] is None and r["juuyon"]["go"] is None and r["G7"]["go"] is None and "kaite_yoi" not in r["G7"] and r["tomeru"] == bool(fail) and all(any(n in x for x in r["G7"]["wake"]) for n in (*soto, *fail)) and all(r["hashiri"][n]["han_chigai"] and r["hashiri"][n]["han_sha256"] is not False for n in soto); tsuji("版：" + na, ok, r["han"], r["G7"], r["fuda"]); return r
    r = yomu(dan=2, mae=f1); tsuji("版：全部 Y → 語が付く", r["han"]["chigai"] == {} and r["juuyon"]["go"] == "全部線の内" and r["dan_no_go"] == "全部線の内" and r["hashiri"][PS]["han_sha256"] == w and r["hashiri"][PS]["start_sha256"] is None and "頭を照らした" in r["han"]["dan1"], r["han"])
    r = nashi_go("1 本だけ違う（札と線は出す）", {PS: waru("0"*64)}, [PS]); tsuji("版：違う走りの札と線は変えない", r["hashiri"][PS]["fuda"] == "達成済み" and r["hashiri"][PS]["sen"]["12"]["pass"] is True, r["hashiri"][PS]["wake"])
    nashi_go("半々", {n: waru("0"*64) for n in Z2[:5]}, Z2[:5]); nashi_go("全部がそろって Y と違う（多数を正しいと見ない）", {n: waru("0"*64) for n in Z2}, Z2); nashi_go("多い方が違う（9 本）", {n: waru("0"*64) for n in Z2[1:]}, Z2[1:])
    for n in w: nashi_go("名ごと " + n, {PS: waru("1"*64, n)}, [PS])
    nashi_go("名が 1 つ無い", {PS: dict(head=dict(sha256={p: v for p, v in w.items() if p != "stop.py"}))}, [PS]); nashi_go("知らない名が 1 つ多い", {PS: waru("2"*64, "hoka.py")}, [PS]); nashi_go("sha256 が無い", {PS: dict(head=dict(sha256="KESU"))}, [PS])
    e = moto_E(PH); e[700] = 1.002*e[0]; r = nashi_go("正しい版の走りの FAIL と、別の走りの版違い → 語は付けず、FAIL を名指して止める", {PS: waru("0"*64), PH: dict(E=e)}, [PS], fail=[PH]); tsuji("版：FAIL の札と線の外は残る", r["fuda"][PH] == "FAIL" and r["hashiri"][PH]["sen"]["12"]["pass"] is False)
    r = nashi_go("版違いの走りの FAIL", {PH: dict(E=e, **waru("0"*64))}, [PH], fail=[PH])
    r = yomu({PS: waru("0"*64), PH: dict(head=dict(SGM=.2))}, dan=2, mae=f1); tsuji("版違いと設定の違いが両方：両方を並べ、語は付けない", r["G7"]["go"] is None and any(PS in x for x in r["G7"]["wake"]) and any(PH in x for x in r["G7"]["wake"]) and r["settei_chigai"] == [PH], r["G7"])
    r = yomu({PS: waru("0"*64)}, dan=2); tsuji("版違いは --mae が無くても語を付けない", r["juuyon"]["go"] is None and r["G7"]["go"] is None)
    r = yomu({PS: dict(moji=lambda L: [])}, dan=2, mae=f1); tsuji("空の記録は版違いに数えない（NOT RUN → 判定不能）", r["han"]["chigai"] == {} and r["fuda"][PS] == "NOT RUN" and r["juuyon"]["go"] == "判定不能", r["fuda"])
    r = yomu(dan=2, mae=f1, nashi=(PS,)); tsuji("記録の無い走りは版違いに数えない", r["han"]["chigai"] == {} and r["fuda"][PS] == "NOT RUN" and r["hashiri"][PS]["han_sha256"] is None, r["fuda"])
    for na, q in (("この台本の段 1 の形（台本の SHA が違う）", yomu()), ("組の名が違う", {**r1m, "kumi": "980-G7-256-dan2"}), ("d_g7a の SHA が違う", {**r1m, "daihon_sha256": {**r1m["daihon_sha256"], "d_g7a.py": "0"*64}})):
        json.dump(q, open(T + "/x1.json", "w"))
        try: yomu(dan=2, mae=T + "/x1.json"); ok = False
        except SystemExit: ok = True
        tsuji("重ねない：" + na, ok)
def atamakata():
    """頭が 2 本・頭の 1 行目が読めない・段 1 の版（P 統括 8190009453 の 1・3・4・5）"""
    PS, PH, P1, f1 = "PS_l_36_1", "PS_h_36_1", "PS_l_24_1", T + "/dan1a.json"; w = Y.y_sha(); r1m = yomu(Z=M1); json.dump(r1m, open(f1, "w")); furui = {**w, "run980.py": "0"*64}; H = "達成済み"
    def kae(l, **k): q = json.loads(l); q["head"].update(k); return json.dumps(q)
    def futa(k1={}, k2={}, ato=lambda L: L): return lambda L: ato([kae(L[0], **k1), L[1], kae(L[0], **k2), *L[1:]])
    def miru2(na, kae_, n, fuda, go, mae=f1, **hoka):
        r = yomu(kae_, dan=2, mae=mae); h = r["hashiri"].get(n); ok = (h is None or h["fuda"] == fuda) and r["G7"]["go"] == go and (go is None) == (r["juuyon"]["go"] is None) == (r["dan_no_go"] is None) and all(r[k] == v for k, v in hoka.items()); tsuji(na, ok, h and (h["fuda"], h["wake"]), r["G7"], r["juuyon"]["go"], r["dan_no_go"], r["han"], r["atama_yomenai"], r["settei_chigai"]); return r
    # 1：同じ中身の頭が歩 0 の前に重なる
    for na, k in (("2 本", 1), ("3 本", 2)): r = miru2("同じ頭と lines が " + na + "（歩 0 の前）→ 1 本と読む", {PS: dict(moji=lambda L: L[:2]*k + L)}, PS, H, "判定不能"); tsuji("同じ頭 " + na + "：14 本は全部線の内", r["juuyon"]["go"] == "全部線の内" and r["han"]["chigai"] == {})
    miru2("同じ頭 2 本で切れた（歩の記録なし）→ NOT RUN", {PS: dict(moji=lambda L: L[:2]*2)}, PS, "NOT RUN", "判定不能")
    miru2("間に歩の記録が在る同じ頭 → INVALID", {PS: dict(moji=lambda L: L[:3] + L[:2] + L[3:])}, PS, "INVALID", "判定不能")
    miru2("1 本目に lines が無い → INVALID", {PS: dict(moji=lambda L: L[:1] + L)}, PS, "INVALID", "判定不能")
    miru2("lines の中身が違う 2 本 → INVALID", {PS: dict(moji=lambda L: [L[0], json.dumps(dict(lines=LN, CQ=.02)), *L])}, PS, "INVALID", "判定不能")
    # 5：中身の違う頭 2 本は、記録を作った側（後の頭）で版と設定を見る
    miru2("前の頭だけ版が古い → INVALID、版の違いにしない", {PS: dict(moji=futa(k1=dict(sha256=furui)))}, PS, "INVALID", "判定不能", settei_chigai=[])
    r = miru2("作った側の頭の版が古い → INVALID、語を付けない", {PS: dict(moji=futa(k2=dict(sha256=furui)))}, PS, "INVALID", None); tsuji("作った側の版の違いを並べる", list(r["han"]["chigai"]) == [PS] and r["hashiri"][PS]["han_sha256"] == furui)
    miru2("前の頭だけ設定が違う → INVALID、設定の違いにしない", {PS: dict(moji=futa(k1=dict(SGM=.2)))}, PS, "INVALID", "判定不能", settei_chigai=[])
    miru2("作った側の頭の設定が違う → INVALID、語を付けない", {PS: dict(moji=futa(k2=dict(SGM=.2)))}, PS, "INVALID", None, settei_chigai=[PS])
    miru2("前の頭だけ ten = 64 → INVALID", {PS: dict(moji=futa(k1=dict(ten=64, NTH=1536)))}, PS, "INVALID", "判定不能")
    r = miru2("作った側の頭の ten = 64 → INVALID", {PS: dict(moji=futa(k2=dict(ten=64, NTH=1536)))}, PS, "INVALID", "判定不能"); tsuji("ten の違いを理由に書く", any("この紙と違う" in x for x in r["hashiri"][PS]["wake"]))
    miru2("違う頭 2 本で切れた → NOT RUN でなく INVALID", {PS: dict(moji=futa(k1=dict(SGM=.2), ato=lambda L: L[:6]))}, PS, "INVALID", "判定不能")
    died = lambda L: L[:-1] + [json.dumps(dict(died=720, why="x"))]
    died1 = lambda L: L[:-1] + [json.dumps(dict(died=320, why="x"))]
    miru2("違う頭 2 本で died → FAIL（読みの順の字）", {PS: dict(moji=futa(k1=dict(SGM=.2), ato=died))}, PS, "FAIL", "未達")
    # 3：頭の 1 行目が読めない
    nori = lambda ato=lambda L: L: (lambda L: ato([L[0] + L[0], *L[1:]]))
    for na, m in (("頭が二重に付いた行", nori()), ("頭の行が無い", lambda L: L[1:]), ("二重の行で切れた（done も died も無い）", nori(lambda L: L[:6]))):
        r = miru2(na + " → INVALID、語を付けない", {PS: dict(moji=m)}, PS, "INVALID", None, atama_yomenai=[PS]); tsuji(na + "：読めないと書き、版の違いには数えない", r["han"]["chigai"] == {} and any("1 行目が読めない" in x for x in r["hashiri"][PS]["wake"]) and any("1 行目が読めない" in x for x in r["G7"]["wake"]) and r["hashiri"][PS]["P_toukatsu_he"])
    r = miru2("読めない頭で died → FAIL、未達のまま付ける", {PS: dict(moji=nori(died))}, PS, "FAIL", "未達", atama_yomenai=[PS]); tsuji("died でも読めないと書く", r["tomeru"] and any("1 行目が読めない" in x for x in r["hashiri"][PS]["wake"]) and any("1 行目が読めない" in x for x in r["G7"]["wake"]))
    miru2("読めない頭で有限でない数 → FAIL、未達", {PS: dict(moji=nori(), rec=kaeru(9, "surf_U", v=float("nan")))}, PS, "FAIL", "未達")
    e = moto_E(PH); e[700] = 1.002*e[0]; r = miru2("読めない頭の INVALID と、別の走りの FAIL → 語は付けず FAIL を名指す", {PS: dict(moji=nori()), PH: dict(E=e)}, PS, "INVALID", None); tsuji("FAIL を名指して止める", r["tomeru"] and any(PH in x for x in r["G7"]["wake"]))
    g = T + "/kireta"; l = open(f"{BASE}/{N_}{PS}/log").readline(); open(g, "w").write(l[:40]); a = Y.Kiroku(g).fumei; open(g, "w").write(l[:40] + "\n"); b = Y.Kiroku(g).fumei; open(g, "w").write(""); tsuji("書きかけの 1 行は、改行の有り無しに依らず読めない頭（8191212943 の P2）。空は数えない", (a, b, Y.Kiroku(g).fumei) == (True, True, False)); open(g, "w").write("\n\n"); tsuji("空の行だけは数えない", not Y.Kiroku(g).fumei)
    def kakikake(d, n): os.makedirs(f"{d}/{N_}{n}"); open(f"{d}/{N_}{n}/log", "w").write(open(f"{BASE}/{N_}{n}/log").readline()[:40])
    def oku(skip): d = T + "/kk"; os.makedirs(d); [os.symlink(f"{BASE}/{N_}{n}", f"{d}/{N_}{n}") for n in Y.DAN[1] + Y.DAN[2] if n != skip]; kakikake(d, skip); return d
    d = oku(PS); r = Y.yomu(d, 2, f1, nise_mon, nise_D, N_); h = r["hashiri"][PS]; tsuji("段 2：改行の無い書きかけの 1 行だけ → INVALID、G7・14 本・段の語を付けない", h["fuda"] == "INVALID" and r["G7"]["go"] is None and r["juuyon"]["go"] is None and r["dan_no_go"] is None and r["atama_yomenai"] == [PS] and any("1 行目が読めない" in x for x in r["G7"]["wake"]), h["fuda"], h["wake"], r["G7"]); shutil.rmtree(d)
    d = oku(P1); json.dump(json.loads(json.dumps(Y.kiyoi(M1.yomu(d, 1, None, nise_mon, nise_D, N_)))), open(T + "/dan1k.json", "w")); r = Y.yomu(d, 2, T + "/dan1k.json", nise_mon, nise_D, N_); tsuji("段 1：改行の無い書きかけの 1 行だけ → 語を付けず、名指す", r["G7"]["go"] is None and r["juuyon"]["go"] is None and r["atama_yomenai"] == [P1] and any(P1 in x for x in r["G7"]["wake"]), r["G7"], r["atama_yomenai"]); shutil.rmtree(d)
    # 4：段 1 の版
    def dan1(na, k, go, chigai, yomenai=(), **hoka):
        json.dump(yomu(k, Z=M1), open(T + "/dan1b.json", "w")); r = miru2(na, k, None, None, go, mae=T + "/dan1b.json", **hoka); tsuji(na + "：名指し", list(r["han"]["chigai"]) == list(chigai) and r["atama_yomenai"] == list(yomenai) and "頭を照らした" in r["han"]["dan1"] and all(any(n in x for x in r["G7"]["wake"]) for n in (*chigai, *yomenai)), r["han"], r["G7"])
    dan1("段 1 の 1 本の版が違う → 語を付けない", {P1: dict(head=dict(sha256=furui))}, None, [P1])
    dan1("段 1 の 4 本がそろって違う → 語を付けない", {n: dict(head=dict(sha256=furui)) for n in Y.DAN[1]}, None, Y.DAN[1])
    dan1("段 1 の作った側の頭の版が違う", {P1: dict(moji=futa(k2=dict(sha256=furui)))}, None, [P1])
    dan1("段 1 の頭が読めない（died なし）→ 語を付けない", {P1: dict(moji=nori())}, None, [], [P1])
    dan1("段 1 の頭が読めなくて died → 未達のまま付け、読めない事の欄にも出す（8191212943）", {P1: dict(moji=nori(died))}, "未達", [], [P1])
    dan1("段 1 の頭が読めず有限でない数（FAIL）→ 未達のまま付け、読めない事の欄にも出す", {P1: dict(moji=nori(), rec=kaeru(9, "surf_U", v=float("nan")))}, "未達", [], [P1])
    def settei1(na, k, go, sz):
        json.dump(yomu(k, Z=M1), open(T + "/dan1c.json", "w")); r = yomu(k, dan=2, mae=T + "/dan1c.json"); tsuji(na, r["G7"]["go"] == go and r["settei_chigai"] == sz and (go is None) == (r["juuyon"]["go"] is None), r["G7"], r["juuyon"]["go"], r["settei_chigai"])
    settei1("段 1：前の頭だけ設定が違う → 作った側の頭で照らし、設定の違いにしない（札は --mae の INVALID のまま）", {P1: dict(moji=futa(k1=dict(SGM=.2)))}, "判定不能", [])
    settei1("段 1：作った側の頭の設定が違う → 語を付けない", {P1: dict(moji=futa(k2=dict(SGM=.2)))}, None, [P1])
    settei1("段 1：前の頭だけ設定が違って died（札は FAIL のまま）→ 未達を付ける", {P1: dict(moji=futa(k1=dict(SGM=.2), ato=died1))}, "未達", [])
    settei1("段 1：作った側の頭の設定が違って died → 語を付けない", {P1: dict(moji=futa(k2=dict(SGM=.2), ato=died1))}, None, [P1])
    settei1("段 1：頭 1 本の設定の違いは、前のまま語を付けない", {P1: dict(head=dict(SGM=.2))}, None, [P1])
    for na, f in (("段 1 の記録が --mae の読んだ後で違う", lambda d: tsukuru(d, P1, head=dict(sha256=furui))), ("段 1 の記録が無い", lambda d: None)):
        d = T + "/s1"; os.makedirs(d); [os.symlink(f"{BASE}/{N_}{n}", f"{d}/{N_}{n}") for n in Y.DAN[2] + Y.DAN[1] if n != P1]; f(d)
        try: Y.yomu(d, 2, f1, nise_mon, nise_D, N_); ok = False
        except SystemExit: ok = True
        tsuji("止まる：" + na, ok); shutil.rmtree(d)
    MON.clear(); HIRAITA.clear(); Y.yomu(BASE, 2, f1, nise_mon, nise_D, N_); tsuji("--mae を渡す段 2 は、段 2 と段 1 の門を通る", MON == [(Y.HAN, "980-G7-256-dan2"), (Y.HAN, "980-G7-256-dan1")])
    def dan1_dame(han, kumi):
        if kumi.endswith("dan1"): raise Y.open_gate.NotOpen("開かない：偽の門")
        return "0"*40
    HIRAITA.clear()
    try: Y.yomu(BASE, 2, f1, dan1_dame, nise_D, N_); ok = False
    except SystemExit: ok = not any(q.startswith(BASE) or q == f1 for q in HIRAITA)
    tsuji("段 1 の許しの行が無ければ、何も開かず止まる", ok)
if __name__ == "__main__":
    try: main()
    finally: shutil.rmtree(T); shutil.rmtree(M1.HERE_MOTO)
    print(f"試し：通る {kazu[0]}、外れ {kazu[1]}"); sys.exit(bool(kazu[1]))
