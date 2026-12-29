"""作った入力だけの試し（本物の走りの記録は開かない）：python3 -I tameshi_wh.py [OUT]。OUT は空の場所（渡さなければ、この台本の横の out/t2）。numpy が要る。
流す版 Y は作り物：1ac5b366 の crest/step と 980_dai に、この紙の欄だけを入れた、OUT の中の git の木（git の中で流す）。"""
import sys, os, io, json, math, shutil, hashlib, subprocess, contextlib; sys.dont_write_bytecode = True
for k in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"): os.environ.setdefault(k, "1")
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); import yomu_wh as Z, yomu_wla as A
OUT = os.path.abspath(sys.argv[1] if len(sys.argv) > 1 else HERE + "/out/t2"); assert not os.path.exists(OUT) or not os.listdir(OUT); os.makedirs(OUT, exist_ok=True)
KZ, BAD = [0], []
def row(what, ok, show=""): KZ[0] += 1; BAD.append(what) if not ok else None; print(f"{'ok ' if ok else 'BAD'} {KZ[0]:3d} {what}  {'' if ok else show}", flush=True)
def tomaru(f):
    try: f(); return None
    except SystemExit as e: return str(e.code)
# ---------- 作り物の Y ----------
YR = OUT + "/yrepo"; os.makedirs(YR); X = "1ac5b3661cbaa6545c041132f07030537a9f6276"
def g(*a, d=YR): return subprocess.run(["git", "-C", d, *a], check=True, capture_output=True).stdout
top = g("rev-parse", "--show-toplevel", d=HERE).decode().strip()
subprocess.run(["tar", "-x", "-C", YR], input=g("archive", X, "crest/step", "design/checks/980_dai", d=top), check=True)
for f in Z.KAMI.values(): open(f"{YR}/{f}", "wb").write(g("show", f"{Z.HYOU}:{f}", d=top))
g("init", "-q"); g("add", "-f", "-A"); g("commit", "-q", "-m", "kami"); KC = g("rev-parse", "HEAD").decode().strip()
def kaku(edit=None):
    """紙の欄を入れた（edit で崩した）commit を作る"""
    g("checkout", "-q", KC, "--", "design/checks/980_dai")
    k = json.loads(open(f"{YR}/design/checks/980_dai/kotei980.json").read()); w = json.loads(open(f"{YR}/design/checks/980_dai/kotei_wb980.json").read())
    for s in ("Wh", "B"): w["hyou"][s]["v"] = Z.HYOU_SHA[s]; k["hyou_han"][s]["v"] = f"{KC}:{Z.KAMI[s]}"
    edit and edit(k, w)
    for n, j in (("kotei980", k), ("kotei_wb980", w)): open(f"{YR}/design/checks/980_dai/{n}.json", "w").write(json.dumps(j, ensure_ascii=False, indent=1))
    g("add", "-f", "-A"); g("commit", "-q", "--allow-empty", "-m", "y"); return g("rev-parse", "HEAD").decode().strip()
BADY = [(n, kaku(e)) for n, e in (("hyou.Wh が空", lambda k, w: w["hyou"]["Wh"].update(v=None)), ("ten.W が 64", lambda k, w: k["ten"]["W"].update(v=64)), ("hyou_han が前の表", lambda k, w: k["hyou_han"]["Wh"].update(v=f"{KC}:design/checks/980_dai/README.md")))]
Y = kaku(); Z.REPO = YR; YS = Z.han(Y, "Wh"); Z.kariru(YR, YS); from t4 import pphi
row("作り物の Y：Wh・B の欄の照らしが通る（crest/step の木は (あ) と同じ）", Z.han(Y, "B") == YS)
for n, y in BADY: row(f"Y の欄：{n} なら開かない", "開かない" in (tomaru(lambda: Z.han(y, "Wh")) or ""))
row("Y が 40 桁でないと開かない", "開かない" in (tomaru(lambda: Z.han(Y[:12], "Wh")) or ""))
row("表の SHA-256 の定数は、固定の版の紙の中身と同じ", all(hashlib.sha256(g("show", f"{Z.HYOU}:{f}", d=top)).hexdigest() == Z.HYOU_SHA[s] for s, f in Z.KAMI.items()))
row("P0 の表の SHA-256 は、G7 の 256 点の紙の中身と同じ", hashlib.sha256(g("show", "ea294080186557580102c8af618acd27bfdeb43c:design/checks/980_LINES_G7_256.md", d=top)).hexdigest() == Z.G7_SHA)
# ---------- 作る側 ----------
NODE = {}
def naisou(z):
    n = len(z); NODE.setdefault(n, np.linalg.inv(np.stack([pphi(np.arange(n)*1. - m, n) for m in range(n)], 1))); return NODE[n] @ z
def kei(n, z0, al, drop):
    nc = 2*n//3; th = 2*np.pi*np.arange(nc)/nc; return naisou(z0 + np.sqrt(Z.R**2*(1 + 2*Z.EPS[drop]*al*np.cos(3*(th - A.TH0))))*np.exp(1j*th))
def awaseru(a, drop, z0=.5 + .5j, n=48):
    """中心 z0 で a(t) の値が a になる曲線（割線法）。中心を引いた係数を返す"""
    f = lambda x: Z.a_kyokusen(kei(n, z0, x, drop), z0, drop) - a; x, y = a, a + 1e-3; fx, fy = f(x), f(y)
    for _ in range(20):
        if fx == fy or abs(fy) < 1e-14: break
        x, fx, y = y, fy, y - fy*(y - x)/(fy - fx); fy = f(y)
    return kei(n, z0, y, drop) - z0
C0 = {}
def kata(a, drop): k = (float(a), drop); return C0[k] if k in C0 else C0.setdefault(k, awaseru(a, drop))
t = np.arange(16)/40; AA = {d: Z.kotae(d) for d in "lh"}; SK = {d: Z.atehame(AA[d][1:], t[1:], Z.S_HAJIME[d]) for d in "lh"}
U1 = np.r_[0., np.cos(11*t[1:] + .4)]; U1 /= math.sqrt(np.mean(U1[1:]**2))
def nami_(drop, om=0., ga=0.):
    s = SK[drop]; M = np.c_[np.exp(s*t[1:]).real, -np.exp(s*t[1:]).imag]; x = np.linalg.lstsq(M, AA[drop][1:], rcond=None)[0]; return (complex(*x)*np.exp(complex(s.real*(1 + ga), s.imag*(1 + om))*t)).real
def cells_of(name, k):
    """B の home と同じ決め：中心が 6 セル動いたら戻す"""
    n, M = 48, Z.toku(name)[4]; c = np.zeros(2, int)
    for i in range(k + 1):
        z = (.5 + .5j) + complex(1.2, .6)*(i*Z.T/M) - complex(*c)/n; q = np.round((np.array([z.real, z.imag]) - .5)*n).astype(int)
        if np.abs(q).max() >= n//8: c = c + q
    return c
def kiroku(name, L, root): os.makedirs(f"{root}/{name}", exist_ok=True); open(f"{root}/{name}/log", "w").write("".join(x if isinstance(x, str) else json.dumps(x) + "\n" for x in L))
def tsukuru(root, name, a, ds=1e-16):
    kind, drop, n, p, M = Z.toku(name); B = kind == "B"; z0 = A.chuushin(n, p); tau = Z.T/M; LI = A.teishi(n, tau); CC = [kata(x, drop) + z0 for x in a]; os.makedirs(f"{root}/{name}", exist_ok=True)
    cs = [np.zeros(2, int)]
    for k in range(M + 1):
        j = min(round(15*k/M), 15); c = CC[j]
        if B:
            z = z0 + complex(1.2, .6)*(k*tau) - complex(*cs[-1])/n; q = np.round((np.array([z.real, z.imag]) - .5)*n).astype(int); now = cs[-1] + q if np.abs(q).max() >= n//8 else cs[-1]; cs.append(now); c = c + complex(1.2, .6)*(k*tau) - complex(*now)/n
        np.savez(f"{root}/{name}/s_{k:03d}.npz", c1=c, y1=np.r_[3., np.arange(4.)], cells=cs[-1] if B else np.zeros(2, int))
        if k == 0: first = c
    head = dict(Z.atama(name), ten=256, hyou=Z.HYOU_SHA["B" if B else "Wh"], start_sha256=hashlib.sha256(first.tobytes()).hexdigest(), sha256={os.path.basename(f): YS[f] for f in Z.SHA17}, notes=dict(wb980={os.path.basename(f): YS[f] for f in Z.SHA_WB}))
    m = lambda k: dict(area=math.pi*Z.R**2, u_rho=.1, E=.5, umax_L=.2, umax_H=.2, kin_U=.5, mass_L=.2, dG=1e-6)
    cell = lambda k: [int(q) for q in (cs[k + 1] if B else (0, 0))]
    L = [dict(head=head), dict(lines=LI, CQ=.01), dict(rec=dict(k=0, **m(0)))] + [dict(rec=dict(k=k, cells=cell(k), stop=dict(curve=LI["curve"]*.1, solve=LI["solve"]*.5, theta=0., map=0.), bad_w=0, kn=dict(dual_s=ds, dual_e=0., drop=1e-9), E_step=dict(before=.5, after=.5, visc=1e-9), **m(k))) for k in range(1, M + 1)] + [dict(done=True, secs=1.)]
    kiroku(name, L, root); return Z.hashiri(root, name, True, YS)
KAI = [0]
def basho(): KAI[0] += 1; r = f"{OUT}/k{KAI[0]}"; os.makedirs(r); return r
MOTO = basho()
def hen(name, lf=None, nf=None, moto=MOTO, hiraku=True, root=None):
    """moto の走りの写しを崩す。lf(L) は log の行の並びを直す。nf(k, dict) は状態（None で消す）"""
    r = root or basho(); s = f"{moto}/{name}"; os.makedirs(f"{r}/{name}"); L = [json.loads(l) for l in open(s + "/log")]; L = (lf(L) or L) if lf else L; kiroku(name, L, r)
    for x in os.listdir(s):
        if not x.startswith("s_"): continue
        k = int(x[2:5]); q = None
        if nf:
            with np.load(f"{s}/{x}") as z: q = {n: z[n] for n in z}
            y = nf(k, dict(q))
            if y is None: continue
            if any(n not in q or y[n] is not q[n] for n in y) and not all(n in q and np.array_equal(y[n], q[n]) for n in y): np.savez(f"{r}/{name}/{x}", **y); continue
        os.symlink(f"{s}/{x}", f"{r}/{name}/{x}")
    return Z.hashiri(r, name, hiraku, YS)
def rec(L, k): return next(x["rec"] for x in L if isinstance(x, dict) and x.get("rec", {}).get("k") == k)
def wo(k, p, v):
    def f(L):
        q = rec(L, k)
        for x in p[:-1]: q = q[x]
        if v is None: q.pop(p[-1])
        else: q[p[-1]] = v
    return f
hd = lambda **k: lambda L: L[0]["head"].update(k)
def hs(d, f, v="0"*64): return lambda L: (L[0]["head"]["sha256"] if d == "sha256" else L[0]["head"]["notes"]["wb980"]).update({f: v})
def died(k): return lambda L: L[:3 + k] + [dict(died=k, why="x")]
def yoso(s=None, d=(4e-4, 1e-4, 2.5e-5)):
    b = nami_("h") if s is None else s; a = {480: b, 240: b + d[2]*U1}; a[120] = a[240] + d[1]*U1; a[60] = a[120] + d[0]*U1; return a
# ---------- Wh ----------
print("## Wh"); A0 = yoso(); Q0 = {m: tsukuru(MOTO, m, A0[Z.toku(m)[4]]) for m in Z.WH}; S0 = ("S0_h_48_1", 1e-13)
def wh(kw=None, **k): return Z.hantei_wh({**Q0, **(kw or {})}, S0, **k)
o = wh(); row("素の 12 本：線の内。(イ) は付けない（軽い滴と合わせて P が。決め 11）、G4 は判定不能", o["kumi"] == "線の内" and o["G4"] == "判定不能" and o["i"].startswith("付けない（軽い滴") and not o["tsukenai"] + o["INVALID"] + o["yomenai"] + o["chui"], str((o["kumi"], o["tsukenai"], o["INVALID"][:3], o["yomenai"][:3])))
row("a(t) を読み戻せる（作った数と 1e-10 以下）", max(abs(x - y) for m in Z.WH for x, y in zip(o["hashiri"][m]["a"], A0[Z.toku(m)[4]])) < 1e-10)
row("Delta と 6 単位の合格、線 11 の 3 本が内", all(abs(x/y - 1) < 1e-6 for x, y in zip(o["yuka"]["2"]["Delta"], (4e-4, 1e-4, 2.5e-5))) and [x["go"] for x in o["tani"].values()] == ["合格"]*6 and [o["hashiri"][m]["sen11"] for m in Z.FUTO3] == ["内"]*3)
row("当てはめの始めから a_答 は -2.572+10.969i の近く", abs(SK["h"] - Z.S_HAJIME["h"]) < 2e-2, f"{SK['h']}")
w = Z.waru("h"); row("床の割る数 .02021（eps .025）。S0 の 10 倍を足す", abs(w - .02021) < 1e-5 and abs(o["hashiri"]["W_h_48_1"]["F_a"]*w/(o["hashiri"]["W_h_48_1"]["e_wa"] + 1e-12) - 1) < 1e-12)
q = Q0["W_h_48_1"]["ryou"]["a"]; with_ = A.a_kyokusen(np.load(MOTO + "/W_h_48_1/s_000.npz")["c1"], .5 + .5j); row("eps に .02 を入れると a が合わない", abs(with_ - q[0]) > .05)
P1 = [Z.namae("1", M) for M in Z.HOSOI]
for om, ga, w in ((.00069, 0, "内"), (.00071, 0, "FAIL"), (0, .0069, "内"), (0, .0071, "FAIL"), (0, -.0071, "FAIL")):
    r = basho(); q = tsukuru(r, "W_h_48_2", nami_("h", om, ga)); o = wh({"W_h_48_2": q}); h = o["hashiri"]["W_h_48_2"]; row(f"線 11：角振動数 {100*om:+.3f} %・減衰率 {100*ga:+.2f} % は{w}", h["sen11"] == w and (w == "内" or o["kumi"] == o["i"] == o["G4"] == "未達"), str((h["sen11"], h["omega"], h["gensui"])))
for rr, w in ((3.5, "合格"), (3.2, "未達")):
    r = basho(); A1 = yoso(d=(rr*rr*2.5e-5, rr*2.5e-5, 2.5e-5)); kw = {Z.namae("3", M): tsukuru(r, Z.namae("3", M), A1[M]) for M in Z.HOSOI}; o = wh(kw); row(f"線 10t：比 {rr} は{w}", [o["tani"][k]["go"] for k in ("3:1", "3:2")] == [w]*2, str([o["tani"][k]["go"] for k in ("3:1", "3:2")]))
M6 = P1[0]
def one(what, fuda, ban, lf=None, nf=None, kumi=None, more=None, name=M6):
    q = hen(name, lf, nf); o = wh({name: q}); row(what, (q["fuda"], q["ban"]) == (fuda, ban) and (kumi is None or o["kumi"].startswith(kumi)) and (more is None or more(q, o)), f"{q['fuda']} {q['ban']} {o['kumi']} {q['wake'][:3]}")
one("died：INVALID（FAIL ではない）。1:1 は INVALID、1:2 は読む", "INVALID", 2, died(9), kumi="判定不能", more=lambda q, o: o["tani"]["1:1"]["go"] == "INVALID" and o["tani"]["1:2"]["go"] == "合格" and not o["FAIL"])
one("died を書く前に切れた（途中の bad_w）：INVALID", "INVALID", 2, lambda L: (wo(5, ("bad_w",), 1)(L) or L[:20]))
one("頭の ten が違う：INVALID が先", "INVALID", 1, lambda L: hd(ten=64)(L) or died(9)(L), kumi="判定不能")
one("頭の hyou が違う", "INVALID", 1, hd(hyou="0"*64), kumi="判定不能"); one("頭が読めない：INVALID", "INVALID", 1, lambda L: L[1:], kumi="判定不能")
one("台本の SHA が Y と違う（run980.py）：組の語を付けない", "INVALID", 5, hs("sha256", "run980.py"), kumi="付けない")
one("notes の nami_omoi980.py が Y と違う：付けない", "INVALID", 5, hs("notes", "nami_omoi980.py"), kumi="付けない")
one("notes の kotei_wb980.json が Y と違う：付けない", "INVALID", 5, hs("notes", "kotei_wb980.json"), kumi="付けない")
one("頭の設定（粘性）が違う：付けない", "INVALID", 5, hd(muL=.02), kumi="付けない")
one("線に使う欄の NaN：INVALID", "INVALID", 3, wo(7, ("kn", "dual_s"), math.nan)); one("曲線の NaN：INVALID", "INVALID", 3, nf=lambda k, x: {**x, "c1": x["c1"]*math.nan} if k == 8 else x)
one("cells が 0 でない：INVALID", "INVALID", 4, wo(7, ("cells",), [1, 0])); one("状態の cells も", "INVALID", 4, nf=lambda k, x: {**x, "cells": np.array([0, 1])} if k == 5 else x)
one("歩が欠ける", "INVALID", 7, lambda L: L[:20] + L[21:]); one("状態が欠ける", "INVALID", 7, nf=lambda k, x: None if k == 8 else x); one("停止の線を超えて done", "INVALID", 7, wo(7, ("stop", "solve"), 1e-3))
one("done も died も無い：NOT RUN", "NOT RUN", 6, lambda L: L[:30], kumi="判定不能")
# 決め 1（8189024269 の幅。外れた位置は全部 INVALID、語を付けない。FAIL が在れば表が先で未達）
def y1_(d): return lambda k, x: {**x, "y1": x["y1"] + d} if k == 0 else x
def ichi1(o): return [(o["hashiri"][m]["fuda"], o["hashiri"][m]["ban"]) for m in P1]
one("決め 1：y1 が 1 本だけ違う：位置 1 は 4 本とも INVALID、ほかの位置は読む、語を付けない", "読める", None, nf=y1_(1e-6), kumi="付けない", more=lambda q, o: ichi1(o) == [("INVALID", 5)]*4 and o["hazureta_ichi"] == ["1"] and [x["go"] for x in o["tani"].values()] == ["INVALID"]*2 + ["合格"]*4 and o["i"].startswith("付けない") and o["G4"].startswith("付けない"))
for d, uchi in ((1e-12, True), (2.9e-10, True), (3.1e-10, False)): o = wh({M6: hen(M6, nf=y1_(d))}); row(f"決め 1：y1 の差 {d:.1e}（一番大きい数 3。割って {d/3:.2e}）は{'同じ' if uchi else '違う'}。差を並べる", (o["kumi"] == "線の内") is uchi and o["kumi"].startswith("線の内" if uchi else "付けない") and any(not x["sha_onaji"] and x["sa"] > 0 for x in o["y1_tsui"]), o["kumi"])
q = hen(M6, lambda L: hd(start_sha256="0"*64)(L)); o = wh({M6: q}); row("決め 1：始めの曲線の SHA が違う：位置 1 は全部 INVALID、付けない", o["kumi"].startswith("付けない") and ichi1(o) == [("INVALID", 5)]*4)
FQ = tsukuru(basho(), "W_h_48_2", nami_("h", .001)); YQ = hen(M6, nf=y1_(1e-6))
for what, x in (("y1 の外れ", YQ), ("台本の SHA の違い", hen(M6, hs("sha256", "run980.py"))), ("頭の設定の違い", hen(M6, hd(muL=.02)))): o = wh({M6: x, "W_h_48_2": FQ}); row(f"表が先：{what}と、ほかの走りの FAIL が両方：未達で、付けない訳と P へを並べる", o["kumi"] == o["i"] == o["G4"] == "未達" and bool(o["tsukenai"]) and any("語を付けない訳" in c and "P 統括へ" in c for c in o["chui"]) and any("W_h_48_2" in c for c in o["FAIL"]), str((o["kumi"], o["chui"][:2])))
o = wh({M6: YQ, "W_h_48_1": tsukuru(basho(), "W_h_48_1", nami_("h", .001))}); row("決め 1：外れた位置の中の線 11 の外れは FAIL に数えず、読めた量の外れを並べる", o["kumi"].startswith("付けない") and not o["FAIL"] and any("W_h_48_1 は INVALID" in c and "線 11 の外" in c for c in o["chui"]), str((o["kumi"], o["FAIL"], o["chui"][:3])))
# 決め 5 の「子」：外れた位置の、log が空の走り
r = basho(); hen(M6, root=r); open(f"{r}/{M6}/log", "w").close(); KQ = Z.hashiri(r, M6, True, YS); NQ = Z.hashiri(basho(), M6, True, YS); y2 = hen(P1[1], nf=y1_(1e-6))
row("決め 5（子）：外れた位置に log が空の走り：INVALID", (KQ["fuda"], KQ["ban"]) == ("NOT RUN", 6) and ichi1(wh({M6: KQ, P1[1]: y2}))[0] == ("INVALID", 5))
row("  外れの無い位置なら NOT RUN のまま。log の無い（流していない）走りは、外れた位置でも NOT RUN", ichi1(wh({M6: KQ}))[0] == ("NOT RUN", 6) and ichi1(wh({M6: NQ, P1[1]: y2})) == [("NOT RUN", 6)] + [("INVALID", 5)]*3)
one("決め 5（丑）：area の NaN の行の後に続けて、また切れた：INVALID", "INVALID", 2, lambda L: (wo(5, ("area",), math.nan)(L) or L[:20]), kumi="判定不能")
# 後の決め 5：線に使わない欄（E ほか）の有限でない数の後に、died の行の前で切れた Wh
def kiru5(p, v=math.nan): return lambda L: wo(5, p, v)(L) or L[:20]
one("後 5：E の NaN の後に切れた：INVALID（NOT RUN ではない）。1:1 は INVALID、1:2 は読む", "INVALID", 3, kiru5(("E",)), kumi="判定不能", more=lambda q, o: o["tani"]["1:1"]["go"] == "INVALID" and o["tani"]["1:2"]["go"] == "合格" and M6 in o["INVALID"] and not o["NOT_RUN"] and not o["FAIL"] and any("E が有限でない" in x and "続け直さない" in x for x in q["wake"]))
for p, v in ((("umax_L",), math.inf), (("kin_U",), math.nan), (("kn", "drop"), math.nan), (("dG",), math.nan), (("E_step", "after"), math.nan)): one(f"  {'.'.join(p)} が {v} でも INVALID", "INVALID", 3, kiru5(p, v), kumi="判定不能")
one("  後に続けて、また切れた（最後の行でない）：INVALID", "INVALID", 3, lambda L: wo(5, ("E",), math.nan)(L) or L[:12] + [dict(resumed=9)] + L[12:20], kumi="判定不能")
one("  壊れた行の中の E の NaN でも INVALID", "INVALID", 3, lambda L: L[:20] + ['{"rec": {"k": 18, "E": NaN, "ar\n'], kumi="判定不能")
one("  正しい走りでも Infinity の欄（e_L）だけなら、切れた走りは NOT RUN のまま", "NOT RUN", 6, kiru5(("e_L",), math.inf), kumi="判定不能"); one("  done が在る走りの e_L の Infinity は、読める（前のまま）", "読める", None, wo(5, ("e_L",), math.inf), kumi="線の内")
one("  done が在る走りの E の NaN は、INVALID（前のまま）", "INVALID", 7, wo(5, ("E",), math.nan), kumi="判定不能"); one("  done が在る走りの、線にも表の記録にも使わない欄（dG）の NaN は、読んで並べる（前のまま）", "読める", None, wo(5, ("dG",), math.nan), kumi="線の内", more=lambda q, o: any("dG" in x for x in q["chui"]))
# 決め 4：読めない走りの床で語が替わる単位
one("決め 4：読めない走りの床を入れると替わる単位：付けない → 判定不能。単位と走りの名、P へ", "INVALID", 4, lambda L: wo(7, ("kn", "dual_s"), 1.5e-6)(L) or wo(8, ("cells",), [1, 0])(L), kumi="判定不能", more=lambda q, o: o["tani"]["1:2"]["go"] == "付けない" and o["tani"]["1:2"]["yuka_hashiri"] == [M6] and any("位置 1 の Delta2/Delta3" in x and M6 in x and "P 統括へ" in x for x in o["yomenai"]) and o["tani"]["2:2"]["go"] == "合格")
kw = {M6: hen(M6, died(9)), "W_h_48_2": FQ}; o = wh(kw); row("INVALID と FAIL が両方：未達", o["kumi"] == o["i"] == o["G4"] == "未達")
o = wh({M6: hen(M6, wo(7, ("kn", "dual_s"), 1.5e-6))}); row("大きい床の走り：比は「合格」でない", o["tani"]["1:1"]["go"] != "合格", o["tani"]["1:1"]["go"])
# ---------- B ----------
print("## B"); MB = basho(); AB = {d: nami_(d) for d in "lh"}; QB = {m: tsukuru(MB, m, AB[m[2]]) for m in Z.BB}; AK = AA
def bb(kw=None, **k): return Z.hantei_b({**QB, **(kw or {})}, AK, **k)
o = bb(); row("素の 2 本：線の内。G7 の 1 枚は付けない", o["kumi"] == "2 本は線の内" and o["G7"].startswith("付けない") and not o["tsukenai"], str((o["kumi"], o["tsukenai"], [g_["wake"] for g_ in o["hashiri"].values()])))
for m in Z.BB:
    d = m[2]; row(f"{m}：home が 3 回、cells を引いて a が戻る（1e-9 以下）。重心のずれを 16 時刻で記録", QB[m]["ryou"]["home_kai"] == 3 and max(abs(x - y) for x, y in zip(QB[m]["ryou"]["a"], AB[d])) < 1e-9 and all(v is not None for v in QB[m]["ryou"]["juushin_zure"]), str(QB[m]["ryou"]["home_kai"]))
c = np.load(MB + "/B_l_48_1/s_160.npz"); z0 = .5 + .5j; Ut = complex(1.2, .6)*(5/40); cc = complex(*c["cells"])/48; prev = complex(*np.load(MB + "/B_l_48_1/s_000.npz")["cells"])/48
for what, z in (("Ut を入れない", z0 - cc), ("cells を引かない", z0 + Ut), ("cells を前の数にする", z0 + Ut - prev)): row(f"中心の誤り（{what}）は値が合わない", abs(Z.a_kyokusen(c["c1"], z, "l") - AB["l"][5]) > 1e-3 and abs(Z.a_kyokusen(c["c1"], z0 + Ut - cc, "l") - AB["l"][5]) < 1e-9)
def bone(what, m, fuda, go, lf=None, nf=None, kumi=None, moto=MB):
    q = hen(m, lf, nf, moto=moto); o = bb({m: q}); h = o["hashiri"][m]; row(what, q["fuda"] == fuda and h["go"] == go and (kumi is None or o["kumi"].startswith(kumi)), f"{q['fuda']} {h['go']} {o['kumi']} {q['wake'][:3]}")
for d, om, w in (("l", .00034, "線の内"), ("l", .00036, "FAIL"), ("h", .00069, "線の内"), ("h", .00071, "FAIL")):
    m = f"B_{d}_48_1"; q = tsukuru(basho(), m, nami_(d, om)); o = bb({m: q}); row(f"線 14：{m} の角振動数 {100*om:.3f} % は{w}", o["hashiri"][m]["go"] == w, str((o["hashiri"][m]["go"], o["hashiri"][m]["omega"])))
for ga, w in ((.0069, "線の内"), (.0071, "FAIL")):
    q = tsukuru(basho(), "B_h_48_1", nami_("h", 0, ga)); o = bb({"B_h_48_1": q}); row(f"線 14：減衰率 {100*ga:.2f} % は{w}", o["hashiri"]["B_h_48_1"]["go"] == w)
L_, H_ = Z.BB
bone("died：FAIL → 未達", L_, "FAIL", "FAIL", died(9), kumi="未達"); bone("died で後の状態が無くても FAIL", H_, "FAIL", "FAIL", died(9), lambda k, x: x if k < 9 else None, kumi="未達")
bone("died の後の壊れた行が在っても FAIL", L_, "FAIL", "FAIL", lambda L: died(9)(L) + ['{"rec": {"k\n'])
bone("頭の ten が違えば、died が在っても INVALID が先", L_, "INVALID", "INVALID", lambda L: hd(ten=64)(L) or died(9)(L), kumi="判定不能")
bone("頭の hyou が違う：INVALID", H_, "INVALID", "INVALID", hd(hyou="0"*64), kumi="判定不能")
bone("線に使う欄の NaN（stop）：FAIL", L_, "FAIL", "FAIL", wo(7, ("stop", "theta"), math.nan), kumi="未達"); bone("ほかの欄（dG）の NaN も FAIL", L_, "FAIL", "FAIL", wo(7, ("dG",), math.nan), kumi="未達"); bone("曲線の NaN も FAIL", H_, "FAIL", "FAIL", nf=lambda k, x: {**x, "c1": x["c1"]*math.nan} if k == 8 else x, kumi="未達")
bone("停止の線を超えた歩（done 在り）：FAIL", L_, "FAIL", "FAIL", wo(7, ("stop", "solve"), 1e-3), kumi="未達"); bone("外の点（bad_w）：FAIL", L_, "FAIL", "FAIL", wo(7, ("bad_w",), 1), kumi="未達"); bone("  done の前に切れた走りの bad_w も FAIL", L_, "FAIL", "FAIL", lambda L: wo(7, ("bad_w",), 1)(L) or L[:20])
bone("done も died も無い：NOT RUN", H_, "NOT RUN", "NOT RUN", lambda L: L[:30], kumi="判定不能")
bone("歩が欠けて done：INVALID", L_, "INVALID", "INVALID", lambda L: L[:20] + L[21:], kumi="判定不能")
bone("記録の cells と状態の cells が違う：INVALID", L_, "INVALID", "INVALID", wo(300, ("cells",), [9, 9]))
bone("後 8：kn が無い（床の記録に要る）：done が在っても INVALID", L_, "INVALID", "INVALID", wo(7, ("kn",), None), kumi="判定不能")      # 前の版の期待は「読める・線の内」
for p in (("kn", "dual_s"), ("kn", "dual_e"), ("E_step", "visc"), ("area",), ("stop", "map"), ("bad_w",), ("cells",)): bone(f"  {'.'.join(p)} が無い：done が在っても INVALID", H_, "INVALID", "INVALID", wo(7, p, None), kumi="判定不能")
bone("  欄が無く、died も在る：FAIL が先", L_, "FAIL", "FAIL", lambda L: wo(7, ("kn",), None)(L) or died(9)(L), kumi="未達"); bone("  欄が無く、ほかの欄に有限でない数も在る：FAIL が先", L_, "FAIL", "FAIL", lambda L: wo(7, ("kn",), None)(L) or wo(9, ("dG",), math.nan)(L), kumi="未達")
bone("  書いてある歩に欄が無くて、途中で切れた：INVALID", L_, "INVALID", "INVALID", lambda L: wo(7, ("kn", "dual_s"), None)(L) or L[:30], kumi="判定不能")
bone("  元の表が B に求めない欄（B の kin_U）が無いだけなら読む", L_, "読める", "線の内", wo(7, ("kin_U",), None), kumi="2 本は線の内")
bone("頭が読めず died：FAIL", L_, "FAIL", "FAIL", lambda L: died(9)(L)[1:]); bone("頭が読めず died 無し：INVALID、語を付けない", L_, "INVALID", "INVALID", lambda L: L[1:], kumi="付けない")
bone("同じ頭 2 本・間に歩が無い：1 本と同じ", L_, "読める", "線の内", lambda L: L[:2] + L[:2] + L[2:], kumi="2 本は線の内")
bone("中身の違う頭 2 本：INVALID、語を付けない", L_, "INVALID", "INVALID", lambda L: L[:2] + [dict(head=dict(L[0]["head"], CQ=.01, x=1)), L[1]] + L[2:], kumi="付けない")
bone("決め 2：台本の SHA が Y と違う：INVALID、語を付けない", L_, "INVALID", "INVALID", hs("sha256", "stop.py"), kumi="付けない"); bone("決め 3：頭の設定（粘性）が違う：INVALID、語を付けない", L_, "INVALID", "INVALID", hd(muL=.02), kumi="付けない")
for what, lf, na_ in (("決め 2：SHA の違いと died", lambda L: hs("sha256", "stop.py")(L) or died(9)(L), "stop.py"), ("決め 3：設定の違いと有限でない数", lambda L: hd(muL=.02)(L) or wo(7, ("stop", "theta"), math.nan)(L), "muL"), ("決め 3：設定の違いと、ほかの欄の有限でない数", lambda L: hd(muL=.02)(L) or wo(7, ("dG",), math.nan)(L), "muL")):
    q = hen(L_, lf, moto=MB); o = bb({L_: q}); row(f"{what}：FAIL のまま名指し、違いを並べる。未達（G7 も）", q["fuda"] == "FAIL" and o["kumi"] == o["G7"] == "未達" and any(L_ in x and na_ in x for x in o["FAIL"]) and any("語を付けない訳" in x for x in o["chui"]), str((q["fuda"], o["kumi"], o["FAIL"])))
o = bb({L_: hen(L_, hs("sha256", "stop.py"), moto=MB), H_: tsukuru(basho(), H_, nami_("h", .00071))}); row("片方の SHA の違いと、もう片方の線 14 の外：未達、付けない訳を並べる", o["kumi"] == o["G7"] == "未達" and bool(o["tsukenai"]) and any("語を付けない訳" in x for x in o["chui"]))
bone("決め 6：ほかの欄（dG）の有限でない数と、歩の欠け（done 在り）：FAIL", L_, "FAIL", "FAIL", lambda L: wo(7, ("dG",), math.nan)(L) or L[:20] + L[21:], kumi="未達"); bone("  線に使う欄の有限でない数と、欄の欠け：FAIL", L_, "FAIL", "FAIL", lambda L: wo(7, ("stop", "map"), math.nan)(L) or wo(9, ("stop", "map"), None)(L), kumi="未達")
sen_ = lambda L: L[1]["lines"].update(curve=1.)
bone("決め 7：lines が停止の線の式と違う：INVALID", L_, "INVALID", "INVALID", sen_, kumi="判定不能"); bone("  途中で切れた走りの cells の違いも INVALID", L_, "INVALID", "INVALID", lambda L: wo(20, ("cells",), [9, 9])(L) or L[:30], kumi="判定不能")
bone("  lines の違いと died：FAIL が先", L_, "FAIL", "FAIL", lambda L: sen_(L) or died(9)(L), kumi="未達"); bone("  cells の違いと有限でない数：FAIL が先", L_, "FAIL", "FAIL", lambda L: wo(300, ("cells",), [9, 9])(L) or wo(7, ("dG",), math.nan)(L), kumi="未達")
q = tsukuru(basho(), L_, np.r_[AB["l"][0], np.abs(AB["l"][1:]) + .01]); o = bb({L_: q}); row("符号が替わらない a：試しにならない → 判定不能", o["hashiri"][L_]["go"] == "試しにならない" and o["kumi"] == "判定不能", o["hashiri"][L_]["go"])
hz = np.array([(-1)**j for j in range(16)], float)*.9; q = tsukuru(basho(), L_, hz); o = bb({L_: q}); row("当てはめが収束しない：行 8（読めない → 判定不能）", o["hashiri"][L_]["go"] == "読めない" and o["kumi"] == "判定不能", o["hashiri"][L_]["go"])
q = tsukuru(basho(), H_, nami_("h", .0005)); row("滴で線が違う：.05 % は重い滴で内、軽い滴の線なら外", bb({H_: q})["hashiri"][H_]["go"] == "線の内" and Z.SEN_OMEGA["l"] < .0005 < Z.SEN_OMEGA["h"])
# ---------- S0・P0・入口 ----------
print("## 床の S0・P0、入口")
def s0(name="S0_h_48_1", f=None, kiru=None, r=None):
    """時刻 1 までの全部の歩と done。f(L) は行の並びを直す（並びを返さなければ、その場の直し）"""
    n = int(name.split("_")[2]); tau = 1.8/n**2; K = round(.375/tau); r = r or basho(); h = dict(Z.atama("W_h_48_1"), name=name, kind="S0", N=n, Nc=2*n//3, M=round(1/tau), NTH=64*(2*n//3), center=[.5, .5], T=1., tau=tau, force=False, load=False, ten=64, hyou=A.SM_SHA)
    L = [dict(head=h)] + [dict(rec=dict(k=k, u_rho=1e-13*(1 + (k == K)) if k <= K else 9e-13)) for k in range(h["M"] + 1)] + [dict(done=True)]; L = f and f(L) or L; kiroku(name, L[:kiru], r); return f"{r}/{name}"
D48 = s0(); row("S0_h：時刻 .375 までの最大", Z.yomu_s0(D48) == ("S0_h_48_1", 2e-13, []) and Z.yomu_s0(s0("S0_h_24_1")) == ("S0_h_24_1", 2e-13, []))
for w, d in (("S0_l の名", D48.replace("S0_h", "S0_l")), ("滴が l の頭", s0(f=lambda L: L[0]["head"].update(drop="l"))), ("切れた", s0(kiru=100)), ("渡していない", None)): row(f"S0：{w} なら開かない", "開かない" in (tomaru(lambda: Z.yomu_s0(d)) or ""))
# 後の決め 13：格子 48 は時刻 .375 が歩 480、終わりが歩 1280。格子 24 は 120 と 320
def futa(f=None, f24=None): r = basho(); s0("S0_h_24_1", f24, r=r); return s0(f=f, r=r)
SHIN = lambda k: lambda L: L[:1 + k] + [dict(died=k, why="x")]
row("後 13：両方とも使えるなら、格子 48", Z.yomu_s0(futa()) == ("S0_h_48_1", 2e-13, []))
for w, f in (("時刻 .375 の後の died", SHIN(700)), ("時刻 .375 の前の died", SHIN(300)), ("最後の歩の後の died", lambda L: L[:-1] + [dict(died=1280, why="x")]), ("時刻 .375 の後の歩の欠け（done 在り）", lambda L: L[:900] + L[901:]), ("時刻 .375 の後で切れた", lambda L: L[:1000]), ("歩はそろい done が無い", lambda L: L[:-1])):
    q = Z.yomu_s0(futa(f)); row(f"後 13：格子 48 に{w}：使わず、格子 24 へ。訳を並べる", q[:2] == ("S0_h_24_1", 2e-13) and len(q[2]) == 1 and q[2][0].startswith("S0_h_48_1："), str(q))
for w, d in (("格子 48 に時刻 .375 の後の died、格子 24 は無い", s0(f=SHIN(700))), ("両方に時刻 .375 の後の died", futa(SHIN(700), SHIN(200)))): e = tomaru(lambda: Z.yomu_s0(d)) or ""; row(f"後 13：{w}：開かない。両方の名を書く", "開かない" in e and "S0_h_48_1" in e and "S0_h_24_1" in e, e)
row("  格子 24 だけを渡し、時刻 .375 の後の died：開かない", "開かない" in (tomaru(lambda: Z.yomu_s0(s0("S0_h_24_1", SHIN(200)))) or ""))
row("  置き場が別なら、2 つ渡せる（渡す順に依らない）", Z.yomu_s0([s0("S0_h_24_1"), s0(f=SHIN(700))])[0] == "S0_h_24_1" and Z.yomu_s0([s0("S0_h_24_1"), D48])[0] == "S0_h_48_1")
row("  格子 48 の頭が違う時は、次へ移らずに止まる（前のまま）", "頭が違う" in (tomaru(lambda: Z.yomu_s0(futa(lambda L: L[0]["head"].update(drop="l")))) or ""))
PR = basho()
for d in "lh":
    n = f"P0_{d}_36_1"; kiroku(n, [dict(head=dict(name=n, drop=d, N=36, M=720, T=1., ten=256, hyou=Z.G7_SHA))] + [dict(rec=dict(k=k, kin_U=2e-20 if k <= 270 else 1.)) for k in range(300)], PR)
p0 = {d: Z.yomu_p0(PR, d) for d in "lh"}; o = bb(p0=p0); row("P0：歩 270 までの √(2 kin_U)、F_B の P0 の分", abs(p0["l"][0] - 2e-10) < 1e-20 and abs(o["hashiri"][L_]["F_B_P0"]*Z.waru("l") - 2e-9) < 1e-18 and o["hashiri"][H_]["F_B_nokori"] is not None)
row("P0 が無ければ、その分は無いと書き、語は替わらない", Z.yomu_p0(basho(), "l")[0] is None and bb(p0={"l": (None, "x"), "h": (None, "x")})["kumi"] == "2 本は線の内")
o = bb(waku={"W_l_48_1": dict(a=(np.array(QB[L_]["ryou"]["a"]) + 1e-3).tolist(), s=[SK["l"].real, SK["l"].imag])}); row("W との差を書く", abs(o["hashiri"][L_]["W_sa"]["a_rms"] - 1e-3) < 1e-12)
NM = []; mon = lambda v, k: NM.append((v, k)) or "0"*40
def yobu(*a, nmon=mon):
    b = io.StringIO()
    with contextlib.redirect_stdout(b): e = tomaru(lambda: Z.main(list(a), nmon))
    return e, b.getvalue()
e, b = yobu(MOTO, "--shu", "Wh"); row("値を開かない読み：札だけ、門を呼ばない", e is None and b.count("：読める（") == 12 and "値は開いていない" in b and "|" not in b and not NM)
e, b = yobu(MOTO, "--shu", "Wh", "--dan", "1"); row("--dan 1：段 1 の 4 本の札だけ", e is None and b.count("：読める（") == 4)
e, b = yobu(MOTO, "--shu", "Wh", "--dan", "1", "--hiraku"); row("--dan 1 と --hiraku は止まる（組の名 980-Wh-256-dan1 を言う）", bool(e) and "開かない" in e and "980-Wh-256-dan1" in e and not NM)
F = OUT + "/o.json"; AR = (MOTO, "--shu", "Wh", "--hiraku", "--ki", YR, "--y", Y, "--s0", D48, "--out", F)
e, b = yobu(*AR); o = json.load(open(F)); row("Wh の端から端まで：門に固定の版と組を聞く", e is None and NM == [(Z.HYOU, "980-Wh-256-dan2")] and "12 本：線の内" in b and o["kumi"] == "線の内" and o["kai"], str((e, NM, o.get("kumi"))))
print("\n".join("    " + x for x in b.splitlines()[:6] + b.splitlines()[-4:]))
F2 = OUT + "/o2.json"; e, b = yobu(*AR[:-3], futa(SHIN(700)), "--out", F2); o = json.load(open(F2)) if os.path.exists(F2) else {}; row("後 13：端から端まで：使った S0 の名と、使わなかった S0 の訳を書く", e is None and "床の S0：S0_h_24_1" in b and "使わなかった床の S0：S0_h_48_1：止まった" in b and o["S0"]["hashiri"] == "S0_h_24_1", str(e))
def damena(v, k): raise SystemExit("開かない：許しの行が無い")
os.remove(F); e, b = yobu(*AR, nmon=damena); row("許しの行が無いと、値を出さずに止まる", "許し" in (e or "") and "|" not in b and not os.path.exists(F))
FB = OUT + "/b.json"; BA = (MB, "--shu", "B", "--hiraku", "--ki", YR, "--y", Y, "--out", FB); G7Y = ("--g7yomi", "8190000000")
NM.clear(); e, b = yobu(*BA, "--p0", PR); row("決め 8：G7 の段 2 の読みの番号が無ければ、B は開かない（門も呼ばない）", "G7 の段 2" in (e or "") and not NM and "|" not in b)
e, b = yobu(*BA, "--p0", "nashi", *G7Y); row("決め 8：「床なし」では開けない", "床なし" in (e or "") and not NM and "|" not in b)
e, b = yobu(*BA, "--p0", PR, *G7Y); row("B の端から端まで：組は 980-B-256。「発散」は見ていないと書く（決め 7・9）", e is None and "B の 2 本：2 本は線の内" in b and "密度が 1000 倍" in b and "「発散」は、表に定めが無いので見ていない" in b and NM == [(Z.HYOU, "980-B-256")], str(e))
print("\n".join("    " + x for x in b.splitlines()[-5:]))
e, b = yobu(*BA, *G7Y); row("B は --p0 が要る", "--p0" in (e or ""))
os.remove(FB); e, b = yobu(*BA, "--p0", basho(), *G7Y); row("決め 8：置き場は在るが P0 が読めない時は、元の表の字のとおり「P0 の分は無い」で、語は替わらない", e is None and b.count("P0 の分 は無い（P0_") == 2 and "B の 2 本：2 本は線の内" in b, str(e))
r = basho(); [os.symlink(f"{MOTO}/{m}", f"{r}/{m}") for m in Z.WH[:-1]]; a2 = (r,) + AR[1:]; e, b = yobu(*a2); row("流していない走りが在ると、番号が無い限り開かない", "終わっていない" in (e or "") and "|" not in b); e, b = yobu(*a2, "--kime", "8190000000"); row("  番号が在れば開き、判定不能", e is None and "12 本：判定不能" in b)
k2 = OUT + "/ki2"; shutil.copytree(YR, k2, ignore=shutil.ignore_patterns(".git")); open(k2 + "/design/checks/980_dai/nami_omoi980.py", "a").write("\n"); e, b = yobu(*[k2 if x == YR else x for x in AR]); row("--ki の木が Y と違うと開かない", "Y と違う" in (e or "") and "|" not in b)
# ---------- 中断の際の珍しい形（8191212943） ----------
print("## 中断の際の珍しい形は、開かない")
def mezu(what, lf, shape, kouho=None, moto=MOTO, names=Z.WH, shu="Wh", raw=None):
    r = basho(); m = names[0]; [os.symlink(f"{moto}/{x}", f"{r}/{x}") for x in names[1:]]; hen(m, lf, moto=moto, root=r); raw and open(f"{r}/{m}/log", "a").write(raw)
    NM.clear(); ar = [r] + list(AR[1:]) if shu == "Wh" else [r, "--shu", "B", "--hiraku", "--ki", YR, "--y", Y, "--p0", PR, *G7Y, "--out", FB]
    e, b = yobu(*ar); e = e or ""; row(what, (shape in e and m in e and not NM and "|" not in b) if shape else (e == "" and bool(NM)), e[:200]); row(f"  「{kouho}」の候補の字", f"{m}：「{kouho}」の候補" in e and f"「{'判定不能' if kouho == '未達' else '未達'}」の候補" not in e + b) if kouho else None
mezu("改行の無い書きかけの行：開かない", lambda L: L[:30], "改行の無い書きかけの行", raw='{"rec": {"k')
mezu("頭の重なり（Wh）：開かない", lambda L: L[:2] + L, "頭の重なり")
mezu("died と壊れた行（Wh）：開かず、「判定不能」の候補と書く（決め 10）", lambda L: died(9)(L) + ['{"x\n'], "壊れた行", "判定不能")
mezu("終わった走りの壊れた行（Wh）：開かない（決め 10）", lambda L: L[:30] + ['{"x\n'] + L[30:], "壊れた行"); mezu("終わった走りの壊れた行（B）：開かない", lambda L: L[:30] + ['{"x\n'] + L[30:], "壊れた行", moto=MB, names=Z.BB, shu="B")
mezu("died と壊れた行（B）：開かず、「未達」の候補と書く", lambda L: died(9)(L) + ['{"x\n'], "壊れた行", "未達", moto=MB, names=Z.BB, shu="B")
mezu("線に使う欄の NaN の在る、切れた走り：候補と書く", lambda L: wo(7, ("kn", "dual_s"), math.nan)(L) or L[:30] + L[:1], "頭の重なり", "判定不能")
mezu("died の行の前に切れた形：開かない", lambda L: wo(5, ("bad_w",), 1)(L) or L[:20], "died の行の前に切れた形")
mezu("後 5：E の NaN の後に切れた Wh：開かず、「判定不能」の候補と書く", lambda L: wo(5, ("E",), math.nan)(L) or L[:20], "died の行の前に切れた形", "判定不能")
mezu("  e_L の Infinity だけで切れた Wh は、珍しい形でなく「終わっていない走り」で止まる", lambda L: wo(5, ("e_L",), math.inf)(L) or L[:20], "終わっていない走りが在る")
mezu("後 8：欄が無くて途中で切れた B：札は INVALID でも、番号が無い限り開かない", lambda L: wo(7, ("kn", "dual_s"), None)(L) or L[:30], "終わっていない走りが在る", moto=MB, names=Z.BB, shu="B")
mezu("B：同じ頭 2 本・間に歩が無い（決まった形）は開く", lambda L: L[:2] + L[:2] + L[2:], None, moto=MB, names=Z.BB, shu="B")
mezu("B：中身の違う頭 2 本：開かない", lambda L: L[:2] + [dict(head=dict(L[0]["head"], x=1)), L[1]] + L[2:], "頭の重なり", moto=MB, names=Z.BB, shu="B")
bone("頭が読めず died 無し、線に使う欄に有限でない数：FAIL（P1）", L_, "FAIL", "FAIL", lambda L: wo(7, ("stop", "theta"), math.nan)(L) or L[1:])
bone("  ほかの欄の有限でない数でも FAIL", L_, "FAIL", "FAIL", lambda L: wo(7, ("dG",), math.nan)(L) or L[1:])
print(f"\n{KZ[0]} 行、外れ {len(BAD)}"); [print("外れ：" + x) for x in BAD]; sys.exit(bool(BAD))
