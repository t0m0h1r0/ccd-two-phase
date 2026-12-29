"""段 2 の台本 a の試し（作った入力だけ）：python tameshi_wla2.py KI OUT。先に、土台の試し tameshi_wla.py の全部を、段 2 の読みに差し替えて流し、その後に始めの速度 y1 の場合を足す。"""
import sys, os; HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); import yomu_wla2 as Z, yomu_wla as Y
Y.hashiri = Z.hashiri; Y.hantei = lambda Q, dan, s0=None, aa=None: Z.hantei(Q, s0, aa) if dan == 2 else Z._hantei(Q, dan, s0, aa)      # 段 1 の読みは土台のまま
src = open(HERE + "/tameshi_wla.py").read(); i = src.index('print(f"\\n{KZ[0]} 行'); exec(compile(src[:i], "tameshi_wla.py", "exec")); DO = KZ[0]
# ---------- 始めの速度 y1（8189024269 の 1） ----------
print("## 段 2：始めの速度 y1")
N_ = 40; Y0 = np.r_[3., np.sin(np.arange(N_ - 1.))]; Y1 = Y0/4      # 最大が 3 と、1 より小さい物
def hy(name, y, **k):
    """s_000 の y1 を y にした走り。y が None なら欄を消す"""
    def c(j, x):
        if k.get("c"): x = k["c"](j, x)
        if x is None or j: return x
        x = dict(x); x.pop("y1"); return x if y is None else {**x, "y1": y}
    q = {n: v for n, v in k.items() if n != "c"}; return ippon(name, c_kowasu=c, **q)
P2 = [Y.namae("2", M) for M in Y.HOSOI]; SN = lambda g: all(g[k].startswith("付けない（始めの速度 y1") for k in ("kumi", "i", "G4"))
def yon(ys, **k): return {m: v for x, y in zip(P2, ys) for m, v in hy(x, y, **k).items()}
def dy(y, d, j=5): y = y.copy(); y[j] += d; return y
IT = lambda g: [x for x in g["y1_tsui"] if x["ichi"] == "格子 48・位置 2"]; FU = lambda g, ms: [g["hashiri"][m]["fuda"] for m in ms]
g = kae(yon([Y0]*4)); row("無傷：3 つの位置の 6 対ずつ、SHA が同じで差 0 も並べる。線の内", g["kumi"] == "線の内" and len(g["y1_tsui"]) == 18 and all(x["sha_onaji"] and x["onaji"] and x["sa"] == 0 for x in g["y1_tsui"]) and not g["chui"] and not g["y1_wakare"])
for w, Yb, d, ok in (("max|y1| = 3：差 .99e-10 は同じ", Y0, 3*.99e-10, 1), ("max|y1| = 3：差 1.01e-10 は超え", Y0, 3*1.01e-10, 0), ("max|y1| = .75（1 で割る）：.99e-10 は同じ", Y1, .99e-10, 1), ("max|y1| = .75：1.01e-10 は超え", Y1, 1.01e-10, 0), ("max|y1| = 3：1 で割れば超える差 2e-10 も同じ", Y0, 2e-10, 1), ("max|y1| = .75：.75 で割れば超える差 .9e-10 も同じ", Y1, .9e-10, 1)):
    g = kae(yon([Yb, dy(Yb, d), Yb, Yb])); x = IT(g); bad = [y for y in x if not y["onaji"]]; row(w, (g["kumi"] == "線の内" and not bad and sum(not y["sha_onaji"] for y in x) == 3 and all(abs(y["sa"]/(d/max(np.abs(Yb).max(), 1)) - 1) < 1e-4 for y in x if not y["sha_onaji"])) if ok else (SN(g) and len(bad) == 3 and FU(g, P2) == ["INVALID"]*4), str(bad[:1])[:150])
z = np.zeros(N_); g = kae(yon([z, dy(z, 1e-10), z, z])); h = kae(yon([z, dy(z, np.nextafter(1e-10, 1)), z, z])); row("線ちょうど 1e-10 は同じ、1 つ上の数は超え", g["kumi"] == "線の内" and SN(h))
g = kae(yon([z, dy(z, .6e-10), dy(z, 1.2e-10), dy(z, .6e-10)])); row("隣どうしは同じでも、端の対が超えれば位置の全部が INVALID（対の全部を見る）", SN(g) and [(y["a"], y["b"]) for y in IT(g) if not y["onaji"]] == [(P2[0], P2[2])] and FU(g, P2) == ["INVALID"]*4)
Q1 = yon([Y0, dy(Y0, 1e-6), Y0, Y0]); g = kae(Q1); row("1 本だけ超える：その位置の 4 本だけ INVALID、ほかの位置は読む。SHA・差・走りの名を並べる", SN(g) and [m for m, x in g["hashiri"].items() if x["fuda"] != "読める"] and sorted(m for m, x in g["hashiri"].items() if x["fuda"] != "読める") == sorted(P2) and [g["tani"][k]["go"] for k in ("1:1", "2:1", "2:2", "3:2")] == ["合格", "INVALID", "INVALID", "合格"] and len([x for x in g["chui"] if x.startswith("始めの速度 y1 の差が幅を超えた対") and P2[1] in x]) == 3 and len(HS(g)) == 2 and not g["hajime_wakare"] and len(g["y1_wakare"]["格子 48・位置 2"]) == 2)
row("  読めた量の線の内外は残る", g["tani"]["2:1"]["ryoutan"] == "合格" and g["hashiri"]["W_l_48_2"]["sen11_naigai"] == "内" and not g["FAIL"]); g = kae(yon([Y0, Y0, dy(Y0, 1e-6), dy(Y0, 1e-6)])); row("2 本ずつに割れる：どれも選ばない", SN(g) and FU(g, P2) == ["INVALID"]*4 and sum(not y["onaji"] for y in IT(g)) == 4)
g = kae({**Q1, **ippon("W_l_48_1", nami(s_(.001, 0)))}); row("ほかの位置に FAIL：語は付けず、FAIL を並べる", SN(g) and any("線 11 の外：W_l_48_1" in x for x in g["FAIL"])); q = dict(Q1); q.update(hy("W_l_48_2", Y0, a=nami(s_(.001, 0)))); g = kae(q); row("その位置の線の外は FAIL に数えず、並べる", SN(g) and not g["FAIL"] and any("線 11 の外" in x for x in g["chui"]))
g = kae({**yon([Y0]*4), **hy(P2[1], dy(Y0, 1e-6), kowasu=niru(tochuu))}); row("超えた 1 本が途中で切れた走りでも、全部 INVALID", SN(g) and FU(g, P2) == ["INVALID"]*4); g = kae({**Q1, P2[3]: Y.hashiri(basho(), P2[3])}); row("始まっていない走りは NOT RUN のまま。対は在る走りだけ", SN(g) and FU(g, P2) == ["INVALID"]*3 + ["NOT RUN"] and len(IT(g)) == 3)
g = kae({**Q1, **hy(P2[1], dy(Y0, 1e-6), kowasu=owari(9, "x"), c=lambda k, x: x if k < 9 else None)}); row("超えた 1 本が died：その走りの訳は「止まった」が先", SN(g) and g["hashiri"][P2[1]]["ban"] == 2 and FU(g, P2) == ["INVALID"]*4)
g = kae({**yon([Y0]*4), **hy(P2[1], dy(Y0, 1e-12), kowasu=niru(tochuu))}); row("途中の走りで、差が幅の内：NOT RUN のまま（判定不能）", g["kumi"] == "判定不能" and FU(g, P2)[1] == "NOT RUN" and all(y["onaji"] for y in IT(g)))
a2 = A0[120].copy(); a2[0] += 1e-9; g = kae({**yon([Y0]*4), **hy(P2[1], dy(Y0, 1e-6), a=a2)}); row("曲線の SHA も y1 も違う：両方の訳を書く", all(x in g["kumi"] for x in ("付けない", "始めの状態の SHA", "始めの速度 y1")) and g["hajime_wakare"] and g["y1_wakare"]); g = kae({**yon([Y0]*4), **hy(P2[1], Y0, a=a2)}); row("曲線の SHA だけ違う（y1 は同じ）：曲線の決め（SHA の一致）のまま INVALID", HN(g) and "y1" not in g["kumi"] and FU(g, P2) == ["INVALID"]*4 and all(y["onaji"] for y in IT(g)))
g = kae(yon([Y0, dy(Y0, NAN), Y0, Y0])); row("y1 に NaN：「以下」にならないので超え", SN(g) and FU(g, P2) == ["INVALID"]*4); g = kae(yon([Y0, Y0[:-1], Y0, Y0])); row("y1 の長さが違う：同じと言えないので超え", SN(g) and any("長さが違う" in x for x in g["chui"]))
g = kae(yon([Y0, None, Y0, Y0])); row("done の在る走りに y1 の欄が無い：欠け（その走りだけ INVALID、判定不能）。ほかの対は照らす", g["kumi"] == "判定不能" and FU(g, P2) == ["読める", "INVALID", "読める", "読める"] and g["hashiri"][P2[1]]["ban"] == 7 and len(IT(g)) == 3); g = kae({**yon([Y0]*4), **hy(P2[1], None, kowasu=niru(tochuu))}); row("  途中の走りなら NOT RUN のまま、並べる", FU(g, P2)[1] == "NOT RUN" and any("y1" in x for x in g["hashiri"][P2[1]]["chui"]))
g = kae({**hy("W_l_24_1", Y0), **hy("W_l_36_1", None)}); row("段 1 の 2 本は対が無い：y1 の違い・欠けで札は替わらない", g["kumi"] == "線の内" and not any("W_l_24" in x["a"] + x["b"] or "W_l_36" in x["a"] + x["b"] for x in g["y1_tsui"])); g = kae(yon([Y0]*4)); row("位置どうしの y1 の違いは数えない", g["kumi"] == "線の内" and len({x for m, x in g["y1_sha"].items() if x}) == 2)
# ---------- 子・丑（8190287283） ----------
print("## 段 2：log が空の走りと、途中の行の外れ")
kara = niru(lambda L: L.clear()); g = kae({**yon([Y0]*4), **hy(P2[1], dy(Y0, 1e-6), kowasu=kara)}); row("子：y1 が外れる位置の log が空の走り → INVALID（NOT RUN でない）。位置の 4 本とも INVALID", SN(g) and FU(g, P2) == ["INVALID"]*4 and any("log が空" in x for x in g["hashiri"][P2[1]]["wake"]), str(FU(g, P2)))
a3 = A0[120].copy(); a3[0] += 1e-9; g = kae({**yon([Y0]*4), **hy(P2[1], Y0, a=a3, kowasu=kara)}); row("子：始めの曲線が外れる位置の log が空の走り → INVALID", FU(g, P2) == ["INVALID"]*4 and g["kumi"].startswith("付けない"), str(FU(g, P2)))
g = kae({**yon([Y0]*4), **hy(P2[1], Y0, kowasu=kara)}); row("外れの無い位置の log が空の走りは、NOT RUN のまま", FU(g, P2) == ["読める", "NOT RUN", "読める", "読める"] and g["kumi"] == "判定不能", str(FU(g, P2)))
g = kae({**yon([Y0]*4), **hy(P2[1], dy(Y0, 1e-6), kowasu=kara), P2[3]: Y.hashiri(basho(), P2[3])}); row("log の無い走り（始まっていない）は、外れる位置でも NOT RUN のまま", FU(g, P2)[1] == "INVALID" and FU(g, P2)[3] == "NOT RUN", str(FU(g, P2)))
g = kae(ippon(P2[1], kowasu=niru(lambda L: tochuu(wo(("bad_w",), 1e-9, 30)(L) or L)))); row("丑：途中の行の bad_w の後で切れた走りは INVALID（土台の直し）", g["hashiri"][P2[1]]["fuda"] == "INVALID" and g["hashiri"][P2[1]]["ban"] == 2, str(g["hashiri"][P2[1]]["wake"])[:150])
# ---------- 床の割る数、入口 ----------
print("## 段 2：床の割る数と入口")
w = Y.EPS*math.sqrt(8*math.pi*Y.GAM*Y.R); g = kae(); row("床の割る数は式 eps sqrt(8 pi gamma R)（5 桁に丸めた .80836 eps ではない）", Y.WARU == w and w != .80836*Y.EPS and abs(w/(.80836*Y.EPS) - 1) < 1e-5 and all(abs(x["F_a"]*w/(x["e_wa"] + 10*S0[1]) - 1) < 1e-14 for m, x in g["hashiri"].items() if "F_a" in x), f"{w:.10f}")
def yobu2(*a, nmon=mon):
    b = io.StringIO()
    with contextlib.redirect_stdout(b): e = tomaru(lambda: Z.main(list(a), nmon))
    return e, b.getvalue()
r2 = basho(); [os.symlink(os.path.abspath(f"{MOTO}/{m}"), f"{r2}/{m}") for m in Y.ZENBU if m not in P2]
def oku(m, y): tsukuru(r2, m, A0[Y.toku(m)[2]], e_kiroku(m, F0), c_kowasu=lambda k, x: {**x, "y1": y} if k == 0 else x)
[oku(m, dy(Y0, 1e-11*i)) for i, m in enumerate(P2)]; NM.clear(); G = OUT + "/g.json"; AR = (r2, "--hiraku", "--ki", KI, "--out", G, "--s0", D48); e, b = yobu2(r2); row("値を開かない読み：札だけで、y1 の差も出さない", e is None and b.count("：読める（") == 14 and "差" not in b and not NM)
e, b = yobu2(*AR); o = json.load(open(G)); row("端から端まで：許しの組は dan2 だけ。18 対の差を画面と json に並べ、14 本を読む", e is None and NM == [(Y.HYOU, "980-Wl-256-dan2")] and b.count(" と W_l_48") == 18 and "14 本：線の内" in b and o["kumi"] == "線の内" and len(o["y1_tsui"]) == 18 and sum(not x["sha_onaji"] for x in o["y1_tsui"]) == 6 and "床 F_a の 2 つの分" in b and set(o["daihon"]) == {"yomu_wla2.py", "yomu_wla.py"}); print("\n".join("    " + x for x in b.splitlines()[:12] + b.splitlines()[-6:]))
shutil.rmtree(f"{r2}/{P2[2]}"); oku(P2[2], dy(Y0, 1e-7)); e, b = yobu2(*AR); row("超えた対が在る時：画面の組の語が「付けない」で、線の内の文は出ない", e is None and "14 本：付けない（始めの速度 y1" in b and "書いてよい文" not in b and "**超えた**" in b)
e, b = yobu2(*AR, nmon=damena); row("許しの行が無いと、値を出さずに止まる", "許し" in e and "|" not in b); e, b = yobu2(*AR[:-2]); row("--s0 が無いと、値を出さずに止まる", "S0" in e and "|" not in b); shutil.rmtree(f"{r2}/{P2[2]}"); e, b = yobu2(*AR); row("終わっていない走りが在ると、P 統括の番号が無い限り開かない", "終わっていない" in e and "|" not in b); e, b = yobu2(*AR, "--kime", "8189024269"); row("  番号が在れば開き、判定不能", e is None and "14 本：判定不能" in b)
import subprocess; k3 = OUT + "/dodai"; os.makedirs(k3); shutil.copy(HERE + "/yomu_wla2.py", k3); open(k3 + "/yomu_wla.py", "w").write(open(HERE + "/yomu_wla.py").read() + "\n"); q = subprocess.run([sys.executable, "-B", k3 + "/yomu_wla2.py", r2], capture_output=True, text=True); row("土台の yomu_wla.py が 1 字でも違うと、止まる", q.returncode != 0 and "土台" in q.stderr)
print(f"\n{KZ[0]} 行（土台の試し {DO}、段 2 の足し {KZ[0] - DO}）、外れ {len(BAD)}"); [print("外れ：" + x) for x in BAD]; sys.exit(bool(BAD))
