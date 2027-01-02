"""#1328：止まった歩の前の状態から、歩を進めずに重ね直しの写し（theta）の列だけを、2 つの点の数で書く試し。4 つの組（M4・G7・B・W）で同じ 1 本。
theta1328.sh から流す。出すのは、写しの列（回ごとの残り）・停止の線・表の行の語だけ。状態の中身・エネルギー・速さは出さない。例外は型の名だけ。
表は design/checks/980_m4_shindan.md の 5 節の字のまま（a_j ＝ j 回写した後の値）。形は #1044 の theta1044.py。
  theta1328.py OUT/走りの名 --kumi 組 --jotai 状態 --ten m1 m2 --so auto|L|H --yobidashi theta --why 値 [--hyou SHA] [--daiko 名]
  theta1328.py --kami                                手書きの列で、表の行を 1 つずつ出す（NumPy も走りの木も使わない）
  theta1328.py OUT/走りの名 --tsukuru 状態のファイル    円に作った渦を入れた、作り物の状態を書く（印 tsukutta つき）"""
import sys, os, io, re, math, time, argparse, contextlib, subprocess
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(HERE + "/../../.."); FILES = ("theta1328.py", "theta1328.sh"); KYOKA = "1328-theta"
# 組 → 走りを組み立てる台本（$KI/design/checks/980_dai の下）。M4・G7 は run980、重い W と B は wb980（読み込んだ後に tasu() が run980 に足す）。--daiko で替えられる
DAIKO = dict(M4="run980", G7="run980", B="wb980", W="wb980")
KAI = 6                                      # 写しの回数。線に届いても止めない
ATTR = ("prepare", "D", "T3", "RM", "home", "CELLS", "z0", "TAU", "U", "N", "NC", "A0")     # #1044 の台本が使った口
YOMANAI = "読まない（同じ止まりが出ていない）"; KAISUU = "②の回数の側（6 回目でもまだ減っている）"; HYOUHON = "①標本の不足（式 `m⁻³` なら増えは 1/8）"; SOKO = "①ではない（点で下がらない底）"; WAKARAN = "分からない"

# ---- 読み（表の行。上から順に、始めに当たった行） ----
def todoku(a, t): return any(x <= t for x in a)              # 走りは、届いた回で写しを止める
def mean(v): return sum(v)/len(v)
def gyou(a, b, t, why):
    """1 つの相。a・b ＝ 1 つめ・2 つめの点の数の列（a_0〜a_6）。why が None の相は、why と照らさない。行 1 の「2 相とも届く」と有限でない数は yomu が先に見る"""
    if why is not None and not abs(a[6]/why - 1) <= .01: return 1, YOMANAI
    if all(a[j] <= .9*a[j - 1] for j in range(3, 7)) and a[6] <= a[2]/2: return 2, KAISUU
    da, db = ([c[j] - c[j - 1] for j in range(3, 7)] for c in (a, b))
    if all(d > 0 for d in da) and max(da) - min(da) <= .1*mean(da) and abs(mean(db)) <= mean(da)/4 and b[6] <= t: return 3, HYOUHON
    if all(min(c[3:7]) > 0 and max(c[3:7])/min(c[3:7]) <= 1.1 and c[6] > t for c in (a, b)) and .5 <= mean(b[3:7])/mean(a[3:7]) <= 2: return 4, SOKO
    return 5, WAKARAN
def yomu(o, m1, m2, t, why, so="auto"):
    """[(相, 行, 語)]。o[点の数][相] ＝ 列"""
    if all(todoku(o[m1][p], t) for p in "LH") or not all(math.isfinite(x) for m in o for c in o[m].values() for x in c): return [("LH", 1, YOMANAI)]
    yomi = [p for p in "LH" if not todoku(o[m1][p], t)]          # 読む相は、1 つめの点の数で届かなかった相
    r = [(p, *gyou(o[m1][p], o[m2][p], t, why if p == yomi[0] else None)) for p in yomi]     # why と照らすのは、両方なら先に写す L
    return r if so == "auto" else [x for x in r if x[0] == so]

# ---- 写しの列 ----
class Owari(Exception): pass
def retsu(stop, call):
    """本物の写し 1 本を、線に届かない形にして 6 回まで回し、stop.py が残す列を取る（写しの式は替えない）"""
    moto = stop.line; stop.line = lambda k: -1.0 if k == "theta" else moto(k)
    try: call()
    except RuntimeError as e:
        if not str(e).startswith("stop line not reached: theta "): raise
    finally: stop.line = moto
    a = [float(v) for v in stop.LOG["theta_it"][-1]]
    if len(a) != KAI + 1: raise AssertionError
    return a
def ippo(Q, stop, f, k, ms, byou):
    """{点の数: {相: 列}}。写しの手前まで 1 度だけ。歩は終えない"""
    import numpy as np
    D, T3 = Q.D, Q.T3; q = np.load(f); P, y, cells = Q.RM.space(q["c1"]), q["y1"], q["cells"]; stop.LOG.clear(); D.RESID.clear(); P, y, cells = Q.home(P, y, cells); Q.CELLS[:] = cells
    D.ZEX.update(z=Q.z0 + k*Q.TAU*complex(*Q.U) - complex(*cells)/Q.N, t=k*Q.TAU); D.STAGE.update(t=(k + .5)*Q.TAU, z=D.ZEX["z"], save=""); o = {}; moto, nth = T3.fit_theta, T3.NTH; t0 = time.time()
    def hakaru(Sm, ph, ym, c0, c1, tau, X, Z):
        byou["写しの手前"] = time.time() - t0
        for m in ms:
            T3.NTH = m*Q.NC; o[m] = {}
            for p in "LH": s = time.time(); o[m][p] = retsu(stop, lambda: moto(Sm, p, ym, c0, c1, tau, X[:1], Z[:1])); byou[f"{m} 点 {p}"] = time.time() - s
        raise Owari
    T3.fit_theta = hakaru
    try: T3.step(P, y, Q.A0, k*Q.TAU)
    except Owari: pass
    finally: T3.fit_theta, T3.NTH = moto, nth
    if not o: raise AssertionError
    return o

# ---- 許し ----
def onaji(hyou):
    """版が 40 字の SHA で、2 つの台本がその版の字と同じか"""
    if not re.fullmatch("[0-9a-f]{40}", hyou or ""): return False
    for f in FILES:
        r = subprocess.run(["git", "-C", ROOT, "show", f"{hyou}:design/checks/1328_theta_tameshi/{f}"], capture_output=True, env=dict(os.environ, GIT_OPTIONAL_LOCKS="0"))
        if r.returncode or r.stdout != open(f"{HERE}/{f}", "rb").read(): return False
    return True

def main(a):
    name = os.path.basename(a.out.rstrip("/")); daiko = a.daiko or DAIKO[a.kumi]; m1, m2 = a.ten
    if a.yobidashi != "theta": print("止めた：この試しは、写し（theta）の止まりだけ"); return 3
    km = re.fullmatch(r"s_(\d+)\.npz", os.path.basename(a.jotai))
    if not km: print("止めた：状態のファイル名が s_<歩>.npz でない"); return 3
    try:
        import numpy as np
        with np.load(a.jotai) as q: tsukutta = "tsukutta" in q.files            # 名の一覧だけ。値は読まない
        if not tsukutta:
            if not onaji(a.hyou): print("止めた：--hyou の版と、台本の字が違う"); return 3
            sys.path.insert(0, ROOT); from tools.ops.open_gate import require_open; require_open(a.hyou, KYOKA); sys.path.remove(ROOT)      # 許しの行が無ければ、ここで終わる
        byou = {}
        with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(io.StringIO()):      # 走りの台本が出す字は、通さない
            sys.path.insert(0, os.environ["KI"] + "/design/checks/980_dai"); Q = __import__(daiko); Q = Q.tasu() if hasattr(Q, "tasu") else Q; import stop
            np.seterr(all="ignore"); Q.prepare(name); assert all(hasattr(Q, x) for x in ATTR); Q.KN.install(Q.U); Q.KN.U = Q.U; t = stop.line("theta"); o = ippo(Q, stop, a.jotai, int(km[1]), (m1, m2), byou)
        gyo = [f"{name} 組 {a.kumi} {int(km[1]) + 1} 歩目 呼び出し theta 線 {t:.4e}"]
        gyo += [f"  {m} 点 {p}：" + " ".join(f"{x:.4e}" for x in o[m][p]) for m in o for p in "LH"]
        if (m1, m2) != (256, 512): gyo.append(f"注：点の数が表の 256・512 でない（{m1}・{m2}）。語は表の語ではない")
        gyo += [f"語（相 {p}、行 {n}）：{w}" for p, n, w in yomu(o, m1, m2, t, a.why, a.so)] or [f"相 {a.so} は読む相でない（{m1} 点で線に届いた）"]
        if tsukutta: gyo.append("秒（作り物）：" + "、".join(f"{k} {v:.2f}" for k, v in byou.items()) + f"、N={Q.N}、写し 1 回の平均 " + " ".join(f"{m} 点 {sum(byou[f'{m} 点 {p}'] for p in 'LH')/(2*KAI):.2f}" for m in (m1, m2)))
        os.makedirs(os.path.dirname(os.path.abspath(a.out)), exist_ok=True); open(a.out + ".theta1328.txt", "x").write("\n".join(gyo) + "\n"); print("\n".join(gyo)); return 0
    except BaseException as e:
        if locals().get("tsukutta"): import traceback; traceback.print_exc()          # 作り物の状態の時だけ、所を出す
        print(f"止めた：{type(e).__name__}（中身は出さない）"); return 3

def tsukuru(out, f):
    sys.path.insert(0, os.environ["KI"] + "/design/checks/980_dai"); import numpy as np; Q = __import__(os.environ.get("DAIKO", "run980")); Q = Q.tasu() if hasattr(Q, "tasu") else Q
    np.seterr(all="ignore"); Q.prepare(os.path.basename(out)); w = 2*np.pi; Q.FIELD = lambda p, x, y: (.37*np.sin(w*x + 1.)*np.cos(w*y + .2), -.37*np.cos(w*x + 1.)*np.sin(w*y + .2))
    P, y = Q.first(); os.makedirs(os.path.dirname(f), exist_ok=True); np.savez(f, c1=P["c"], y1=y, cells=np.zeros(2, int), tsukutta=1)

def kami():
    """手書きの列（a_0〜a_6）。線 t ＝ 1。表の 5 行が 1 つずつ出る事と、境の形"""
    t = 1.0; ok = [9e3, .5, .5, .5, .5, .5, .5]
    kaisuu = [900, 400, 200, 100, 50, 25, 12]; fue = [90, 5, 6, 8, 10, 12, 14]; hikui = [90, 5, .9, .9, .9, .9, .9]; soko = [90, 12, 12, 12, 12, 12, 12]; yuru = [90, 40, 30, 28, 26.5, 25, 24]
    def o(a, b, h=ok, hb=ok): return {256: {"L": a, "H": h}, 512: {"L": b, "H": hb}}
    rei = [("行 2 回数の側", o(kaisuu, kaisuu), 12, [("L", 2)]),
           ("行 3 標本の不足", o(fue, hikui), 14, [("L", 3)]),
           ("行 4 点で下がらない底", o(soko, soko), 12, [("L", 4)]),
           ("行 1 読まない（why と 1 % より違う）", o(soko, soko), 12.2, [("L", 1)]),
           ("行 5 分からない（ゆっくり減る）", o(yuru, yuru), 24, [("L", 5)]),
           ("行 1（2 相とも届く）", o(ok, ok), .5, [("LH", 1)]),
           ("行 1（有限でない）", o(soko, [90] + [float("nan")]*6), 12, [("LH", 1)]),
           ("行 5（512 点でも同じだけ増える）", o(fue, fue), 14, [("L", 5)]),
           ("相 H だけ（why は H と照らす）", o(ok, ok, soko, soko), 12, [("H", 4)]),
           ("2 相とも（why は L だけ）", o(soko, soko, kaisuu, kaisuu), 12, [("L", 4), ("H", 2)])]
    bad = 0
    for w, x, why, want in rei:
        got = yomu(x, 256, 512, t, why); good = [(p, n) for p, n, _ in got] == want; bad += not good
        print("通る" if good else "外れ", w, "→", " / ".join(f"相 {p} 行 {n}：{s}" for p, n, s in got))
    print("全部通った" if not bad else "外れが在る"); return int(bool(bad))

if __name__ == "__main__":
    if sys.argv[1:] == ["--kami"]: sys.exit(kami())
    if sys.argv[2:3] == ["--tsukuru"]: tsukuru(sys.argv[1], sys.argv[3]); sys.exit(0)      # 1 つめは出力の道（環境の門が、記録の置き場に使う）
    p = argparse.ArgumentParser(); p.add_argument("out"); p.add_argument("--kumi", required=True, choices=sorted(DAIKO)); p.add_argument("--jotai", required=True); p.add_argument("--ten", type=int, nargs=2, required=True)
    p.add_argument("--so", default="auto", choices=("auto", "L", "H")); p.add_argument("--yobidashi", required=True); p.add_argument("--why", type=float, required=True); p.add_argument("--hyou"); p.add_argument("--daiko")
    sys.exit(main(p.parse_args()))
