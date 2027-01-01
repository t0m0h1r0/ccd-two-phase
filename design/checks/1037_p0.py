"""ccd-two-phase#1037（13Y の P0）段 2：始めの状態 (c0, y0) で q = K*(c0) P((theta(c0, y0).grad) y0) を数える。
固定の紙：design/checks/1037_p0_kotei.md の版 2（7287580c10850c38e41f7f6bf934a9470192cc83）。足した決め：票の投稿 8156438824（s1〜s7）と 8156816831（終了の符号、通しの試し、読み方）。紙と食い違えば投稿が正しい。
「n 節」は紙の節。crest/step は読むだけ。

使い方（格子ごとに 1 プロセス。流す 1 枚は 1037_p0.sh。動きに既定は無い）
  source crest/step/env.sh theoremA 24 1; python crest/step/envgate.py design/checks/1037_p0.py 出力の場所/24 shiken|honban
  python design/checks/1037_p0.py 出力の場所 verdict          （計算なし。格子 24・36 の JSON から語を出す）
  shiken ：格子 24 だけ。門 → 対照 I・IIa〜IId → 通しの試し（本番と同じ関数 tooshi を、y0 の代わりに一定の速度 y_U で 1 回。数は記録だけで、線も語も無い）。
           本番の q・Q・Q_n・ε・ε_n を計算しない。y0 から作った γ・θ・q の数も書かない
  honban ：門 → 対照 → ε → Q の順。Q の側が外れたら、そこで「読めない」と外れた行だけを書いて終わる（ε も Q も q の列も置かない）
  「読めない」で終わった時の終了の符号は 4（格子 24 で外れたら 36 は流れない）

語の表（7 節。s1：「読めない」を先に見る。その決めのどれか 1 つに当たれば、ほかの 2 行は当てない。Q_n も同じ）
  Q  読めない       ：門か対照がどちらかの格子で外れた／台本が止まった／測りが動いていない／Q か ε が有限の数でない／ほかの全部
     0 でない       ：両方の格子で Q > 10ε             0 と分けられない：片方でも Q <= 10ε
  Qn 読めない       ：Q の語が「読めない」／Q_n で見た対照が外れた／Q_n か ε_n が 0 か有限の数でない／ほかの全部
     0 でない       ：両方の格子で Q_n > 10ε_n         0 と分けられない：片方でも Q_n <= 10ε_n
  距離（6 節）のどれかが 1e-6 より小さい時：「解の上」の文を落とし、Q_n の「0 でない」の言える事も s2 の字だけにする。"""
import hashlib, json, math, os, resource, sys, time
import numpy as np
KOTEI = ["対照 Ⅱ は速度から隙間を作る段を照らさない",                                                                 # 9 節：出力に固定する 2 行
         "同じ実装の中で読んだ数。空間・K*・解きの台本に誤りが在れば、この票では見つからない"]
# ---- 線の数（全部ここ。紙の節） ----
BAI = 10.                       # 6 節：Q > 10 ε
SEN_I = 1e-9                    # 5 節 対照 I
S_LO, S_HI, S_RISOU = .8, 1.2, -.9802      # 5 節 IIa の窓と、式の値
SEN_II = .02                    # 5 節 IIb・IIc・IId（Q(差) <= .02 Q(自分)）
SEN_OMOMI, SEN_KOUSOKU, SEN_RYUURYOU = 1e-9, 1e-10, 1e-10      # 6 節の門：相 L の重み／S.C@y0／曲線を通る流量
SEN_MENSEKI, SEN_CHUUSHIN, SEN_KU = 1e-3, 1e-3, 1e-10          # 6 節の門：面積／中心、s3：K*y_U - U
SEN_KYORI = 1e-6                # 6 節：表の替わる面までの距離 / h
FUGO = 4                        # 「読めない」で終わった時の終了の符号（投稿 8156816831 の決め 1。片方が「読めない」なら語は決まるので、36 の使えない値を開かない）
# ---- 設定（紙の 3〜6 節） ----
R0, CTR0, TE, W = .26, (.5473, .5119), .075, .08
NG, NGC, NG2, NGC2 = 12, 24, 16, 32         # 点の則：基と、ε_求 の細かい方
NAOSHI, NAOSHI2 = 5, 10                     # 解きの直し：基と、ε_反
TAU_WARI = (32, 64)                         # 道 B：tau = 1.8 h^2/32, 1.8 h^2/64
DELTA = (1e-6, 5e-7)                        # IIc
KIRI = 20000                                # 点を渡す 1 回の数（4 節）
GATE_SHA = {"envgate.py": "ed536f4f27b118f6be9a6cc5a4420e3d5bd277289cfb118c35ea4275444066b8",       # main ecb419806983972d5954a67227a21cf078b2c1d4 の版
            "env.sh": "efc9e6bf347fc16921d448583f522812ae055d90a870a170e1c9f5b14d1fff09",
            "MANIFEST.json": "51aed34054ee28013c95e3eebf6415726947fe343aa9bb371d512dd131920f6c"}
KORE = "ba curve cut fastA fastpy r2move r2space r2step r3fast r3g r3o2 r3r_d r3t t4 theta".split()      # 必ず crest/step から読み込まれている物
HERE = os.path.dirname(os.path.abspath(__file__)); STEP = os.path.normpath(os.path.join(HERE, "..", "..", "crest", "step"))
KOU = ("ε_丸", "ε_反", "ε_求", "ε_切", "Q_Ⅰ")


def sha(p):
    with open(p, "rb") as f: return hashlib.sha256(f.read()).hexdigest()
def kazu(v):
    """有限でない数は字で残す（JSON に NaN を書かない）"""
    if isinstance(v, (bool, np.bool_, str)) or v is None: return bool(v) if isinstance(v, np.bool_) else v
    if isinstance(v, (int, np.integer)): return int(v)
    v = float(v); return v if math.isfinite(v) else "数でない"
def kaku(path, d):
    """別の名で書いてから名を替える"""
    s = json.dumps(d, ensure_ascii=False, indent=1, allow_nan=False); tmp = path + ".kakikake"
    with open(tmp, "w", encoding="utf-8") as f: f.write(s); f.flush(); os.fsync(f.fileno())
    os.replace(tmp, path)
def suu(v): return isinstance(v, (int, float)) and not isinstance(v, bool) and math.isfinite(v)
def kiri(n): return [slice(a, a + KIRI) for a in range(0, n, KIRI)]


def hakaru(out, mode):
    path = f"{out}.{mode}.json"
    if os.path.exists(path): sys.exit("始めない。この出力はもう在る")
    t0 = time.time()
    import fastA, r3t as T, t4, envgate, cut, scipy
    from curve import evalz, area_quad
    from r2step import cvec, cfrom
    D, RM, G, T3 = T.D, T.RM, T.G, T.D.T3; theta = T.theta; N, NC, M = D.N, D.NC, D.M
    if mode == "shiken" and N != 24: sys.exit("始めない。試験は格子 24 だけ")
    gyou, kiroku = [], {}
    def iu(dan, na, atai, sen, naru, gawa="Q", **k): gyou.append(dict(段=dan, 名=na, 値=kazu(atai), 線=sen, 成=bool(naru), 側=gawa, **{a: kazu(b) for a, b in k.items()}))
    def matome(joutai, **k):
        kaku(path, dict(票="ccd-two-phase#1037", 紙="7287580c10850c38e41f7f6bf934a9470192cc83", 決め=["8156438824", "8156816831"], 固定の行=KOTEI, 動き=mode, N=N, 状態=joutai, 台本=sha(os.path.abspath(__file__)), 照らした版=shas,
                        版=dict(python=sys.version.split()[0], numpy=np.__version__, scipy=scipy.__version__), 外れた行=[g for g in gyou if not g["成"]], 門と対照=gyou, **kiroku, **k,
                        秒=time.time() - t0, 最大メモリ_GB=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/2**20))
        print("\n".join(KOTEI)); print(f"格子 {N} {mode}：{joutai}")
    def kugiri():
        """Q の側の行が 1 つでも外れていれば、ここで終わる"""
        bad = [g["名"] for g in gyou if not g["成"] and g["側"] == "Q"]
        if bad: matome("読めない"); print("外れた行：" + "／".join(bad)); sys.exit(FUGO)

    # ==== 照らし（9 節。計算の前） ====
    with open(os.path.join(STEP, "MANIFEST.json"), encoding="utf-8") as f: man = json.load(f)
    naka = {os.path.abspath(m.__file__) for m in list(sys.modules.values()) if getattr(m, "__file__", None)}; naka = {p for p in naka if p.startswith(STEP + os.sep)}
    soto = [k for k in KORE if os.path.abspath(sys.modules[k].__file__) != os.path.join(STEP, k + ".py")]
    shas = {os.path.relpath(p, STEP): sha(p) for p in sorted(naka | {os.path.join(STEP, f) for f in ("a14.py", *GATE_SHA)})}
    chigau = [k for k, v in shas.items() if v != (GATE_SHA[k] if k in GATE_SHA else man.get(k, {}).get("sha256_copy"))]
    iu("門", "台本の SHA-256 の照らし", "／".join(chigau + soto) or "違い無し", "全部同じ", not chigau and not soto)
    rec, warui = envgate.look(os.environ, {}); envp = f"{out}.1037_p0.env.json"; env = {}
    if os.path.exists(envp):
        with open(envp, encoding="utf-8") as f: env = json.load(f)
    iu("門", "envgate.py を通った事", "／".join(warui) or "違い無し", "違い無しで、記録が今の値と同じ", not warui and env.get("script") == "1037_p0.py" and env.get("values") == rec["values"] and env.get("case") == {})
    kugiri()

    # ==== 始めの状態（3 節。setups/ta.py 5〜8・22 行と同じ） ====
    R = R0; CTR = np.array(CTR0); h = 1/N
    assert D.M == M and T3.NTH == 64*NC and T3.NGQ == 12 and D.r == 100. and D.mm == 1. and D.CASE == "tgs" and D.WT == "mass" and D.SGM == .1 and T3.R.Space.PAD == 1
    D.a = D.a_ = T3.a = t4.R0 = R; D.CTR = CTR; D.T = TE; D.TAU = TE/M; D.setup(); TAU = D.TAU; assert T3.TAU == TAU and T3.a == R
    c0 = np.asarray(RM.make_c(NC, (CTR - .5)*N, N)); P = RM.space(c0); S, Z, Kst, op = P["S"], P["Z"], P["Kst"], P["op"]; rho = G.rho
    BAD = [0., 0]                                                   # 印の付いた点：重みの和の最大、標本の数（全部の読み）
    def kumi(p, gram=True, q=None):
        """歩の点の組：q（p・w）、B、Gram M と Z^T M Z"""
        if q is None: q = G.Pts.__new__(G.Pts); q.p = p; q.w = {a: np.tile(p[a][2], 2) for a in p}; q.bad = 0.
        B = {}
        for a, (x, y, w) in q.p.items():
            Ba, b = G.bmat(S, a, x, y); BAD[0] = max(BAD[0], float(w[b].sum()))
            if gram: B[a] = Ba
            del Ba
        if not gram: return None
        Mg = q.gram(B).toarray(); return dict(q=q, B=B, M=Mg, Gm=Z.T @ Mg @ Z)
    def toku(k, res, n=NAOSHI): y, hs = G.solve(k["Gm"], Z, res, np.zeros(S.ndof), n); return y, len(hs)
    def shaei(k, f, n=NAOSHI):
        """(A4)(A5)：点の上の f（u の列、v の列）-> q、直しの回数"""
        y, m = toku(k, lambda y: k["q"].load(k["B"], {a: f[a] - k["B"][a] @ y for a in f}), n); return Kst @ y, m
    q6 = G.Pts(c0, [(0, 0)]); k6 = kumi(None, q=q6)
    def hajime(fun): tg = {a: np.concatenate(fun(q6.p[a][0], q6.p[a][1], 0.)) for a in q6.p}; return toku(k6, lambda y: q6.load(k6["B"], {a: tg[a] - k6["B"][a] @ y for a in tg}))[0]
    U = np.array([2., 1.])/np.sqrt(5.); y0 = hajime(D.uref); yU = hajime(lambda x, y, t: (np.full(len(x), U[0]), np.full(len(x), U[1]))); yR = y0 + yU; del k6

    # ==== 道 A（4 節） ====
    def hyouhon(ns): sig = np.arange(ns)*NC/ns; return theta.Curve(evalz(c0, sig)), sig
    def hayasa(a, y, X, w=None):
        """点 X（複素数）での相 a の速度。印の付いた点を数える"""
        o = np.zeros(len(X), complex)
        for i in kiri(len(X)):
            u, v, b = T3.vel(S, a, y, X[i].real, X[i].imag); o[i] = u + 1j*v
            if w is None: BAD[1] += int(b.sum())
            else: BAD[0] = max(BAD[0], float(w[i][b].sum()))
        return o
    def gamma(Cs, y1): C, sig = Cs; n = C.normal(C.d1); cd = evalz(cfrom(Kst @ y1), sig); return {a: (np.conj(n)*(cd - hayasa(a, y1, C.z))).real for a in "LH"}      # (A1)
    def ashi(Cs, p):
        """C.near（2 万点ずつ）：足の番号、符号つきの距離、接線、曲率"""
        o = {}
        for a, (x, y, w) in p.items(): X = x + 1j*y; r = [Cs[0].near(X[i]) for i in kiri(len(X))]; o[a] = [np.concatenate([q[j] for q in r]) for j in range(4)]
        return o
    def theta_A(Cs, g, ft):
        """(A2)。gamma がちょうど 0 の相は theta = 0"""
        C = Cs[0]; ds = np.abs(C.d1); k = np.fft.fftfreq(C.n, 1/C.n); nz = k != 0; o = {}
        for a in ft:
            s, d, t, kp = ft[a]; o[a] = np.zeros(len(d), complex); m = np.abs(d) < W
            if not g[a].any() or not m.any(): continue
            ep = (g[a] - (g[a]*ds).sum()/ds.sum())*ds; Fe = np.fft.fft(ep)/C.n; FE = np.zeros_like(Fe); FE[nz] = Fe[nz]/(1j*k[nz])
            s, d, t, kp = s[m], d[m], t[m], kp[m]; r = 1 - d**2/W**2
            o[a][m] = -1j*(C.ev(s, 0, Fe).real*r**3*t/(np.abs(t)**2*(1 + kp*d)) + C.ev(s, 0, FE).real*(-6*d/W**2*r**2)*C.normal(t))
        return o
    def idou(p, th, y2=None):
        """(A3)：(theta.grad) y2。y2 = None は剛体の回転の勾配 (0, -1; 1, 0)"""
        f = {}
        for a, (x, y, w) in p.items():
            fu, fv = np.zeros(len(x)), np.zeros(len(x))
            for i in kiri(len(x)):
                t = th[a][i]
                if not t.any(): continue
                if y2 is None: ux, uy, vx, vy = 0., -1., 1., 0.
                else: gr = S.evalv(a, x[i], y[i], grads=True); c = y2[gr[6]]; ux, uy, vx, vy = [(e*c).sum(1) for e in gr[2:6]]
                fu[i], fv[i] = t.real*ux + t.imag*uy, t.real*vx + t.imag*vy
            f[a] = np.concatenate([fu, fv])
        return f
    def michi_A(k, Cs, ft, y1, y2, zero=()):
        g = gamma(Cs, y1); g.update({a: np.zeros(Cs[0].n) for a in zero}); th = theta_A(Cs, g, ft); f = idou(k["q"].p, th, y2); q, m = shaei(k, f); return q, dict(g=g, th=th, f=f, m=m)
    wo = op.W*op.sp
    def haya_c(q): return op.P @ q[0::2], op.P @ q[1::2]
    def Qs(q): vx, vy = haya_c(q); return [float(np.sqrt((wo*e).sum()/wo.sum())) for e in (vx**2 + vy**2, (vx*op.nhat[:, 0] + vy*op.nhat[:, 1])**2)]      # [Q, Q_n]

    # ==== 門（6 節） ====
    C1, C2 = hyouhon(64*NC), hyouhon(128*NC); z = C1[0].z; p1, p2 = G.points(c0, [(0, 0)], NG), G.points(c0, [(0, 0)], NG2, NGC2); kumi(p2, gram=False); k1 = kumi(p1); A0 = area_quad(c0); ft1 = ashi(C1, p1)
    g0 = gamma(C1, y0); [hayasa(a, y, C.z) for C, _ in (C1, C2) for y in (y0, yU, yR) for a in "LH"]
    def bad_iu(dan): iu(dan, "印の付いた点（重みの和の最大。ここまでの全部の読み）", BAD[0], 0, BAD[0] == 0); iu(dan, "印の付いた標本の数（ここまでの全部の読み）", BAD[1], 0, BAD[1] == 0)
    bad_iu("門")
    for na, p in (("6/24", q6.p), ("12/24", p1), ("16/32", p2)): v = abs(float(p["L"][2].sum())/A0 - 1); iu("門", f"相 L の重みの和と面積（点 {na}）", v, SEN_OMOMI, v <= SEN_OMOMI)
    v = float((np.abs(S.C @ y0)/(np.abs(S.C) @ np.abs(y0))).max()); iu("門", "拘束の残り S.C@y0", v, SEN_KOUSOKU, v <= SEN_KOUSOKU)
    cd = evalz(cfrom(Kst @ y0), S.sig)
    for a in "LH": v = abs(float(S.wsig @ (cd.real*S.Nv[:, 0] + cd.imag*S.Nv[:, 1] - S.curve_vel_matrix(a, "N") @ y0))); iu("門", f"流量 (K*y0 - y_{a}).N の積分", v, SEN_RYUURYOU, v <= SEN_RYUURYOU)
    v = abs(A0/(np.pi*R0**2) - 1); iu("門", "始めの面積と円", v, SEN_MENSEKI, v <= SEN_MENSEKI)
    v = abs(complex(z.mean()) - complex(*CTR0)); iu("門", "始めの中心", v, SEN_CHUUSHIN, v <= SEN_CHUUSHIN)
    kU = Kst @ yU; v = float(max(np.abs(kU[0::2] - U[0]).max(), np.abs(kU[1::2] - U[1]).max())); iu("門", "K*y_U - U の成分の最大（s3）", v, SEN_KU, v <= SEN_KU)
    iu("門", "ε_丸 の y と y0 の差が 0 でない（s3）", bool(np.abs(yR - y0).max() > 0), "はい", np.abs(yR - y0).max() > 0)
    for a in "LH":
        iu("門", f"max|γ_{a}| が 0 でない", bool(np.abs(g0[a]).max() > 0), "はい", np.abs(g0[a]).max() > 0)
        n = int((np.abs(ft1[a][1]) < W).sum()); iu("門", f"帯 |d| < W の中の点の数（相 {a}）", n, "0 でない", n > 0)
    def kyori():
        """表の替わる面までの距離 / h（記録だけ。1e-6 より小さければ文を落とす）"""
        e = np.arange(N + 1)*h; X = (e[:, None] + 1j*e[None, :]).ravel(); X = X[np.abs(X[:, None] - z[None, :]).min(1) < h]; sen = lambda v: float(np.abs(np.asarray(v)*N - np.round(np.asarray(v)*N)).min())
        cv = S.cv; kn = evalz(c0, np.arange(NC)); o = {"格子の角": float(np.abs(D.signed(X, c0)[0]).min())*N}
        o.update({f"極 {na} と格子の線": sen(v) for na, v in (("x 小", min(cv.xext)), ("x 大", max(cv.xext)), ("y 小", min(cv.yext)), ("y 大", max(cv.yext)))}); o["曲線の節点と格子の線"] = min(sen(kn.real), sen(kn.imag))
        xb, yb = G.lines([(0, 0)], 0), G.lines([(0, 0)], 1); sg = [float(j) for j in range(NC)]                           # r3g.points 39〜44 行と同じ（9 点の標本）
        for comp, mono, br in (("real", cv.mono, xb), ("imag", cv.monoy, yb)):
            for j, a, b, va, vb in mono: lo, hi = min(va, vb), max(va, vb); q = getattr(cv.polys[j], comp); sg += [j + G.r3fast.roots(q, a, b, g) for g in br[(br > lo) & (br < hi)]]
        sg = np.unique(sg); sg = sg[np.r_[True, np.diff(sg) > 1e-14]]; c9, c21 = {}, {}
        def ireru(t, key, s): d = evalz(c0, s, 1); m = t.get(key, (np.inf, np.inf)); t[key] = (min(m[0], np.abs(d.real).min()), min(m[1], np.abs(d.imag).min()))
        for a, b in zip(sg, np.r_[sg[1:], sg[0] + NC]): s = (a + (b - a)*np.linspace(0, 1, 9)) % NC; w = evalz(c0, s)[4]; ireru(c9, (int(np.searchsorted(xb, w.real) - 1), int(np.searchsorted(yb, w.imag) - 1)), s)
        for cell, a, b in cut.curve_pieces(c0, N): ireru(c21, cell, (a + (b - a)*np.linspace(0, 1, 21)) % NC)              # r2space.cell_points 107〜109 行と同じ（21 点の標本）
        o.update({f"線の向き min|x'| - min|y'|（{na}）": float(min(abs(a - b) for a, b in t.values()))*N for na, t in (("9 点", c9), ("21 点", c21))}); return o
    kiroku["距離_割るh"] = {k: kazu(v) for k, v in kyori().items()}
    kugiri()

    # ==== 対照 I・II（5 節） ====
    nQ = (("Q", "Q"), ("Qn", "Q_n"))
    qa, qb = michi_A(k1, C1, ft1, yU, y0)[0], michi_A(k1, C1, ft1, yU, yU)[0]; Qa, Qb = Qs(qa), Qs(qb); QI = [float(np.maximum(a, b)) for a, b in zip(Qa, Qb)]
    for j, (g, na) in enumerate(nQ): iu("対照", f"Ⅰa {na}", Qa[j], SEN_I, Qa[j] <= SEN_I, g); iu("対照", f"Ⅰb {na}", Qb[j], SEN_I, Qb[j] <= SEN_I, g)
    c3 = np.cos(3*2*np.pi*np.arange(C1[0].n)/C1[0].n); E = R0/3*np.sin(3*2*np.pi*S.sig/NC); ze = np.zeros_like(c3)
    bL, bH = S.curve_vel_matrix("L", "N").T @ (S.wsig*E)*rho["L"], -(S.curve_vel_matrix("H", "N").T @ (S.wsig*E))*rho["H"]
    def kuraberu(na0, sa, moto):
        a, b = Qs(sa), Qs(moto)
        for j, (g, na) in enumerate(nQ): iu("対照", f"{na0} {na}（差）", a[j], f"{SEN_II}·{na}（自分）", a[j] <= SEN_II*b[j], g, 自分=b[j])
    def yomu_s(q): vx, vy = haya_c(q); return float(2/wo.sum()*(wo*(vx*op.nhat[:, 0] + vy*op.nhat[:, 1])*np.sin(3*2*np.pi*op.sig/NC)).sum())
    qII = None
    for na, g, b in (("Ⅱb", dict(L=c3, H=c3), bL + bH), ("Ⅱd 相 L だけ", dict(L=c3, H=ze), bL), ("Ⅱd 相 H だけ", dict(L=ze, H=c3), bH)):
        q = shaei(k1, idou(p1, theta_A(C1, g, ft1)))[0]; qc = Kst @ toku(k1, lambda y: b - k1["M"] @ y)[0]
        if qII is None: qII = q; s = yomu_s(q)/S_RISOU; iu("対照", "Ⅱa s", s, f"{S_LO} 以上 {S_HI} 以下", S_LO <= s <= S_HI)
        else: kiroku[f"{na}：sin3φ の成分（記録だけ）"] = kazu(yomu_s(q))
        kuraberu(na, q - qc, q)
    thd, nn = [], C1[0].normal(C1[0].d1)
    for dl in DELTA:
        thd.append({})
        for a, (x, y, w) in p1.items(): X = x + 1j*y; Xh, _ = theta.fit(z - dl*c3*nn, c0, W, [X[i] for i in kiri(len(X))], tol=0., nmax=3); thd[-1][a] = (np.concatenate(Xh) - X)/dl
    kuraberu("Ⅱc", shaei(k1, idou(p1, {a: 2*thd[1][a] - thd[0][a] for a in p1}))[0] - qII, qII); del thd
    bad_iu("対照"); kugiri()

    # ==== ε・Q・記録（6・7 節）。本番は y0、試験は y_U で、同じ関数を通す ====
    def tooshi(y, dan, chuu2):
        """始めの速度 y での q と ε の 5 項と記録。替えた設定の行と、印の付いた点の行だけを足す。chuu2：4 節の読みの注 2 を当てるか"""
        nonlocal k1
        g = gamma(C1, y); sen0 = .01*h**4/2.556; chiisai = tuple(a for a in "LH" if np.abs(g[a]).max() <= sen0); zero = chiisai if chuu2 else ()      # 道 A の全部の読みで同じ相。道 B は 4 節の字のまま
        q, inf = michi_A(k1, C1, ft1, y, y, zero); eps = {}; ugoki = {}
        eps["ε_丸"] = Qs(michi_A(k1, C1, ft1, y + yU, y + yU, zero)[0] - q)
        q10, m10 = shaei(k1, inf["f"], NAOSHI2); eps["ε_反"] = Qs(q10 - q); ugoki["解きの直しの回数"] = (inf["m"], m10)
        e2 = Qs(michi_A(k1, C2, ashi(C2, p1), y, y, zero)[0] - q); ugoki["n_s"] = (C1[0].n, C2[0].n)
        taus = [1.8*h*h/j for j in TAU_WARI]; ugoki["道 B の τ"] = tuple(taus); fB = []
        for tau in taus:                                                                      # 道 B（4 節）
            ct = cfrom(cvec(c0) + tau*(Kst @ y)); fB.append({})
            for a, (x, z2, w) in p1.items():
                gx, gy, _, _, b = T3.flow(S, a, y, z.real, z.imag, tau); BAD[1] += int(b.sum()); Xs = []
                for i in kiri(len(x)): X1, X2, _, _, b = T3.flow(S, a, y, x[i], z2[i], tau); BAD[0] = max(BAD[0], float(w[i][b].sum())); Xs.append(X1 + 1j*X2)
                Xh, _ = theta.fit(gx + 1j*gy, ct, W, Xs, tol=0., nmax=3); f = (hayasa(a, y, np.concatenate(Xh), w) - hayasa(a, y, np.concatenate(Xs), w))/tau; fB[-1][a] = np.concatenate([f.real, f.imag])
        eps["ε_切"] = Qs(shaei(k1, {a: 2*fB[1][a] - fB[0][a] for a in p1})[0] - q); del fB; k1 = None      # 基の点の組は、ここで捨てる（メモリ）
        k2 = kumi(p2); e1 = Qs(michi_A(k2, C1, ashi(C1, p2), y, y, zero)[0] - q); del k2; ugoki["点の総数"] = tuple(sum(len(p[a][0]) for a in p) for p in (p1, p2))
        eps["ε_求"] = [a + b for a, b in zip(e1, e2)]; eps["Q_Ⅰ"] = QI
        for na, (a, b) in ugoki.items(): iu(dan, na, a, "替えた値と違い、0 でない", a != b and min(a, b) > 0, 替えた値=b)
        bad_iu(dan)
        Qv = Qs(q); es = [sum(eps[k][j] for k in KOU) for j in (0, 1)]; sp = np.abs(C1[0].d1); obi = {a: np.abs(ft1[a][1]) < W for a in p1}
        ji = lambda a, v2: float(np.sqrt((p1[a][2]*v2)[obi[a]].sum()/p1[a][2][obi[a]].sum()))
        ki = {f"相 {a}": {"max|γ|": float(np.abs(g[a]).max()), "γ の弧の 2 乗平均": float(np.sqrt((g[a]**2*sp).sum()/sp.sum())), "θ の帯の 2 乗平均": ji(a, np.abs(inf["th"][a])**2),
                          "(θ·∇)y の帯の 2 乗平均": ji(a, inf["f"][a][:len(p1[a][0])]**2 + inf["f"][a][len(p1[a][0]):]**2)} for a in "LH"}
        d = {"Q": Qv[0], "ε": es[0], "ε の項": {k: eps[k][0] for k in KOU}, "ε_求 の内訳": {"点": e1[0], "標本": e2[0]}, "q": q.tolist()}
        dn = {"Q_n": Qv[1], "ε_n": es[1], "ε_n の項": {k: eps[k][1] for k in KOU}, "ε_n の内訳（求）": {"点": e1[1], "標本": e2[1]}, "Q_n/Q": Qv[1]/Qv[0] if Qv[0] else None}
        return dict(Qv=Qv, es=es, eps=eps, d=d, dn=dn, 記録=ki, 相=list(zero))
    if mode == "shiken":
        # 通しの試し（投稿 8156816831 の決め 2）。y_U では γ が丸めだけなので、注 2 は当てない（当てると θ がちょうど 0 になり、通したい行を飛ばす）
        o = tooshi(yU, "通しの試し", False); kazu5 = {k: dict(zip(("2 乗平均", "法線の 2 乗平均"), o["eps"][k])) for k in KOU}
        miru = [*o["Qv"], *o["es"], *o["d"]["q"], *(v for t in kazu5.values() for v in t.values()), *(v for t in o["記録"].values() for v in t.values())]; naru = all(math.isfinite(v) for v in miru)
        iu("通しの試し", "数でない値が無い", "無い" if naru else "在る", "無い", naru); kugiri()
        matome("門と対照が成り、通しの試しが終わった（Q の側）", **{"通しの試し（一定の速度。記録だけ。線も語も無い）": kazu5}); return
    o = tooshi(y0, "測りが動いた事", True); Qv, es = o["Qv"], o["es"]
    def nani(v): return "数でない" if not math.isfinite(v) else "0" if v == 0 else "0 でない有限の数"
    iu("測りが動いた事", "Q", nani(Qv[0]), "0 でない有限の数", math.isfinite(Qv[0]) and Qv[0] != 0); iu("測りが動いた事", "ε", nani(es[0]), "有限の数", math.isfinite(es[0]))
    for na, v in (("Q_n", Qv[1]), ("ε_n", es[1])): iu("測りが動いた事", na, nani(v), "0 でない有限の数", math.isfinite(v) and v != 0, "Qn")
    kugiri()
    kiroku["記録だけ"] = {a: {k: kazu(v) for k, v in t.items()} for a, t in o["記録"].items()}; kiroku["θ を 0 に置いた相（4 節の注 2）"] = o["相"]
    matome("読めた", 本番={**o["d"], **(o["dn"] if all(g["成"] for g in gyou if g["側"] == "Qn") else {})})


def verdict(out):
    """7 節の語。格子 24・36 の JSON だけから決める"""
    path = os.path.join(out, "verdict.json")
    if os.path.exists(path): sys.exit("始めない。この出力はもう在る")
    me = sha(os.path.abspath(__file__)); J, wake = {}, {"Q": [], "Q_n": []}
    for n in (24, 36):
        p = os.path.join(out, f"{n}.honban.json")
        if not os.path.exists(p): wake["Q"].append(f"格子 {n}：出力が無い（台本が止まったか、流していない）"); continue
        with open(p, encoding="utf-8") as f: J[n] = d = json.load(f)
        if (d.get("動き"), d.get("N"), d.get("台本")) != ("honban", n, me): wake["Q"].append(f"格子 {n}：動き・格子・台本の版のどれかが違う")
        if d.get("状態") != "読めた": wake["Q"].append(f"格子 {n}：状態が「読めた」でない")
        gy = d.get("門と対照", [])
        if not gy: wake["Q"].append(f"格子 {n}：門と対照の行が無い")
        for g in gy:
            if g.get("成") is not True: wake["Q_n" if g.get("側") == "Qn" else "Q"].append(f"格子 {n}：{g.get('名')}")
    yomi = {}
    for na, ko in (("Q", "ε の項"), ("Q_n", "ε_n の項")):
        for n in (24, 36):
            h = J.get(n, {}).get("本番", {}); v, t = h.get(na), h.get(ko, {})
            if suu(v) and v > 0 and set(t) == set(KOU) and all(suu(x) and x >= 0 for x in t.values()) and suu(sum(t.values())) and (na == "Q" or sum(t.values()) > 0): yomi[na, n] = (v, sum(t.values()), t)
            else: wake[na].append(f"格子 {n}：{na} か ε が、数でないか無い")
    kyo = [f"格子 {n}：{k}" for n in (24, 36) for k, v in (J.get(n, {}).get("距離_割るh") or {"記録が無い": None}).items() if not (suu(v) and v >= SEN_KYORI)]
    KAI = "始めの状態は (SD) の解の上に在るので、この格子では、表が替わらない始めの短い区間で D ≢ 0 で、区間の全部の時刻で 2 次、は成らない【数】（条件：(H1)(H2)、始めの曲線が替わる面の上に無い、丸め 0・反復の残り 0 の列。h を止めた τ → 0 の文）"
    IERU = {"Q": "格子 24・36 を止めた、設定の問題の始めの状態で、D の位置の成分（曲線の係数 c。番号づけを含む）は 0 でない【数】。" + ("" if kyo else KAI),
            "Q_n": "始めの状態で、D の位置の成分を界面で読んだ法線の分は 0 でない" if kyo else "格子 24・36 を止めた、この始めの状態から出る解で、始めの短い区間では、同じ格子の半離散の解 (SD) からの、界面の形（法線の向きの符号つきの距離）のずれの先頭も τ の 1 次【数】（順は、h と t を止めて τ → 0、その後で t が小さい時。条件は「解の上」と同じ）"}
    IENAI = {"Q": "ほかの格子・状態、h に一様な文、次数、走りで見える大きさか、外れの原因、界面の形（法線の向き）のずれ", "Q_n": "ほかの格子・状態、h に一様な文、T での形の次数、走りで見える大きさか、外れの原因、係数 c の文"}
    WAKENAI = {"Q": "「D ≡ 0」「θ は効かない」「2 次」", "Q_n": "「形は 2 次」「D ≡ 0」「q は番号の付け替えだけ」"}
    go = {}
    for na in ("Q", "Q_n"):
        ri = wake[na] + (["Q の語が「読めない」"] if na == "Q_n" and go["Q"]["語"] == "読めない" else [])
        if ri: go[na] = dict(語="読めない", 外れた行=ri, 言える事="無し", 言えない事="全部。値を支えに使わない"); continue          # s1：先に見る
        ue = [n for n in (24, 36) if yomi[na, n][0] > BAI*yomi[na, n][1]]; kazus = {str(n): {na: yomi[na, n][0], "ε": yomi[na, n][1], "線の上": n in ue} for n in (24, 36)}
        if len(ue) == 2: go[na] = dict(語="0 でない", 格子=kazus, 言える事=IERU[na], 言えない事=IENAI[na]); continue
        kou = {}
        for n in (24, 36):
            if n in ue: continue
            v, _, t = yomi[na, n]; koe = {k: x for k, x in t.items() if x > v/10}
            kou[str(n)] = "道 A と B が食い違った" if list(koe) == ["ε_切"] else {f"{na}/10 を超えた項": koe} if koe else {f"1 つで {na}/10 を超えた項は無い。5 つの項の値": t}      # s5
        go[na] = dict(語="0 と分けられない", 格子=kazus, 超えた項=kou, 言える事=f"線の下の格子の {na} は 10ε 以下だった、だけ", 言えない事=WAKENAI[na])
    k = dict(票="ccd-two-phase#1037", 固定の行=KOTEI, 台本=me, 語=go, 距離が線より小さい所=kyo, 距離の扱い="「解の上」の文を落とした" if kyo else "落とす文は無い")
    if go["Q"]["語"] != "読めない": k["Q(24)/Q(36)（記録だけ）"] = yomi["Q", 24][0]/yomi["Q", 36][0]
    kaku(path, k); print("\n".join(KOTEI)); print("Q の語：" + go["Q"]["語"]); print("Q_n の語：" + go["Q_n"]["語"])


if __name__ == "__main__":
    if len(sys.argv) != 3 or sys.argv[2] not in ("shiken", "honban", "verdict"): sys.exit("使い方：1037_p0.py 出力の場所 shiken|honban|verdict（動きは必ず書く）")
    verdict(sys.argv[1]) if sys.argv[2] == "verdict" else hakaru(*sys.argv[1:])
