"""#1067：角を越える替わりの L = K*(P_+ - 1)（Z_- の上）と、主角の cos の最小 σ_min(Q_+^T M Q_-) を数える台本。CREST の作用素（crest/step/ の r2space・t4・cut・curve、
r3o2 の curve_ops_w）をそのまま使う。量の定め・見込み・読みの線は 1067_kazoe.md。語は出さない（読みは V 検証）。走りの状態は読まない。
使い方：1067_kazoe.py tameshi 1 2 3 4 5 6 （答えの分かる例。1067_tameshi.json に書き足す）
        1067_kazoe.py honban <線の紙の commit 40 桁> <出力の json>   （決めた置き方の前後の組。1 回だけ。出力が在れば始めない）"""
import sys, os, re, ast, json, math, time, types, hashlib, resource, subprocess, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); NE = os.path.dirname(os.path.dirname(HERE)); STEP = os.path.join(NE, "crest", "step"); sys.path.insert(0, STEP)
import r2space as R, t4
from curve import evalz
R.Space.PAD = 1; assert R.DROPN and t4.NG == 25
NC, RR, RHO, MU = 16, .26, {"L": .01, "H": 1.}, {"L": .01, "H": .01}; ETAS = (1e-5, 1e-7)         # η は h の倍率
S_KAI, S_ZERO, S_MEN, S_SOTO, S_TAN, S_U = 1e-3, 1e-10, 1e-10, 1e-12, 1e-10, 1e-8                  # 階数の比の線・階数を数える線・触れる面積（÷h²）・一覧の外の分・正規直交の外れ・定数の速度の外れ
class Tomeru(Exception): pass                                                                      # 決めた止まり方。値を出さずに訳だけ
def tome(ok, wake):
    if not ok: raise Tomeru(wake)

# ---- 置き方（p は格子の番号、n は p での外向きの法線の向き） ----
KETTEI = dict(N=24, p=(15, 18), n=(3/math.sqrt(45), 6/math.sqrt(45)))
W06 = dict(N=24, p=(12, 18), n=(.05, math.sqrt(1 - .05**2)))
W15 = dict(N=24, p=(18, 12), n=(math.sqrt(1 - .12**2), .12))
W30 = dict(N=24, p=(18, 12), n=(math.sqrt(1 - .24**2), .24))
def kyokusen(o):
    """円の係数（t4.make_c）を平行に動かし、法線の向き n の点 σ_p がちょうど p に来る曲線 c。返す：c, σ_p, n（複素数）"""
    t4.R0 = RR; c = t4.make_c(NC, (0., 0.), o["N"]); z0 = .5 + .5j; n = complex(*o["n"]); s = np.array([(np.angle(n) % (2*np.pi))/(2*np.pi)*NC])
    for _ in range(20): s = s - ((evalz(c, s) - z0)*np.conj(n)).imag/(evalz(c, s, 1)*np.conj(n)).imag
    p = complex(o["p"][0]/o["N"], o["p"][1]/o["N"]); c = c + (p - evalz(c, s)[0]); tome(abs(evalz(c, s)[0] - p) < 2e-15, "c が角 p を通らない"); return c, s, n
def hitotsu_no_kado(o, c):
    """同時の替わりが無い事：p のほかの角と、軸に平行な接点が、格子の線から 10 η h より離れている。返す：一番近いほかの角までの距離 ÷ h、w"""
    N = o["N"]; sg = np.arange(NC*64)/64; zc = evalz(c, sg); d = []
    for i in range(N + 1):
        for k in range(N + 1):
            q = complex(i/N, k/N); s = sg[[np.abs(zc - q).argmin()]]
            if (i, k) == tuple(o["p"]) or abs(evalz(c, s)[0] - q)*N > 1: continue
            for _ in range(4): e = evalz(c, s) - q; a = evalz(c, s, 1); b = evalz(c, s, 2); s = s - (np.conj(e)*a).real/(np.abs(a)**2 + (np.conj(e)*b).real)
            d.append(abs(evalz(c, s)[0] - q)*N)
    cv = R.Curve(c, N); e = [f(v)*N for v in (cv.xext, cv.yext) for f in (min, max)]; e =[abs(v - round(v)) for v in e]
    tome(min(d + e) > 10*max(ETAS), "同時の替わりが在る"); return min(d), 2*RR*min(map(abs, o["n"]))*N

# ---- CREST の作用素（c で 1 回）と、前後の表 ----
class Omosa(R.Space):
    """c の空間。r2space の Space その物。違い：粘性の行列を作らない、M の足し込みを同じ和の bincount で"""
    def _acc(s, Mat, cols, terms):
        if Mat is s.A: return
        n = Mat.shape[0]
        for P, Q, w in terms:
            for a in range(0, len(w), 4000):
                q = slice(a, a + 4000); loc = np.einsum("pi,pj,p->pij", P[q], Q[q], w[q]); Mat += np.bincount((cols[q, :, None]*n + cols[q, None, :]).ravel(), loc.ravel(), n*n).reshape(n, n)
class Hyou(R.Space):
    """c ∓ ηn の表だけ（点・切れたセル・節点の一覧は Space の行のまま。行列は作らない）"""
    def evalv(s, *a, **k): return (0,)*7
    def _acc(s, *a): pass
    def _curve_quad(s): pass
def kstar():
    """r3o2.py の curve_ops_w の字を、そのまま読み込む（r3o2 の全部は import しない：走りの設定と参照解を作るため）"""
    t = ast.parse(open(os.path.join(STEP, "r3o2.py")).read()); f = [q for q in t.body if isinstance(q, ast.FunctionDef) and q.name == "curve_ops_w"]; assert len(f) == 1
    ns = dict(np=np, WL=RHO["L"]/(RHO["L"] + RHO["H"]), WHH=1 - RHO["L"]/(RHO["L"] + RHO["H"]), T3=types.SimpleNamespace(G=types.SimpleNamespace(pphi=t4.pphi))); exec(compile(ast.Module(f, []), "r3o2.py", "exec"), ns); return ns["curve_ops_w"]
def sayou(o, c, s, n):
    """c での C・M・K*・∇g・曲線の内積・定数の速度を、「触れる」節点の一覧 T の上で"""
    N = o["N"]; S = Omosa(c, N, MU, ng=12, ngc=24); op = t4.Op(c); sv = np.linalg.svd(op.B, compute_uv=False); tome(sv[-1]/sv[0] > S_ZERO, "(H2) K* の式の階数が落ちている")
    _, _, K, _, _, Phi = kstar()(S, op); C = R.rows_for_kernel(S.constraint_rows(), NC); T, ix = [], []
    for ph in "LH":
        x, y, w = S.pts[ph]; a = np.bincount(np.floor(x*N).astype(int)*N + np.floor(y*N).astype(int), w, N*N)*N*N; nd = set()
        for q in np.nonzero(a > S_MEN)[0]: nd |= {((q//N + i) % N, (q % N + k) % N) for i in range(-2, 4) for k in range(-2, 4)}
        nd = sorted((int(i), int(k)) for i, k in nd); T += [(ph, q) for q in nd]; ix += [S.off[ph] + S.nodes[ph][q] for q in nd]
        if ph == "H": T += [("H", ("const", t)) for t in range(2)]; ix += [S.off[ph] + len(S.nodes[ph]) + t for t in range(2)]
        else: tome(all(1 < min(q) and max(q) < N - 1 for q in nd), "(K1) 相 L の節点が箱の端に届く")
    ix = np.array(ix); out = np.setdiff1d(np.arange(S.ndof), ix); M = np.where(np.arange(S.ndof) < S.off["H"], RHO["L"], RHO["H"])[:, None]*S.M; dm = np.diag(M)
    if len(out): tome(max(np.abs(C[:, out]).max()/np.abs(C).max(), np.abs(K[:, out]).max()/np.abs(K).max(), dm[out].max()/dm.max()) < S_SOTO, "一覧の外の節点が、点に触れている")
    U = np.array([[(q[1]/N, -q[0]/N) if ph == "L" else (float(q == ("const", 0)), float(q == ("const", 1))) for ph, q in T]])[0]
    z = evalz(c, s, 1)[0]; nh = -1j*z/abs(z); f = np.array([t4.pphi(s - m, NC)[0] for m in range(NC)]); g = np.c_[f*nh.real, f*nh.imag].ravel(); Mg = (Phi*(S.wsig*np.hypot(*S.Xp.T))) @ Phi.T
    return dict(T=T, M=M[np.ix_(ix, ix)], C=C[:, ix], K=K[:, ix], G=np.kron(Mg, np.eye(2)), g=g, U=U, cut=set(S.cut), ndof=S.ndof)
def hyou(N, c, W):
    """c の一覧 T にそろえた結びの行列 E と、内の列"""
    S = Hyou(c, N, MU); E, info = R.build_ext(S, 1); pos = {q: j for j, q in enumerate(W["T"])}; ie = []; uchi = np.empty(E.shape[1], int); ph_ = np.empty(E.shape[1], "U1"); gauge = []
    for ph, q in W["T"]:
        if q[0] == "const": ie.append(S.off["H"] + len(S.nodes["H"]) + q[1]); continue
        tome(q in S.nodes[ph], "c に在って E に無い節点が、点に触れている"); ie.append(S.off[ph] + S.nodes[ph][q])
    E = E[ie]
    for ph in "LH":
        ci = S.ext_rows[ph][0]
        for q, j in ci.items(): tome((ph, q) in pos, "内の節点が、c の点に触れていない"); uchi[j] = pos[ph, q]; ph_[j] = ph
        ids = [j for q, j in ci.items() if q[0] != "const"]; gauge.append(ids[int(np.argmax(np.diag(W["M"])[uchi[ids]]))])
    return dict(E=E, uchi=uchi, ph=ph_, gauge=gauge, nL=info["L"]["n_inner"], nH=info["H"]["n_inner"])

# ---- 線形代数の芯（例 1 の小さい行列も、同じ関数を通す） ----
def kitei(E, M):
    """E の列の張る空間の、M で正規直交な基底（尺度 → Cholesky を 2 回。切り捨て無し）"""
    Q = E/np.sqrt(np.einsum("ij,ij->j", E, M @ E))
    for _ in range(2): Q = np.linalg.solve(np.linalg.cholesky(Q.T @ M @ Q), Q.T).T
    tome(np.abs(Q.T @ M @ Q - np.eye(Q.shape[1])).max() < S_TAN, "基底が正規直交にならない"); return Q
def kaisuu(C, Q):
    """C を Q の張る空間に限った時の（階数、特異値の最小 ÷ 最大、核の基底 Q_Z）"""
    _, sv, V = np.linalg.svd(C @ Q, full_matrices=True); r = int((sv > S_ZERO*sv[0]).sum()); return r, (float(sv[-1]/sv[0]) if C.shape[0] <= Q.shape[1] else 0.), Q @ V[r:].T
def nokosu(t): return np.setdiff1d(np.arange(t["E"].shape[1]), t["gauge"])
def mod_kaisuu(A, P=2**31 - 1):
    """整数の行列の階数（素数 P を法とする消去）"""
    A = np.rint(A).astype(np.int64) % P; r = 0
    for j in range(A.shape[1]):
        k = np.nonzero(A[r:, j])[0]
        if not len(k): continue
        A[[r, r + k[0]]] = A[[r + k[0], r]]; A[r] = A[r]*pow(int(A[r, j]), -1, P) % P; q = np.nonzero(A[:, j])[0]; q = q[q > r]; A[q] = (A[q] - A[q, j][:, None]*A[r][None, :] % P) % P; r += 1
        if r == len(A): break
    return r
def s_zero(tm, tp, M):
    """S_0 = S_- ∩ S_+ の、M で正規直交な基底：E_- a のうち、+ の結びを満たす a（整数の行列の核）"""
    A = tm["E"] - tp["E"] @ tm["E"][tp["uchi"]]; tome(np.abs(A - np.rint(A)).max() == 0 and np.abs(A).max() < 2**52, "結びの差が整数でない"); A = A[np.abs(A).max(1) > 0]
    a = nokosu(tm); B = A[:, a]
    if not len(B): return kitei(tm["E"][:, a], M)
    B1 = B/np.linalg.norm(B, axis=1, keepdims=True); _, sv, V = np.linalg.svd(B1, full_matrices=True); r = int((sv > 1e-9*sv[0]).sum()); tome(r == mod_kaisuu(A) == mod_kaisuu(B), "S_0 の次元が、2 つの数え方で合わない"); return kitei(tm["E"][:, a] @ V[r:].T, M)
def atai(W, Qm, Qp):
    """Q_-・Q_+（Z_∓ の、M で正規直交な基底）から：‖L‖、‖∇g·L‖、‖LU‖/‖U‖（U の全部の向きの最大）、cos の列"""
    M, K = W["M"], W["K"]; A = Qp.T @ M @ Qm; D = K @ (Qp @ A - Qm); H = np.linalg.cholesky(W["G"]).T; U = W["U"]; Gu = U.T @ M @ U
    for Q in (Qm, Qp): e = U - Q @ (Q.T @ M @ U); tome(np.sqrt(np.abs(np.diag(e.T @ M @ e)/np.diag(Gu)).max()) < S_U, "定数の速度が Z に無い")
    LU = H @ D @ (Qm.T @ M @ U); return dict(L=float(np.linalg.norm(H @ D, 2)), gL=float(np.linalg.norm(W["g"] @ D)), LU=float(np.linalg.norm(LU @ np.linalg.inv(np.linalg.cholesky(Gu)).T, 2)), cos=np.linalg.svd(A, compute_uv=False))
def shin(W, tm, tp, machi, seisuu=False, kakusu=False):
    """前（tm）と後（tp）の表 → 出す量。+ の側の基底は列を逆の順に作る（同じ空間でも丸めが同じにならないように）"""
    M, C = W["M"], W["C"]; r = dict(n_L=[tm["nL"], tp["nL"]], n_H=[tm["nH"], tp["nH"]]); sa = (tp["nL"] - tm["nL"], tp["nH"] - tm["nH"])
    Sm = kitei(tm["E"][:, nokosu(tm)], M); Sp = kitei(tp["E"][:, nokosu(tp)[::-1]], M); km, hm, Zm = kaisuu(C, Sm); kp, hp, Zp = kaisuu(C, Sp); r["dim_Z"] = [Zm.shape[1], Zp.shape[1]]
    if kakusu: r = dict(sa_n=list(sa), sa_dim_Z=Zp.shape[1] - Zm.shape[1])                          # 決めた置き方の − の側の数を、本番の前に見ない
    try:
        tome(machi is None or sa == tuple(machi), f"整数が見込みと違う：(Δn_L, Δn_H) = {sa}")
        if seisuu: return r
        tome(min(hm, hp) >= S_KAI, "(H1) 跳びの行の階数の比が線より小さい" + ("" if kakusu else f"：S_- {hm:.3e}, S_+ {hp:.3e}")); tome(Zm.shape[1] == Zp.shape[1], f"次元の差が 0 でない：{Zp.shape[1] - Zm.shape[1]:+d}")
        try: h0, wake = kaisuu(C, s_zero(tm, tp, M))[1], "階数の比が線より小さい"
        except (Tomeru, np.linalg.LinAlgError) as e: h0, wake = 0., str(e)                          # S_0 が作れない時も、L の側は出す
        hL =kaisuu(C, kitei(tm["E"][:, [j for j in nokosu(tm) if tm["ph"][j] == "L"]], M))[1]
        if not kakusu: r["kaisuu_no_hi"] = dict(S_m=hm, S_p=hp, S_0=h0, S_L_m=hL)
        v = atai(W, Zm, Zp); e = atai(W, Zm, kaisuu(C, kitei(tm["E"][:, nokosu(tm)[::-1]], M))[2]); r["L"] = dict(L=v["L"], gradg_L=v["gL"], LU_hi=v["LU"], L_onaji=e["L"], eta_0=max(v["LU"], e["L"]))
        if h0 < S_KAI: r["sigma"] = "出さない：(H3) " + wake; return r
        q = float(np.linalg.svd(Sp.T @ M @ Sm, compute_uv=False)[-1]) if Sp.shape == Sm.shape else None; m = float(np.abs(1 - e["cos"]).max()); r["sigma"] = dict(sigma_min=float(v["cos"][-1]), max_1_minus_sigma=float(np.abs(1 - v["cos"]).max()), sigma_S=q, onaji_1_sigma=m, eta_1=None if q is None else max(q, m))
    except Tomeru as e: r["tomatta"] = str(e)
    return r

# ---- 1 つの置き方（例 2〜4 と本番は、この関数だけを通る） ----
def hitotsu(o, kumi, machi, seisuu=False, kakusu=False):
    """kumi：「前後」= E_- と E_+、「同じ」= − の側だけを両方に"""
    t0 = time.time(); r = dict(N=o["N"], p=o["p"], n=o["n"], kumi=kumi)
    try:
        c, s, n = kyokusen(o); d, w = hitotsu_no_kado(o, c); r.update(w=w, hoka_no_kado=d); W = sayou(o, c, s, n); r["byou_c"] = time.time() - t0
        for eta in ETAS:
            try: tm = hyou(o["N"], c - eta/o["N"]*n, W); tp = hyou(o["N"], c + eta/o["N"]*n, W) if kumi == "前後" else tm; r[f"eta={eta:g}h"] = shin(W, tm, tp, machi, seisuu, kakusu)
            except (Tomeru, RuntimeError, np.linalg.LinAlgError) as e: r[f"eta={eta:g}h"] = dict(tomatta=f"{type(e).__name__}: {e}")
    except (Tomeru, RuntimeError, np.linalg.LinAlgError) as e: r["tomatta"] = f"{type(e).__name__}: {e}"
    r["byou"] = time.time() - t0; return r
def honban(): return hitotsu(KETTEI, "前後", (1, -1))

# ---- 例 1：1062_kotae.md の 8 節の小さい行列（CREST ではない） ----
def chiisai():
    def tab(cols, ph, n): E = np.zeros((n, len(cols))); E[cols, range(len(cols))] = 1; return dict(E=E, uchi=np.array(cols), ph=np.array(list(ph)), gauge=[], nL=ph.count("L"), nH=ph.count("H"))
    def go(rl, C, U, same, a, b, phs):
        n = len(phs); M = np.diag([rl if q == "L" else 1. for q in phs]); K = np.zeros((2, n)); K[0, a] = K[1, b] = 1; W = dict(M=M, C=np.array(C, float), K=K, G=np.eye(2), g=np.array([0., 1.]), U=np.array(U, float)[:, None]); t = lambda q: tab(q, "".join(phs[j] for j in q), n)
        return W, t(same + [b]), t(same + [a]), t(same)
    def mi(name, r, te):
        got = {**{k: r["L"][k] for k in ("L", "gradg_L", "LU_hi")}, **{k: r["sigma"][k] for k in ("sigma_min", "sigma_S")}, **{k: r["kaisuu_no_hi"][k] for k in ("S_m", "S_p", "S_0", "S_L_m")}}; return dict(rei=name, te_no_kazu=te, atai={k: got[k] for k in te}, hazure=max(abs(got[k] - v) for k, v in te.items()))
    sq = math.sqrt; o = []
    for e in (1., .01):
        W, m, p, _ = go(e, [[1, -1, 1, -1]], [1, 1, 0, 0], [0, 1], 2, 3, "LHLH"); y = (1 + 2*e)/(1 + e)
        o.append(mi(f"例 1 ε={e:g}", shin(W, m, p, (1, -1)), dict(sigma_min=sq(e/((2 + e)*(1 + 2*e))), L=sq((1 + 1/(2 + e)**2)/y), gradg_L=1/sq(y), LU_hi=0., sigma_S=0.)))
    W, m, p, _ = go(1., [[1, -1, 0, -1]], [1, 1, 0, 0], [0, 1], 2, 3, "LHLH"); o.append(mi("例 2 (ア)", shin(W, m, p, (1, -1)), dict(sigma_min=0., L=sq(2/3), gradg_L=sq(2/3), LU_hi=0., sigma_S=0.)))
    C = [[1, 0, -sq(2), 0, 1, 1], [0, sq(2), 0, -1, 1, -1]]
    for e in (1., .01):
        W, m, p, _ = go(e, C, [sq(2), 0, 1, 0, 0, 0], [0, 1, 2, 3], 4, 5, "LLHHLH"); a, b = 1/(1/e + 2), 1/(2/e + 1); G, Np, Nm = a - b, e + a + b, 1 + a + b; hi = lambda x: (lambda q: sq(q[0]/q[1]))(np.linalg.eigvalsh(np.array(x)))
        o.append(mi(f"例 2 (イ) ε={e:g}", shin(W, m, p, (1, -1)), dict(sigma_min=abs(G)/sq(Np*Nm), L=sq((1 + (G/Np)**2)/Nm), gradg_L=1/sq(Nm), LU_hi=0., sigma_S=0., S_0=hi([[1/e + 2, 0], [0, 2/e + 1]]), S_m=hi([[1/e + 3, -1], [-1, 2/e + 2]]), S_p=hi([[2/e + 2, 1/e], [1/e, 3/e + 1]]), S_L_m=sq(.5))))
    W, _, p, m = go(1., [[1, -1, 1, -1]], [1, 1, 0, 0], [0, 1], 2, 3, "LHLH"); o.append(dict(rei="例 3（次元の違い）", deta=shin(W, m, p, None))); return o
def marume():
    """例 5：決めた置き方の c（表は作らない）を、法線の向きに丸めの大きさだけ動かした時の、切れたセル・一覧・M・C・K* の替わり"""
    c, s, n = kyokusen(KETTEI); N = KETTEI["N"]; i, k = KETTEI["p"]; W = [sayou(KETTEI, c + d*n, s, n) for d in (0., -2e-15, 2e-15)]; f = lambda A, B: float(np.abs(A - B).max()/np.abs(A).max()); b = W[0]
    return [dict(zurashi=d, sayuu_no_seru_ga_kireteiru=dict(hidarishita=(i - 1, k - 1) in q["cut"], migiue=(i, k) in q["cut"]), kireta_seru=len(q["cut"]), ndof=q["ndof"], ichiran=len(q["T"]), ichiran_onaji=q["T"] == b["T"], **({f"sa_{x}": f(b[x], q[x]) for x in "MCK"} if q["T"] == b["T"] else {})) for d, q in zip((0., -2e-15, 2e-15), W)]
def s_zero_no_terashi():
    """例 6：S_0 の作り（shin が呼ぶ s_zero）を CREST の大きさで通す。1 < w < 2 の置き方。2 つの次元の数え方が合う（合わなければ止まる）事と、S_0 が S_- にも S_+ にも入る事だけ。L・σ・比・次元は出さない"""
    c, s, n = kyokusen(W15); W = sayou(W15, c, s, n); h = ETAS[0]/W15["N"]; tm, tp = hyou(W15["N"], c - h*n, W), hyou(W15["N"], c + h*n, W); M = W["M"]; Q = s_zero(tm, tp, M); o = {}
    for x, t in (("S_m", tm), ("S_p", tp)): B = kitei(t["E"][:, nokosu(t)], M); e = Q - B @ (B.T @ M @ Q); o["hazure_" + x] = float(np.sqrt(np.abs(np.linalg.eigvalsh(e.T @ M @ e)).max()))
    return dict(futatsu_no_kazoe_ga_au=True, hyou_ga_chigau=bool(tm["E"].shape != tp["E"].shape), **o)

# ---- 入口 ----
def sen_no_commit(x):
    """線の紙の commit：40 桁で、この写しに在る物だけ"""
    return bool(re.fullmatch(r"[0-9a-f]{40}", x)) and subprocess.run(["git", "-C", NE, "cat-file", "-e", x + "^{commit}"], capture_output=True).returncode == 0
def han():
    sha = lambda f: hashlib.sha256(open(f, "rb").read()).hexdigest(); return dict(head=subprocess.run(["git", "-C", NE, "rev-parse", "HEAD"], capture_output=True, text=True).stdout.strip(), sha256={os.path.basename(f): sha(f) for f in [os.path.abspath(__file__)] + [os.path.join(STEP, q + ".py") for q in ("r2space", "t4", "cut", "curve", "ba", "a14", "r3o2")]}, numpy=np.__version__)
def kaku(f, d):
    d = {**d, "byou_CPU": time.process_time(), "saidai_GB": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/2**20}; json.dump(d, open(f, "w"), ensure_ascii=False, indent=1, default=float); print("書いた", os.path.basename(f), "CPU %.0f 秒 %.2f GB" % (d["byou_CPU"], d["saidai_GB"]))
REI = {"1": chiisai, "2": lambda: hitotsu(KETTEI, "同じ", (0, 0), kakusu=True), "3": lambda: hitotsu(W06, "前後", (0, 0)), "4": lambda: [hitotsu(W15, "前後", (6, 0), seisuu=True), hitotsu(W30, "前後", (1, 0), seisuu=True)], "5": marume, "6": s_zero_no_terashi}
if __name__ == "__main__":
    if len(sys.argv) == 4 and sys.argv[1] == "honban":
        if not sen_no_commit(sys.argv[2]): sys.exit("始めない：線の紙の commit（40 桁）が無い")
        if os.path.exists(sys.argv[3]): sys.exit("始めない：出力が既に在る（本番は 1 回だけ）")
        if not os.access(os.path.dirname(os.path.abspath(sys.argv[3])), os.W_OK): sys.exit("始めない：出力の場所に書けない")
        kaku(sys.argv[3], dict(iriguchi="honban", sen=sys.argv[2], **han(), kekka=honban()))
    elif len(sys.argv) > 2 and sys.argv[1] == "tameshi" and set(sys.argv[2:]) <= set(REI):
        f = os.path.join(HERE, "1067_tameshi.json"); d = json.load(open(f)) if os.path.exists(f) else {}
        d.update(sen_no_shirabe=dict(head=sen_no_commit(han()["head"]), zero=sen_no_commit("0"*40), mijikai=sen_no_commit("458446ec")))
        for q in sys.argv[2:]: t = time.process_time(); d["rei" + q] = dict(kekka=REI[q](), CPU=time.process_time() - t, **han())
        kaku(f, d); print(json.dumps({k: d[k] for k in d if k[3:] in sys.argv[2:]}, ensure_ascii=False, indent=1, default=float))
    else: sys.exit(__doc__)
