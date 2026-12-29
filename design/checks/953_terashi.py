"""#953 の小さい照らし（見込みは 953_tameshi.md の 6 節、流す前に固定）。始めの円の空間だけを作り、試しの側の外れの乗数と大きさを読む。流れは解かない。
使い方：python -B 953_terashi.py <crest/step の道> <出す JSON> 24 36 48"""
import sys, json, time, numpy as np
sys.path.insert(0, sys.argv[1])
import t4, r2space as R
LD = np.longdouble; UR = 2.0**-53; R.Space.PAD = 1; t4.R0 = .26
def one(N):
    t0 = time.time(); Nc = 2*N//3; c = t4.make_c(Nc, ((.5473 - .5)*N, (.5119 - .5)*N), N)
    S = R.Space(c, N, {"L": 1.0, "H": 1.0}); E, info = R.build_ext(S, 1); Z, k = R.kernel_ext(S, E); C = S.C
    # 残した行・外の行
    kept = np.full(E.shape[1], -1); out = []
    for p in ("L", "H"):
        cidx, ties = S.ext_rows[p]; nd = S.nodes[p]; o = S.off[p]
        for j, q in cidx.items(): kept[q] = o + (len(nd) + j[1] if j[0] == "const" else nd[j])
        out += [(o + nd[j], [cidx[a] for a, _ in tl], np.array([e for _, e in tl], LD)) for j, tl in ties.items()]
    assert np.array_equal(E[kept], np.eye(len(kept))); rows = np.array([a for a, _, _ in out]); Zr = Z[kept].astype(LD)
    z = np.stack([Z[a].astype(LD) - e @ Zr[q] for a, q, e in out])                       # 結びの外れ（列ごと）
    kap = np.zeros((C.shape[0], Z.shape[1]), LD); Cl, Zl = C.astype(LD), Z.astype(LD)
    for a in range(0, Z.shape[0], 256): kap += Cl[:, a:a + 256] @ Zl[a:a + 256]            # 拘束の外れ（落とした行も。組んだ C の値で）
    kz = Cl[:, rows] @ z                                                                  # そのうち結びの外れを通る分
    K = Z.T @ (S.M + S.A) @ Z; L = np.linalg.cholesky((K + K.T)/2)
    sup = lambda B: float(np.linalg.norm(np.linalg.solve(L, np.asarray(B, float).T), 2))  # sup_w |B w| / |||Zw|||
    # 圧力の形の汎関数 b(v) = oint cos(2 pi y) [v.n] と、法線の行への射影の係数
    J = S.curve_vel_matrix("L", "N") - S.curve_vel_matrix("H", "N"); ph = np.cos(2*np.pi*S.Xc[:, 1]); b = J.T @ (S.wsig*ph)
    P = np.stack([t4.pphi(S.sig - m - .5, Nc) for m in range(Nc)], 1); sw = np.sqrt(S.wsig*np.hypot(*S.Xp.T)); lam, *_ = np.linalg.lstsq(P*sw[:, None], ph*sw, rcond=None)
    rest = b - C[:Nc].T @ lam; a1 = np.abs(C[:Nc]).sum(0); q = a1 > 0
    # 右逆の大きさ：S = CE (E^T M E)^-1 (CE)^T の、和の行の分（0）を除いた最小の固有値
    Mr = E.T @ S.M @ E; keep = np.ones(len(kept), bool)
    for p in ("L", "H"):
        ids = [v for kk, v in S.ext_rows[p][0].items() if kk[0] != "const"]; keep[ids[int(np.argmax(np.diag(Mr)[ids]))]] = False
    CE = (C @ E)[:, keep]; d = 1/np.sqrt(np.diag(Mr)[keep]); G = np.linalg.cholesky(d[:, None]*Mr[np.ix_(keep, keep)]*d); Y = np.linalg.solve(G, d[:, None]*CE.T); ev = np.linalg.eigvalsh(Y.T @ Y)
    return dict(N=N, Nc=Nc, ndof=S.ndof, nz=Z.shape[1], n_outer=len(out), sat=k["sat"], smin_rel=k["smin_rel"],
        P1=float((np.abs(C[:Nc].sum(0))[q]/a1[q]).max()), P1_abs=float(np.abs(C[:Nc].sum(0)).max()/np.abs(C).max()),
        P2_bo=float(np.linalg.norm(b[rows])), P2_rest=float(np.linalg.norm(rest[rows])), P2_all=float(np.linalg.norm(b)), P2_rest_all=float(np.linalg.norm(rest)), P2_restZ=sup((rest @ Z)[None]),
        P3=sup(kap)/UR, P3_z=sup(kz)/UR, P3_qr=sup(kap - kz)/UR, P4=sup(z)/UR, P5=sup((lam.astype(LD) @ kap[:Nc])[None]), P5_h4=.1/N**4,
        P6=float(1/np.sqrt(ev[1])), ev=[float(x) for x in ev[:3]], secs=time.time() - t0)
res = []
for N in map(int, sys.argv[3:]):
    res.append(one(N)); print(json.dumps(res[-1]), flush=True); json.dump(res, open(sys.argv[2], "w"), indent=1)
