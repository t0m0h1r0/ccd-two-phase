"""#953 の小さい照らし 2（1 度目で外れた P1・P4・P6 の判別。見込みは 953_tameshi.md の 6.2 節、流す前に固定）。
使い方：python -B 953_terashi2.py <crest/step の道> <出す JSON> 24 36 48"""
import sys, json, time, numpy as np
sys.path.insert(0, sys.argv[1])
import t4, r2space as R
LD = np.longdouble; UR = 2.0**-53; R.Space.PAD = 1; t4.R0 = .26
def one(N):
    t0 = time.time(); Nc = 2*N//3; S = R.Space(t4.make_c(Nc, ((.5473 - .5)*N, (.5119 - .5)*N), N), N, {"L": 1.0, "H": 1.0}); E, info = R.build_ext(S, 1); Z, k = R.kernel_ext(S, E); C = S.C
    kept = np.full(E.shape[1], -1); out = []; keep = np.ones(E.shape[1], bool); Mr = E.T @ S.M @ E
    for p in ("L", "H"):
        cidx, ties = S.ext_rows[p]; nd = S.nodes[p]; o = S.off[p]
        for j, q in cidx.items(): kept[q] = o + (len(nd) + j[1] if j[0] == "const" else nd[j])
        out += [(o + nd[j], [cidx[a] for a, _ in tl], np.array([e for _, e in tl], LD), p) for j, tl in ties.items()]
        ids = [v for kk, v in cidx.items() if kk[0] != "const"]; keep[ids[int(np.argmax(np.diag(Mr)[ids]))]] = False
    rows = np.array([a for a, *_ in out]); Zr = Z[kept].astype(LD); z = np.asarray(np.stack([Z[a].astype(LD) - e @ Zr[q] for a, q, e, _ in out]), float); KE = np.array([float(np.abs(e).sum()) for _, _, e, _ in out])
    K = Z.T @ (S.M + S.A) @ Z; L = np.linalg.cholesky((K + K.T)/2); sup = lambda B: float(np.linalg.norm(np.linalg.solve(L, B.T), 2)) if len(B) else 0.
    seen = np.diag(S.M)[rows] > 0                                                          # 台が自分の相に入る外の節点（ほかは PAD で足した節点）
    # 長い波の法線の跳び r_m = cos(2 pi k (m+1/2)/Nc) を持つ一番小さい場の大きさ
    CE = (C @ E)[:, keep]; d = 1/np.sqrt(np.diag(Mr)[keep]); G = np.linalg.cholesky(d[:, None]*Mr[np.ix_(keep, keep)]*d); Y = np.linalg.solve(G, d[:, None]*CE.T); ev, V = np.linalg.eigh(Y.T @ Y); Hc = 2*np.pi*.26/Nc; q = {}
    for m in (1, 2, 4):
        r = np.r_[np.cos(2*np.pi*m*(np.arange(Nc) + .5)/Nc), np.zeros(Nc)]; a = V.T @ r; q[m] = [float(np.sqrt((a[1:]**2/ev[1:]).sum()/(r @ r))), float(np.sqrt(.26/(2*m*Hc)))]
    w1 = V[:, 1]; f = np.abs(np.fft.rfft(w1[Nc:]))**2; g = np.abs(np.fft.rfft(w1[:Nc]))**2
    return dict(N=N, Q1=q, Q1_min=float(1/np.sqrt(ev[1])), minvec_tangent=float((w1[Nc:]**2).sum()), minvec_peak=[int(np.argmax(g)), int(np.argmax(f))],
        n_outer=len(out), n_seen=int(seen.sum()), Q2_all=sup(z)/UR, Q2_seen=sup(z[seen])/UR, Q2_pad=sup(z[~seen])/UR, KE_seen=float(KE[seen].max()), KE_pad=float(KE[~seen].max()) if (~seen).any() else 0.,
        Q3=float(np.abs(C[:Nc].sum(0)).max()/np.abs(C[:Nc]).sum(0).max()), Q3_z=float(np.abs(C[:, rows[~seen]]).max()) if (~seen).any() else 0., secs=time.time() - t0)
res = []
for N in map(int, sys.argv[3:]):
    res.append(one(N)); print(json.dumps(res[-1]), flush=True); json.dump(res, open(sys.argv[2], "w"), indent=1)
