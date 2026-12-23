"""B 7995462499 の 2：結びの今の決め方（r2space.build_ext と同じ選び方を書き直した物）で、可換の延長 E0・E1・E2 が在るかを作って確かめる。
節点の格子（周期）の上の立方体の複体。0-胞=節点、1-胞=隣の節点の組、2-胞=単位の正方形。S の係数=0-胞、curl の先の係数=1-胞（差分）、div の先=2-胞。
辺の鎖：(素) ∂σ の条件だけの最小ノルム。(area) x dy も写す 1 行を足す。(all) テンソルの 1 形式を全部写す。const2 は E²1=1 の誤り。
内の複体 C = 内の節点と、その間の辺・面。作り：辺 e ごとに ∂σ_e = λ(頭) − λ(尾) を、面 q ごとに ∂π_q = Σ±σ_e を、近くの C の中で解く。
usage: python 685_commuting_ext.py"""
import numpy as np

def lag(t):                       # 6 点 0..5 の Lagrange 基底の t での値
    return np.array([np.prod([(t - b)/(a - b) for b in range(6) if b != a]) for a in range(6)])
LAM = [np.abs(lag(-d)).sum() for d in range(12)]

def classify(N, disks, inside):
    """cells: full = 相に丸ごと入る / meet = 相に交わる（円との距離で厳密に判定）。"""
    H = 1.0/N; full = np.zeros((N, N), bool); meet = np.zeros((N, N), bool)
    for i in range(N):
        for k in range(N):
            dmin, dmax = [], []
            for (cx, cy, R) in disks:
                vals = []
                for sx in (-1, 0, 1):
                    for sy in (-1, 0, 1):
                        ax, ay = cx + sx - i*H, cy + sy - k*H        # セル内の座標での中心
                        nx, ny = min(max(ax, 0), H), min(max(ay, 0), H)
                        far = max(np.hypot(ax - u, ay - v) for u in (0, H) for v in (0, H))
                        vals.append((np.hypot(ax - nx, ay - ny) - R, far - R))
                dmin.append(min(v[0] for v in vals)); dmax.append(min(v[1] for v in vals))
            if inside:
                full[i, k] = any(d <= 0 for d in dmax); meet[i, k] = any(d < 0 for d in dmin)
            else:
                full[i, k] = all(d >= 0 for d in dmin); meet[i, k] = all(d > 0 for d in dmax)
    return full, meet

def build(N, disks, inside, box=1, mom=None, blocks=False):
    full, meet = classify(N, disks, inside)
    sup = lambda a: np.any([np.roll(a, (-x, -y), (0, 1)) for x in range(-3, 3) for y in range(-3, 3)], axis=0)
    inner = sup(full); active = sup(meet); w = lambda j: (j[0] % N, j[1] % N)
    blk = {}                      # node -> (lx, ly) : 6x6 の内の塊（持ち上げた整数座標）
    lam = {}
    for j in map(tuple, np.argwhere(active)):
        if inner[j]: lam[j] = {j: 1.0}; continue
        best = None
        for lx in range(j[0] - 8, j[0] + 4):
            for ly in range(j[1] - 8, j[1] + 4):
                dx = max(lx - j[0], j[0] - lx - 5, 0); dy = max(ly - j[1], j[1] - ly - 5, 0)
                if dx > 3 or dy > 3: continue
                key = (LAM[dx]*LAM[dy], dx + dy, lx % N, ly % N)
                if best is not None and key >= best[0]: continue
                if all(inner[w((lx + a, ly + b))] for a in range(6) for b in range(6)): best = (key, lx, ly)
        if best is None: return dict(fail="内の塊が無い")
        _, lx, ly = best; blk[j] = (lx - j[0], ly - j[1])
        ex, ey = lag(j[0] - lx), lag(j[1] - ly)
        lam[j] = {w((lx + a, ly + b)): ex[a]*ey[b] for a in range(6) for b in range(6)}
    # 胞：辺 (node, dir)、面 node
    add = lambda j, d: w((j[0] + (d == 0), j[1] + (d == 1)))
    edges = [(j, d) for j in lam for d in (0, 1) if add(j, d) in lam]
    faces = [j for j in lam if all(w((j[0] + a, j[1] + b)) in lam for a in (0, 1) for b in (0, 1))]
    inE = lambda j, d: inner[j] and inner[add(j, d)]
    inF = lambda j: all(inner[w((j[0] + a, j[1] + b))] for a in (0, 1) for b in (0, 1))
    if blocks:                    # C = 満ちたセルの 6x6 の塊の和（台に満ちたセルを持つ辺・面だけ）
        BE = {0: set(), 1: set()}; BF = set()
        for c in map(tuple, np.argwhere(full)):
            for a in range(-2, 4):
                for b in range(-2, 4):
                    n = w((c[0] + a, c[1] + b))
                    if a < 3: BE[0].add(n)
                    if b < 3: BE[1].add(n)
                    if a < 3 and b < 3: BF.add(n)
        inE = lambda j, d: j in BE[d]; inF = lambda j: j in BF
    def neighbourhood(base, offs):    # offs: base からの相対の塊。C の中の箱
        lo = np.min(offs, axis=0) - box; hi = np.max(offs, axis=0) + box
        return [w((base[0] + a, base[1] + b)) for a in range(lo[0], hi[0] + 1) for b in range(lo[1], hi[1] + 1)]
    def offsets(j, base):
        rel = tuple(((j[t] - base[t] + N//2) % N) - N//2 for t in (0, 1))
        if j in blk: o = blk[j]; return [(rel[0] + o[0], rel[1] + o[1]), (rel[0] + o[0] + 5, rel[1] + o[1] + 5), rel]
        return [rel]
    sig = {}; bad_e = 0
    for (j, d) in edges:
        if inE(j, d): sig[(j, d)] = {(j, d): 1.0}; continue
        h = add(j, d)
        nodes = [n for n in neighbourhood(j, offsets(j, j) + offsets(h, j)) if inner[n]]; nid = {n: i for i, n in enumerate(nodes)}
        es = [(n, t) for n in nodes for t in (0, 1) if add(n, t) in nid and inE(n, t)]
        B = np.zeros((len(nodes), len(es)))
        for c, (n, t) in enumerate(es): B[nid[add(n, t)], c] += 1; B[nid[n], c] -= 1
        rhs = np.zeros(len(nodes))
        for n, v in lam[h].items(): rhs[nid[n]] += v
        for n, v in lam[j].items(): rhs[nid[n]] -= v
        if mom:                                   # 閉じていない多項式の 1 形式も写す条件を足す
            def rel(n): return [(((n[t] - j[t] + N//2) % N) - N//2)/6 for t in (0, 1)]
            rows = []; vals = []
            forms = [(1, 1, 0)] if mom == "area" else [(t, a, b) for t in (0, 1) for a in range(5 if t == 0 else 6) for b in range(6 if t == 0 else 5)]
            for (t0, a, b) in forms:
                f = lambda n, t: (rel(n)[0]**a)*(rel(n)[1]**b) if t == t0 else 0.0
                rows.append([f(n, t) for (n, t) in es]); vals.append(f(j, d))
            B = np.vstack([B, rows]); rhs = np.concatenate([rhs, vals])
        x = np.linalg.lstsq(B, rhs, rcond=None)[0]
        if np.abs(B @ x - rhs).max() > 1e-7: bad_e += 1
        sig[(j, d)] = {es[c]: x[c] for c in range(len(es)) if abs(x[c]) > 1e-13}
    if bad_e: return dict(fail=f"辺の鎖が無い {bad_e} 本（近くの C でつながらない）", N=N)
    pi = {}; bad_f = 0
    for q in faces:
        if inF(q): pi[q] = {q: 1.0}; continue
        bnd = [((q, 0), 1), ((add(q, 0), 1), 1), ((add(q, 1), 0), -1), ((q, 1), -1)]
        z = {}
        for e, s in bnd:
            for f, v in sig[e].items(): z[f] = z.get(f, 0) + s*v
        offs = []
        for a in (0, 1):
            for b in (0, 1): offs += offsets(w((q[0] + a, q[1] + b)), q)
        used = [tuple(((n[t] - q[t] + N//2) % N) - N//2 for t in (0, 1)) for (n, _) in z]
        nodes = set(n for n in neighbourhood(q, offs + used + [(u[0] + 1, u[1] + 1) for u in used]) if inner[n])
        fs = [n for n in nodes if inF(n) and w((n[0] + 1, n[1] + 1)) in nodes]
        es = sorted(set([(n, t) for n in nodes for t in (0, 1) if add(n, t) in nodes and inE(n, t)]) | set(z)); eid = {e: i for i, e in enumerate(es)}
        B = np.zeros((len(es), len(fs)))
        for c, n in enumerate(fs):
            for e, s in [((n, 0), 1), ((add(n, 0), 1), 1), ((add(n, 1), 0), -1), ((n, 1), -1)]:
                if e not in eid: break
                B[eid[e], c] += s
        rhs = np.zeros(len(es))
        for e, v in z.items(): rhs[eid[e]] += v
        x = np.linalg.lstsq(B, rhs, rcond=None)[0] if fs else np.zeros(0)
        r = B @ x - rhs
        if np.abs(r).max() > 1e-8: bad_f += 1
        pi[q] = {fs[c]: x[c] for c in range(len(fs)) if abs(x[c]) > 1e-13}
    if bad_f: return dict(fail=f"面の鎖が無い {bad_f} 枚（近くの C に穴）", N=N)
    # 確かめ：定数の一様な流れ・5 次の流れ関数（周期の持ち上げは局所）
    c_err = max(abs(sum(v for (n, t), v in sig[e].items() if t == d0) - (1.0 if e[1] == d0 else 0.0)) for e in edges for d0 in (0, 1))
    c2 = max(abs(sum(pi[q].values()) - 1.0) for q in faces)
    def psi(n, base):
        x, y = [((n[t] - base[t] + N//2) % N) - N//2 for t in (0, 1)]
        return (x**5 - 2*x**3*y**2 + x*y**4 + 3*x*y - y**2)/1e2
    p_err = 0.0; scale = 0.0
    for (j, d) in edges:
        lhs = sum(v*(psi(add(n, t), j) - psi(n, j)) for (n, t), v in sig[(j, d)].items())
        rhs = psi(add(j, d), j) - psi(j, j); p_err = max(p_err, abs(lhs - rhs)); scale = max(scale, abs(rhs))
    supp = {}
    for e, s in sig.items():
        for f in s: supp[f] = supp.get(f, 0) + 1
    # 素朴な作り（辺を尾の節点の塊のテンソル差分で）が可換でない事：塊の違う隣の組の数
    diff = sum(1 for (j, d) in edges if not inE(j, d) and j in blk and add(j, d) in blk and blk[j] != blk[add(j, d)])
    return dict(N=N, n_tied_nodes=len(blk), n_edges_tied=sum(not inE(*e) for e in edges), edges_blocks_differ=diff,
                const1=f"{c_err:.1e}", const2=f"{c2:.1e}", poly_dpsi=f"{p_err/scale:.1e}",
                max_row=round(max(sum(map(abs, s.values())) for s in sig.values()), 1),
                max_row2=round(max(sum(map(abs, s.values())) for s in pi.values()), 1),
                max_support=max(supp.values()))

if __name__ == "__main__":
    one = lambda dx, dy: [(0.5 + dx, 0.5 + dy, 0.25)]
    for N in (24, 32, 48, 64):
        for off in ((0.0, 0.0), (0.31/N, 0.17/N)):
            for inside in (True, False):
                if N > 32 and off == (0.0, 0.0): continue
                print(f"circle N={N} off={tuple(round(v*N, 2) for v in off)} inside={inside}:", build(N, one(*off), inside), flush=True)
                print("   area:", build(N, one(*off), inside, mom="area"), flush=True)
                if N <= 32: print("   all:", build(N, one(*off), inside, box=2, mom="all"), flush=True)
    for gap in (8, 4, 2, 1):
        N = 64; R = 0.18; g = gap/N
        d = [(0.5 - R - g/2, 0.5, R), (0.5 + R + g/2, 0.5, R)]
        for inside in (True, False):
            print(f"two drops gap={gap}h inside={inside}:", build(N, d, inside, mom="area"), flush=True)
