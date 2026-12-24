"""How much of the sparse structure changes from step to step (series T, the curves of the log only; no solve, no error value). Unknowns are numbered by (phase, i, k), so patterns of different steps can be compared.
Pattern of E^T G E: every cell of a phase couples all the inner nodes that its 36 nodes are tied to. Usage: structure.py <log> <out.json>"""
import sys, json, time; sys.path[:0] = __import__("os").environ["CREST_TOOL_PATH"].split(":")
import numpy as np, scipy.sparse as sps, r3o2 as D
R, N, NC = D.R, D.N, D.NC; R.Space._acc = lambda *a: None; ID = lambda ph, j: (0 if ph == "L" else N*N + 2) + (2*N*N if j[0] == "const" else j[0]*N + j[1])
nt = 2*N*N + 4
def build(c):
    S = R.Space(c, N, {"L": .01, "H": .01}); E, info = R.build_ext(S, 1); cut = set(S.cut); rows = []; inner = set(); ties = {}; cells = {}
    for p, ph in enumerate("LH"):
        cidx, tl = S.ext_rows[ph]; inner |= {(p, j) for j in cidx if j[0] != "const"}
        for j, t in tl.items(): ties[p, j] = tuple(sorted((i, e) for i, e in t if e))
        x, z, w = S.pts[ph]; cs = {(a % N, b % N) for a, b in zip(np.floor(x*N).astype(int), np.floor(z*N).astype(int))}; cells[p] = cs
        for a, b in cs:
            o = set()
            for q in range(-2, 4):
                for r in range(-2, 4): j = ((a + q) % N, (b + r) % N); o |= {p*N*N + i[0]*N + i[1] for i, e in ties[p, j]} if (p, j) in ties else {p*N*N + j[0]*N + j[1]}
            rows.append(sorted(o))
    B = sps.csr_matrix((np.ones(sum(map(len, rows))), np.concatenate(rows), np.r_[0, np.cumsum([len(r) for r in rows])]), shape=(len(rows), 2*N*N)); P = (B.T @ B).tocsr(); P.data[:] = 1; return dict(cut=cut, cells=cells, inner=inner, ties=ties, P=P, C=2*NC - 1, nE=sum(map(len, ties.values())), t=info)
def main():
    global L
    L = [json.loads(l) for l in open(sys.argv[1]) if l.startswith('{"rec"')]; cv = [np.array(l["rec"]["curve"][0]) + 1j*np.array(l["rec"]["curve"][1]) for l in L[1:]]; prev = None; out = []; t0 = time.time()
    base = None
    for k, c in enumerate(cv):
        q = build(c); P = q["P"]
        if prev:
            d = (P != prev["P"]).nnz; un = {p: (q["cells"][p] - q["cut"]) & (prev["cells"][p] - prev["cut"]) for p in (0, 1)}; tk = set(q["ties"]) | set(prev["ties"])
            out.append(dict(k=k + 1, ncut=len(q["cut"]), cut_new=len(q["cut"] - prev["cut"]), inner=len(q["inner"]), inner_changed=len(q["inner"] ^ prev["inner"]), ties=len(q["ties"]), ties_changed=sum(q["ties"].get(j) != prev["ties"].get(j) for j in tk), nnz=int(P.nnz), nnz_changed=int(d), same=bool(d == 0), maxrow=int(np.diff(P.indptr).max()), uncut_same=sum(map(len, un.values())), uncut=sum(len(q["cells"][p] - q["cut"]) for p in (0, 1)), cut_plus_new=len(q["cut"] | prev["cut"])))
        if base is None: base = P.copy(); u = P.copy(); hist = []
        u = u + P; u.data[:] = 1; hist.append(int(u.nnz)); prev = q
    f = lambda key: [float(np.median([o[key] for o in out])), max(o[key] for o in out)]
    s = dict(N=N, NC=NC, steps=len(out), secs=time.time() - t0, same_pattern_steps=sum(o["same"] for o in out), same_ties_steps=sum(o["ties_changed"] == 0 for o in out), same_inner_steps=sum(o["inner_changed"] == 0 for o in out), same_cut_steps=sum(o["cut_new"] == 0 for o in out), **{k: f(k) for k in ("ncut", "cut_new", "inner", "inner_changed", "ties", "ties_changed", "nnz", "nnz_changed", "maxrow", "uncut", "uncut_same")}, union_over_first=[round(h/hist[0], 3) for h in hist[::max(1, len(hist)//8)]], union_all=hist[-1]/hist[0])
    json.dump(dict(summary=s, steps=out), open(sys.argv[2], "w")); print(json.dumps(s))
if __name__ == "__main__": main()
