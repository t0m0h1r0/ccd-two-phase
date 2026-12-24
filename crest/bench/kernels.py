"""Cluster alone, on the real inputs: the tool's own functions (orig), NumPy rewritten (np), Numba (nb), Rust (rs). One JSON line per variant.
Usage: kernels.py <in.npz> <threads> <repeat> [variants]. Times: wall seconds for both phases together; median, min, max. The first Numba call (load of the cache or compilation) is reported apart."""
import sys, json, time, resource; sys.path[:0] = __import__("os").environ["CREST_TOOL_PATH"].split(":")
import numpy as np
d = np.load(sys.argv[1]); nt, rep = int(sys.argv[2]), int(sys.argv[3]); var = (sys.argv[4] if len(sys.argv) > 4 else "orig,np,nb,rs").split(","); F, y0, tau = d["F"], d["y0"], float(d["tau"]); n0, nm = int(d["nd0"]), int(d["ndm"]); PH = "LH"
sp = {(p, s): (np.ascontiguousarray(d[f"{p}_lut{s}"]), int(d[f"{p}_off{s}"]), 2 if p == "H" else 0, n) for p in PH for s, n in (("0", n0), ("m", nm))}; pt = {p: (d[f"{p}_x"], d[f"{p}_z"], d[f"{p}_w"], float(d[f"{p}_rho"])) for p in PH}
def tools():
    import r3r_d as T3, r3g as G, scipy.sparse as sps
    class S: pass
    def mk(p, s): o = S(); o.N = int(d["N"]); o.lut = {p: sp[p, s][0]}; o.nodes = {p: range(int(sp[p, s][0].max()) + 1)}; o.off = {p: sp[p, s][1]}; o.ndof = sp[p, s][3]; return o
    A, B = {p: mk(p, "0") for p in PH}, {p: mk(p, "m") for p in PH}
    def run(clk):
        R = {}; Bm = {}; M = np.zeros((nm, nm))
        for p in PH:
            x, z, w, rho = pt[p]; t = time.perf_counter(); X, Z, ch, it, _ = T3.flow(A[p], p, y0, x, z, tau/2); clk["carry"] += time.perf_counter() - t; t = time.perf_counter(); B0, _ = G.bmat(A[p], p, x, z); tv = B0 @ y0; clk["vel"] += time.perf_counter() - t
            t = time.perf_counter(); Bm[p], _ = G.bmat(B[p], p, X, Z); W = np.tile(w, 2); M += rho*(Bm[p].T @ sps.diags(W) @ Bm[p]).toarray(); clk["assemble"] += time.perf_counter() - t; R[p] = (X, Z, tv[:len(x)], tv[len(x):], it)
        r = np.zeros(nm); t = time.perf_counter()
        for p in PH: W = np.tile(pt[p][2], 2); r += pt[p][3]*(Bm[p].T @ (W*(np.r_[R[p][2], R[p][3]] - Bm[p] @ ym)))
        clk["load"] += time.perf_counter() - t; return R, M, r
    return run
def native(K):
    def run(clk):
        R = {}; M = np.zeros((nm, nm)); r = np.zeros(nm)
        for p in PH:
            x, z, w, rho = pt[p]; t = time.perf_counter(); X, Z, ch, it, _ = K.carry(sp[p, "0"], y0, x, z, tau/2, F); a = time.perf_counter(); u, v, _ = K.vel(sp[p, "0"], y0, x, z, F); b = time.perf_counter(); K.assemble(sp[p, "m"], X, Z, w, rho, F, M); c = time.perf_counter(); K.load(sp[p, "m"], X, Z, w, rho, u, v, ym, F, r); e = time.perf_counter()
            for k, q in zip(("carry", "vel", "assemble", "load"), (a - t, b - a, c - b, e - c)): clk[k] += q
            R[p] = (X, Z, u, v, it)
        return R, M, r
    return run
ym = np.random.default_rng(1).standard_normal(nm)*np.abs(y0).max()          # any coefficients will do for the residual load
def main():
    for v in var:
        if v == "orig": run = tools()
        else:
            import importlib; K = importlib.import_module("crest_proto." + {"np": "k_numpy", "nb": "k_numba", "rs": "k_rust"}[v]); run = native(K)
            if v != "np": K.threads(nt)
        C = []; t = time.perf_counter()
        for i in range(rep + 1): clk = dict(carry=0., vel=0., assemble=0., load=0.); run(clk); clk["all"] = sum(clk.values()); C.append(clk); first = time.perf_counter() - t if i == 0 else first
        print(json.dumps(dict(N=int(d["N"]), var=v, threads=nt, npts=sum(len(pt[p][0]) for p in PH), ndof=nm, first=round(first, 4), **{k: [round(float(f([c[k] for c in C[1:]])), 5) for f in (np.median, np.min, np.max)] for k in C[0]}, rss_GB=round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/2**20, 3))), flush=True)
if __name__ == "__main__": main()
