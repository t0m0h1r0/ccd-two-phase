"""Plan 1 of #757 (lines: qa/757-dense-diag 52a637a6, design/checks/757_e_diag/LINES.md) on the kept states of one run: end of step (s_k) and midpoint (st_k).
Written by G (session script case1.py, SHA-256 2546bfbe..., N = 24 rows of #757 8088725304); put in order here by o4: the run is an argument, the step scripts are those of crest/step (fastA, as the runs), a guard on the run that may be opened, and the columns marked + were added.
  source crest/step/env.sh theoremA N 1; export PYTHONPATH=$PWD/crest/step/setups/stop_tau_h4:$PYTHONPATH SHIFT=0; python design/checks/757_diag1/case1.py RUNDIR OUT.jsonl K0 K1      (steps K0 <= k < K1)
Columns: tool = kernel_ext's own value (SVD of all columns); fast = diag1 from the sparse parts; + same = diag1.smin_rel of the non-zero columns of the tool's own matrix A_ (the wording of line 1); + tool_columns, tool_nonzero, tool_dropped_max (largest |entry| in the dropped columns of A_); + run = the value the run itself recorded (end of step)."""
import sys, os, json, time, numpy as np, scipy.sparse as sps
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import diag1
def fast(S, E, rows):
    """from S (constraint rows C, mass M) and the ties E: the tool's own choice of the dropped column per phase"""
    Es = sps.csc_array(E); m = np.asarray(Es.multiply(sps.csr_array(S.M) @ Es).sum(0)).ravel(); drop = []
    for ph in "LH": i = [v for q, v in S.ext_rows[ph][0].items() if q[0] != "const"]; drop.append(i[int(np.argmax(m[i]))])
    A, n, nz = diag1.scaled_rows(rows, Es, S.M, drop); return diag1.smin_rel(A), n, nz, A.shape[0]
def reduced(A): nz = (A != 0).any(0); return diag1.smin_rel(A[:, nz]), int(nz.sum()), float(np.abs(A[:, ~nz]).max(initial=0.0))
class Tap:
    """hands on the tool's scaled matrix A_ (the argument of its only np.linalg.svd call inside kernel_ext)"""
    def __init__(s): s.f = np.linalg.svd; s.A = None
    def __call__(s, A, **k): s.A = A; return s.f(A, **k)
if __name__ == "__main__":
    RUN, OUT, K0, K1 = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4]); L = [json.loads(l) for l in open(RUN + "/log")]; h = L[0]["head"]; N = int(os.environ["N"])
    assert (h["N"], h["r"], h["shift"], h["CASE"], h["R"]) == (N, 100., 0., "tgs", .26) and N in (24, 36, 48) and "lines" in L[2], "not one of the runs named in LINES.md"
    rec = {l["rec"]["k"]: l["rec"].get("smin") for l in L if "rec" in l}; rec[0] = h["smin0"]; del L
    import fastA, r3t as T; space, R = T._space, T.T3.R; f = open(OUT, "a"); tic = time.perf_counter; assert T.D.N == N and T.D.r == 100.
    for k in range(K0, K1):
        for nm, ck in (("s", "c1"), ("st", "cm")):
            if nm == "st" and k == 0: continue
            q = np.load(f"{RUN}/{nm}_{k:03d}.npz"); tap = np.linalg.svd = Tap(); t = tic()
            try: P = space(q[ck])
            finally: np.linalg.svd = tap.f
            t1 = tic() - t; S = P["S"]; assert S.ndof == len(q["y1" if nm == "s" else "ym"]); t = tic(); v, n, nz, m = fast(S, S.E, R.rows_for_kernel(S.C, T.D.NC)); t2 = tic() - t; w = P["k"]["smin_rel"]; v2, nz2, d0 = reduced(tap.A)
            print(json.dumps(dict(N=N, at=nm, k=k, tool=w, fast=v, diff=abs(v - w), same=v2, diff_same=abs(v2 - w), columns=n, nonzero=nz, rows=m, tool_columns=tap.A.shape[1], tool_nonzero=nz2, tool_dropped_max=d0, run=rec[k] if nm == "s" else None, space_s=round(t1, 2), fast_s=round(t2, 4))), file=f, flush=True); del P, S, tap
    print("written", N, K0, K1)
