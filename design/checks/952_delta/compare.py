"""#952: the block-wise split.py against the version before it (git blob at OLD), on the made-up smooth states of the tool row, grid 36. No state of a run.
LINE (fixed before the run): for every captured load vector v (delta, delta_i of the three groups, delta of the thin pieces, the sum of the three; main path at s = 4 and 8 and the four
one-group-only paths), the Euclidean norm over the components  ||v_new - v_old||_2 / ||v_old||_2 <= 1e-10 ; where ||v_old||_2 = 0, v_new must be 0 too. Any one over: NG.
Only ratios, pass/fail and counts are printed; the vectors are kept in the folder DIR only until diff removes them.
python -B -I compare.py dump old|new DIR NAME ;  python -B -I compare.py diff DIR NAME"""
import os, sys, types, shutil, tempfile, subprocess, resource
for _v in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"): os.environ[_v] = "1"          # before numpy (missing at the two dumps)
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__)); OLD = "3b4cb8d3"; LINE = 1e-10; N = 36


def module(which):
    path = os.path.join(HERE, "split.py")
    if which == "new": src = open(path, "rb").read()
    else: src = subprocess.run(["git", "-C", HERE, "cat-file", "blob", OLD + ":design/checks/952_delta/split.py"], check=True, capture_output=True).stdout
    m = types.ModuleType("split952_" + which); m.__file__ = path; exec(compile(src, which, "exec"), m.__dict__)
    return m


def dump(which, out):
    M = module(which); M.limit(); d = tempfile.mkdtemp(prefix="t952_"); got = {}; calls = [0]; real = M.measure
    def measure(t_of, Kz, total, parts, thin):
        n = calls[0]; calls[0] += 1
        for k, v in (("total", total), *parts.items(), ("thin", thin), ("sum", sum(parts[g] for g in M.G3))): got["c%d_%s" % (n, k)] = np.array(v)
        return real(t_of, Kz, total, parts, thin)
    M.measure = measure
    try:
        q, _ = M.load_quad(N, d, d); M.synthetic(q, N, d)
        M.grid(q, N, False, lambda rec: None, keep_test=True)
    finally:
        print("end: peak RSS %.2f GB" % (resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/2**20)); shutil.rmtree(d)
    os.makedirs(out, exist_ok=True); np.savez(os.path.join(out, which + ".npz"), **got); print("%s: %d vectors written" % (which, len(got)))


def diff(out):
    a, b = np.load(os.path.join(out, "old.npz")), np.load(os.path.join(out, "new.npz"))
    assert sorted(a.files) == sorted(b.files) and len(a.files) == 6*6, "the two runs did not give the same 36 vectors"
    worst, bits, bad = {}, 0, []
    for k in a.files:
        u, v = a[k], b[k]; n = float(np.linalg.norm(u)); e = float(np.linalg.norm(v - u))
        r = e/n if n else (0. if e == 0 else float("inf")); bits += int(u.shape == v.shape and u.tobytes() == v.tobytes())
        if not r <= LINE: bad.append(k)
        kind = k.split("_", 1)[1]; worst[kind] = max(worst.get(kind, 0.), r)
    shutil.rmtree(out)
    print("largest relative difference: " + " ".join("%s=%.1e" % kv for kv in worst.items()))
    print("vectors %d, same bits %d, over %g: %d %s" % (len(a.files), bits, LINE, len(bad), bad))
    print("COMPARE", "OK" if not bad else "NG")


if __name__ == "__main__":
    a = sys.argv[1:]
    if len(a) == 4 and a[0] == "dump" and a[1] in ("old", "new"): dump(a[1], os.path.realpath(a[2]))
    elif len(a) == 3 and a[0] == "diff": diff(os.path.realpath(a[1]))
    else: raise SystemExit(__doc__)
