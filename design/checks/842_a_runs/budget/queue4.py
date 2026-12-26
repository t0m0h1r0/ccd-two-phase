"""total momentum, density ratio 1000 (user's order #145 8096897196, item 2): the fixed script momS.py (1e25846531f22ccb) on r1000_24/36/48/60, all steps, in blocks. Starts when r1000_60 and its gate have ended and the last kink run has started. Values are not looked at: line counts and hashes only."""
import hashlib, importlib.util, json, os, sys, time
s = importlib.util.spec_from_file_location("q2", os.path.join(os.path.dirname(os.path.abspath(__file__)), "queue2.py")); q2 = importlib.util.module_from_spec(s); s.loader.exec_module(q2); A, say, pool, wait, B_ = q2.A, q2.say, q2.pool, q2.wait, q2.B_; m = A + "/moms"; R = A + "/cstop/runs"
assert hashlib.sha256(open(m + "/momS.py", "rb").read()).hexdigest().startswith("1e25846531f22ccb"); ex = os.path.exists; M = {24: 24, 36: 54, 48: 96, 60: 150}
wait(lambda: ex(R + "/r1000_60/gate.jsonl") and "started kk48_48f" in open(B_ + "/queue3.txt").read(), "r1000_60 with its gate, and the last kink run under way")
def blocks(N, n): w = -(-M[N]//n); return [(i, range(1 + i*w, min(M[N], (i + 1)*w) + 1)) for i in range(n)]
J = []
for N, n, h, g in ((60, 3, 3., 4.), (48, 2, 1.7, 2.5), (36, 1, 1., 2.), (24, 1, .2, 1.3)):
    for i, ks in blocks(N, n): f = f"{m}/out/r1000_{N}_{i}.jsonl"; J.append((os.path.basename(f), h, g, [m + "/run_m.sh", str(N), "1", m + "/momS.py", f"{R}/r1000_{N}", f, *map(str, ks)], f + ".log", dict(DR="1000", SHIFT="0")))
pool(J)
for N in M:
    L = [l for i, _ in blocks(N, {60: 3, 48: 2, 36: 1, 24: 1}[N]) for l in open(f"{m}/out/r1000_{N}_{i}.jsonl")]; k = [json.loads(l)["k"] for l in L]; ok = k == list(range(1, M[N] + 1)); f = f"{m}/r1000_{N}.jsonl"; open(f, "w").writelines(L); say(f"r1000_{N}: lines {len(L)} of {M[N]}, {'complete' if ok else 'NOT COMPLETE'}, sha256 {hashlib.sha256(open(f, 'rb').read()).hexdigest()[:12]}")
say("QUEUE 4 ENDED")
