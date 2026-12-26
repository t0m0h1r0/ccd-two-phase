"""The runs of set 2 of 145_energy_LINES.md (no outer force): the run script crest/step/setups/stop_tau_h4/ts.py as it is, with one replacement: the load of the exact solution (body force in the drop AND the load on the interface) is taken off (T3.FORCE = None). The scheme scripts are not edited; the surface tension inside the scheme stays.
145_energy_run.py OUT [--trial K [--keep-force]] : --trial K makes only the first K steps and writes done = false (the reader refuses such a record); --keep-force (trial only) leaves the load, to compare with an existing run.
Nothing measured goes to the terminal. The columns against the exact solution (e_*, st_L, st_H, st_K, ...) are still written and mean nothing here. Environment: crest/step/env.sh theoremA N, RHO = 1e2 or 1e3, SHIFT = 0 (145_energy_run.md)."""
import hashlib, os, sys
HERE = os.path.dirname(os.path.abspath(__file__)); TS = os.path.join(HERE, "..", "..", "crest", "step", "setups", "stop_tau_h4", "ts.py")
TS_SHA = "7ae70b1543da876375cdb20cfedab1a6653b3315c18b7c2a9c36a3184ec74b5b"      # the script of the 12 runs r1_*, r1000_*, s*
def source(trial=0, keep=False):
    raw = open(TS, "rb").read(); assert hashlib.sha256(raw).hexdigest() == TS_SHA, "ts.py is not the script of the runs"; s = raw.decode()
    def rep(a, b):
        nonlocal s; assert s.count(a) == 1, (a, s.count(a)); s = s.replace(a, b)
    if not keep: rep("D.setup(); TAU = D.TAU;", "D.setup(); T3.FORCE = None; TAU = D.TAU;")
    rep("shift=SH, T=TE,", f"shift=SH, force={'exact' if keep else 'none'!r}, driver={hashlib.sha256(open(__file__, 'rb').read()).hexdigest()!r}, T=TE,")
    if trial: rep("for k in range(M):", f"for k in range({trial}):"); rep("w(dict(done=not BAD,", f"w(dict(done=False, trial={trial},")
    return s
if __name__ == "__main__":
    a = sys.argv[1:]; trial = int(a[a.index("--trial") + 1]) if "--trial" in a else 0; keep = "--keep-force" in a
    if not a or a[0].startswith("--") or (keep and not trial) or ("--trial" in a and trial < 1): sys.exit(__doc__)
    if float(os.environ["RHO"]) not in (100., 1000.) or os.environ["N"] not in ("24", "36") or float(os.environ.get("SHIFT", 0)): sys.exit("not a run of set 2: density ratio 100 or 1000, N = 24 or 36, no shift")
    path = os.path.abspath(TS); sys.argv = [path, a[0]]; exec(compile(source(trial, keep), path, "exec"), {"__name__": "__main__", "__file__": path})
