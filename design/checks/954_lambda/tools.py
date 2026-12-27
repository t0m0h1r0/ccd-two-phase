"""Tool rows (known answers, passing and failing examples). No eigenvalue of the ticket grids / configuration is computed.
tools.py NAME  ->  out/tools.json ; exit 0 only if every row is as expected."""
import os, sys, json, time, hashlib, subprocess, resource
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import prob, uniform                                           # prob pins the threads before numpy

t0 = time.time(); ROWS = []
def row(name, ok, **kw): ROWS.append(dict(name=name, ok=bool(ok), **kw)); print(("OK " if ok else "NG ") + name, json.dumps(kw, default=float, ensure_ascii=False), flush=True)
N0 = 30; E = prob.load(N0); np = E["np"]                        # N of the process = 30 (not a ticket grid): interface rows below
row("threads: pinned to 1", E["threads"]["tasks"] == 1, **E["threads"])
row("settings: module defaults replaced by the run's values", E["after"] == dict(MU=prob.MU_WANT, rho=prob.RHO_WANT, R0=prob.RADIUS) or all(abs(E["after"][k][p]/w[p] - 1) < 1e-14 for k, w in (("MU", prob.MU_WANT), ("rho", prob.RHO_WANT)) for p in w), before=E["before"], after=E["after"])
ck = prob.circle(E); p1 = abs(ck - complex(*prob.CTR)); row("start curve: radius .26 set before make_c", p1.max() - p1.min() < 1e-14 and .26 <= p1.min() < .262, control_point_radius=float(p1.mean()))
for mode, word in (("early", "loaded before the thread pin"), ("two", "STOP(threads): blas")):
    p = subprocess.run([sys.executable, "-B", "-I", HERE + "/neg.py", mode, sys.argv[-1]], capture_output=True, text=True)
    row(f"threads (failing example {mode}): stops", p.returncode != 0 and word in p.stderr and "NOT STOPPED" not in p.stdout, said=p.stderr.strip()[-160:])
p = subprocess.run([sys.executable, "-B", "-I", HERE + "/count.py", "24", sys.argv[-1]], capture_output=True, text=True)
if not os.path.exists(HERE + "/lines.json"): row("count.py without lines.json: stops", p.returncode != 0 and "STOP(lines)" in p.stderr, said=p.stderr.strip()[-120:])

step = prob.STEP; man = json.load(open(step + "/MANIFEST.json"))
used = sorted({os.path.relpath(m.__file__, step) for m in sys.modules.values() if (getattr(m, "__file__", None) or "").startswith(step + os.sep)} | {"a14.py"})
copy = lambda f: man[f]["sha256_copy"] if f in man else None
sha = {f: hashlib.sha256(open(f"{step}/{f}", "rb").read()).hexdigest() for f in used}
row("scripts loaded = copies listed in crest/step/MANIFEST.json", all(sha[f] == copy(f) for f in used), files={f: sha[f][:16] for f in used})

# 1. no interface, uniform grid
nu = {p: prob.MU_WANT[p]/prob.RHO_WANT[p] for p in "LH"}
for N, ph in ((12, "L"), (20, "L"), (20, "H"), (30, "L")):
    m = uniform.matrices(E, N, ph); r = prob.eig(E, m["A"], m["M"], m["Z"]); a = float(r["lam"][-1]); s, mode = uniform.symbol(E, N, nu[ph]); cont = nu[ph]*2*np.pi**2*N**2
    chk = r["check"](r["nz"] - 1)
    row(f"uniform N={N} {ph}: matrices = 1-D Fourier formula", abs(a/s - 1) < 1e-10, lam=a, formula=s, rel=a/s - 1, **chk)
    row(f"uniform N={N} {ph}: against nu 2 pi^2/h^2", abs(a/cont - 1) < 1e-2, nu=nu[ph], lam_over_continuum=a/cont, mode_over_pi=mode)
    if (N, ph) == (20, "L"):
        b = float(prob.eig(E, m["A"], m["Munweighted"], m["Z"])["lam"][-1])
        row("failing example: mass without density (Space.M) misses nu 2 pi^2/h^2", abs(b/cont - 1) > .5, lam_over_continuum=b/cont)
        row("failing example: viscosity of the other phase misses", abs(a/(nu["H"]*2*np.pi**2*N**2) - 1) > .5, lam_over_wrong=a/(nu["H"]*2*np.pi**2*N**2))
row("formula at N=12..60: discrete / continuum", True, ratio={str(N): uniform.symbol(E, N, 1.0)[0]/(2*np.pi**2*N**2) for N in (12, 24, 36, 48, 60)})   # formula only: no interface

# 2. amplification
row("R(z): 0 at z=2; z=7.1 -> .5605", prob.amp(2/(prob.TE/48), 48, 1) < 1e-15 and abs(prob.amp(7.1/(prob.TE/48), 48, 1) - 2.55/4.55) < 1e-12, at_7_1_pow16=(2.55/4.55)**16)

# 3. with an interface: a circle that is NOT the ticket one (centre .5,.5, radius .3), N=30
def clock(): return time.process_time()
t = clock(); c = prob.circle(E, (.5, .5), .3); m = prob.mats(E, c); t_build = clock() - t
t = clock(); r = prob.eig(E, m["A"], m["M"], m["Z"], m["ML"]); t_eig = clock() - t
a = float(r["lam"][-1]); j = r["nz"] - 1
row("interface: eigen pair accuracy", r["check"](j)["residual"] < 1e-9 and r["check"](j)["rayleigh_longdouble_rel"] < 1e-10, **r["check"](j), asym=r["asym"], nz=r["nz"], ndof=int(m["S"].ndof))
w = prob.where(E, m, r["V"][:, j])
row("interface: weight classes add up to y^T M y", abs(w["total_over_yMy"] - 1) < 1e-10 and abs(sum(v for k, v in w.items() if k[-2:] in ("_L", "_H")) - 1) < 1e-12, **w)
yc = np.zeros(m["S"].ndof); o = m["S"].off["H"] + len(m["S"].nodes["H"]); yc[o] = 1.0      # uniform flow in H only
fH = float(yc @ (m["ML"] @ yc))/float(yc @ (m["M"] @ yc))
row("interface: light fraction of an H-only field is 0, fractions in [0,1]", fH == 0 and r["frac"].min() > -1e-10 and r["frac"].max() < 1 + 1e-10, H_only=fH, min=float(r["frac"].min()), max=float(r["frac"].max()))
bL, bH = prob.phase_bound(E, m, "L"), prob.phase_bound(E, m, "H")
row("interface: top <= max of the phase tops before the jump constraint", a <= max(bL, bH)*(1 + 1e-10), top=a, bound_L=bL, bound_H=bH)
mu2 = float(prob.eig(E, 2*m["A"], m["M"], m["Z"])["lam"][-1]); rho = dict(E["G"].rho)
E["G"].rho.update({p: 2*v for p, v in rho.items()}); M2 = m["q"].gram(m["B"]).toarray(); E["G"].rho.update(rho)
r2 = float(prob.eig(E, m["A"], M2, m["Z"])["lam"][-1])
row("interface: A x2 -> lambda x2; densities x2 -> lambda /2", abs(mu2/a - 2) < 1e-10 and abs(r2/a - .5) < 1e-10, mu=mu2/a, rho=r2/a)
E["R"].Space.PAD = 0                                              # with PAD=1 some columns have no point: the untied form needs PAD=0
S0 = E["R"].Space(c, E["N"], E["RM"].MU, ngc=16); E["R"].Space.PAD = 1
try:
    Zfree, _ = S0.kernel("k1"); q0 = m["q"]; M0 = q0.gram({p: E["G"].bmat(S0, p, *q0.p[p][:2])[0] for p in q0.p}).toarray()
    b = float(prob.eig(E, S0.A, M0, Zfree)["lam"][-1])
    row("failing example: without the ties a larger top appears", b > 1.5*a, without_ties_over_scheme=b/a)
except np.linalg.LinAlgError as ex:
    row("failing example: without the ties (could not be solved)", False, error=str(ex))

peak = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/2**20
row("size and time (non-ticket circle, N=30)", True, build_s=t_build, eig_s=t_eig, ndof=int(m["S"].ndof), nz=r["nz"], peak_GB_process=peak, secs_all=time.time() - t0)
os.makedirs(HERE + "/out", exist_ok=True); json.dump(ROWS, open(HERE + "/out/tools.json", "w"), indent=1, default=float, ensure_ascii=False)
bad = [r_["name"] for r_ in ROWS if not r_["ok"]]; print("NG rows:", bad); sys.exit(1 if bad else 0)
