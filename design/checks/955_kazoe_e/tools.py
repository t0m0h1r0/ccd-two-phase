"""Tool rows of #955. Only non-ticket grids (18, 21) and circle (.5, .5) radius .3. No ticket c or D.
tools.py NAME -> out/tool_rows.json. The thresholds here are the builder's proposals; V fixes the lines of the count."""
import os, sys, json, time, subprocess, shutil, math
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import kcore, prob, words
NAME = sys.argv[-1]; ROWS = []; t0 = time.time(); OUTD = HERE + "/out"; os.makedirs(OUTD, exist_ok=True)
def row(name, ok, **kw):
    ROWS.append(dict(name=name, ok=bool(ok), **kw)); print("OK" if ok else "NG", name, json.dumps(kw, ensure_ascii=False), flush=True)
    json.dump(ROWS, open(OUTD + "/tool_rows.json", "w"), indent=1, ensure_ascii=False)
LINES = dict(zero_rel=1e-8, orth_max=1e-10, inspace_max=1e-8, eig954_rel=1e-9)
N, CTR, RAD = 18, [.5, .5], .3
E = kcore.load(N, RAD); np = E["np"]; import core
kcore.place(E, CTR); c0 = prob.circle(E, CTR, RAD); K = E["K"]; m = kcore.build(E, c0); lam = m["lam"]; use = kcore.nonzero(E, lam, LINES["zero_rel"])
# 1. eigenvalues against #954's own function
ref = core.analyse(E, c0, False, json.load(open(kcore.B954 + "/lines.json")))["values"]
gap = kcore.eig954(lam, ref); row("eigenvalues agree with #954 core.analyse (lam_max, top ten)", gap <= LINES["eig954_rel"], rel=gap)
bad = dict(ref, lam_all=ref["lam_all"]*1.001); row("failing example: a changed reference eigenvalue is seen", kcore.eig954(lam, bad) > LINES["eig954_rel"])
row("two zero modes; phi orthonormal in the mass", int((~use).sum()) == 2 and float(np.abs(m["Y"][:, -40:].T @ m["M"] @ m["Y"][:, -40:] - np.eye(40)).max()) <= 1e-10, zeros=int((~use).sum()))
# 2. known answers
v = kcore.inspace_row(E, m, use); row("u in the space: c = 0", v <= LINES["inspace_max"], max_c_over_a=v)
a = np.ones(m["nz"]); c = kcore.coef(E, lam, use, a, lam*a*1.01, 0*a); row("failing example: F off by 1% gives c != 0", float(np.abs(c[use]).max()) > 1e-3)
y0, orth = kcore.start_velocity(E, m); row("<phi_i, Pu - u> = 0 in the inner product of the start projection", orth <= LINES["orth_max"], rel=orth)
tg = kcore.values(E, m, "step", lambda x, y: K.uref(x, y, 0.0)); g = kcore.pair(m, "step", tg); o = float(np.abs(g - m["Y"].T @ (m["M"] @ y0)).max()/np.abs(g).max())
Ms = m["q"]["start"].gram(m["B"]["start"]).toarray(); md = float(np.abs(Ms - m["M"]).max()/np.abs(m["M"]).max())
row("record: the same with the step points; mass of start points against step points", True, orth_step=o, mass_rel=md)
# 3. exact derivatives against differences along the path of a point (path: rotation by the integral of q, carried by U)
rng = np.random.default_rng(1); r = rng.uniform(.02, .44, 400); th = rng.uniform(0, 2*np.pi, 400); a0, b0 = r*np.cos(th), r*np.sin(th); q0 = np.where(r <= K.R, K.g("L", r*r)[0], K.g("H", r*r)[0])
def path(t):
    ang = q0*(1 - np.exp(-K.LAM*t))/K.LAM; return K.X0[0] + K.UV[0]*t + a0*np.cos(ang) - b0*np.sin(ang), K.X0[1] + K.UV[1]*t + a0*np.sin(ang) + b0*np.cos(ang)
U = lambda t: np.array(K.uref(*path(t), t)); h = 1e-4; d1 = (U(h) - U(-h))/(2*h); d2 = (U(h) - 2*U(0) + U(-h))/h**2
e1 = np.array(kcore.acc(E, *path(0), 0.0)); e2 = np.array(kcore.acc2(E, *path(0), 0.0)); s1, s2 = float(np.abs(d1 - e1).max()/np.abs(e1).max()), float(np.abs(d2 - e2).max()/np.abs(e2).max())
row("u' and u'' agree with differences along the point", s1 <= 1e-6 and s2 <= 1e-5, rel1=s1, rel2=s2)
dp = np.array((np.array(path(h)) - np.array(path(-h)))/(2*h)); s0 = float(np.abs(dp - U(0)).max()); row("the path is a path of u", s0 <= 1e-6, abs=s0)
# 4. right hand side
S = m["S"]; F = K.force(m["P"], 0.0); direct = np.zeros(S.ndof)
for ph in "LH":
    x, y, w = S.pts[ph][:3]; B = E["G"].bmat(S, ph, x, y)[0]; direct += B.T @ (np.tile(w, 2)*np.concatenate(K.body(ph, x, y, 0.0)))
Z = m["Z"]; s = float(np.abs(Z.T @ (F - direct)).max()/np.abs(Z.T @ F).max()); row("body force: kink.force equals the same integral through bmat (on Z)", s <= 1e-12, rel=s)
RM, cvec, cfrom = E["RM"], E["cvec"], E["cfrom"]; P = m["P"]; gl = RM.gbar(c0, c0); nm = RM.gradA(c0); ref_s = -E["SG"]*(P["Kst"].T @ (gl - nm*(P["d"] @ gl)/(nm @ P["d"])))
Fs = kcore.sigma_load(E, P); s = float(np.abs(Fs - ref_s).max()/np.abs(ref_s).max()); row("surface tension: equals -sigma K*^T of r2move.gbar(c0, c0), projected", s <= 1e-12, rel=s)
big = float(np.abs(E["SG"]*(P["Kst"].T @ gl)).max()); row("record: surface tension left after the area direction is removed, over the same before removing it", True, ours=float(np.abs(Fs).max()/big), ref=float(np.abs(ref_s).max()/big), difference=float(np.abs(Fs - ref_s).max()/big), over_body=float(np.abs(Z.T @ Fs).max()/np.abs(Z.T @ F).max()))
w_ = np.random.default_rng(2).standard_normal(2*len(c0)); h = 1e-6; fd = (RM.Wlen(cfrom(cvec(c0) + h*w_)) - RM.Wlen(cfrom(cvec(c0) - h*w_)))/(2*h); s = float(abs(gl @ w_/fd - 1)); row("gbar(c0, c0) is the derivative of the length", s <= 1e-6, rel=s)
# 5. D(t): against the plain recursion, both halves of tau, the add, the choice of modes
lm = np.array([0.0, 10.0, 1e3, 1e5]); c = np.array([0.0, 1.0, -2.0, 3.0]); b2 = np.array([0.0, 5.0, 7.0, 11.0]); worst = 0.0
for added in (False, True):
    for M0 in kcore.BASES:
        for j in (1, 2, 3):
            vals = []
            for M in (M0, 2*M0):
                tau = words.TE/M; y = c + (tau*tau/8)*b2 if added else c.copy()
                for _ in range(M*j//3): y = y*(1 - lm*tau/2)/(1 + lm*tau/2)
                vals.append(y)
            worst = max(worst, float(np.abs(kcore.predict(E, lm, c, b2, added, M0, j) - (vals[0] - vals[1])).max()))
row("D(t) equals the recursion (9 columns, with and without the add)", worst <= 1e-12, abs=worst)
del m, Ms
# 6. the launcher
p = subprocess.run([sys.executable, "-B", "-I", HERE + "/run.py", NAME], capture_output=True, text=True, timeout=60)
row("without the fix of V the count stops before anything", p.returncode != 0 and "STOP(not fixed)" in p.stderr and not os.path.exists(OUTD + "/count"), msg=p.stderr.strip()[-200:])
def launch(tag, **kw):
    cfg = dict(dict(main=18, ctr=CTR, radius=RAD, out=f"{OUTD}/tool/{tag}", budget=150, lines=LINES), **kw); shutil.rmtree(cfg["out"], ignore_errors=True)
    p = subprocess.run([sys.executable, "-B", "-I", HERE + "/run.py", "--tool", json.dumps(cfg), NAME], capture_output=True, text=True, timeout=200)
    f = cfg["out"] + "/summary.json"; return p, (json.load(open(f)) if os.path.exists(f) else {}), cfg
p, s, cfg = launch("end", main=21)
J = lambda n: json.load(open(f"{cfg['out']}/{n}.json")) if os.path.exists(f"{cfg['out']}/{n}.json") else None
c, a, b = J("check"), J("21_base"), J("21_half")
row("end to end (N=21): check passes, both placements counted", p.returncode == 0 and c and c["all_ok"] and s.get("whole") == "counted", check=c and c["ok"], placements=s.get("placements"), tail="" if p.returncode == 0 else p.stderr[-600:])
for tag, o in (("base", a), ("half", b)):
    if not o or o["values"] is None: row(f"N=21 {tag}: gates", False, gates=o and o["gates"]); continue
    V = o["values"]; full = V["quad"]["start"]["D"]["all"]["plain"]
    nums = [x for q in V["quad"].values() for p_ in q["D"].values() for k in p_.values() for d in k.values() for t in d.values() for x in t.values()]
    row(f"N=21 {tag}: gates hold; all columns written and finite", all(o["ok"].values()) and len(nums) == 2*2*2*9*2 and all(math.isfinite(x) for x in nums), gates=o["gates"], info=o["info"], n_hard=V["n_hard"], secs=o["secs"], rss_GB=o["peak_rss_GB"], virtual_GB=o["peak_virtual_GB"])
p2 = subprocess.run([sys.executable, "-B", "-I", HERE + "/run.py", "--tool", json.dumps(cfg), NAME], capture_output=True, text=True, timeout=60)
row("second start on the same output stops", p2.returncode != 0 and "STOP(once)" in p2.stderr)
p, s, cfg = launch("f_gate", lines=dict(LINES, inspace_max=-1.0)); o = J("18_base")
row("failing example: a gate off -> INVALID and no values written", s.get("whole") == "INVALID" and o is not None and o["values"] is None, placements=s.get("placements"))
row("time of the tool rows", True, secs=time.time() - t0)
bad = [r["name"] for r in ROWS if not r["ok"]]; print("NG rows:", len(bad), bad); sys.exit(1 if bad else 0)
