"""#954 THE COUNT, both placements of one grid per process. Refuses to start until V's lines are in lines.json (see lines.example.json).
count.py N NAME   ->  out/count_N_base.json, out/count_N_half.json"""
import os, sys, json, time, resource
HERE = os.path.dirname(os.path.abspath(__file__)); LINES = os.path.join(HERE, "lines.json")
if not os.path.exists(LINES): raise SystemExit("STOP(lines): lines.json is not there (V has not fixed the lines); nothing is computed")
L = json.load(open(LINES)); need = ("fixed_at", "M", "third", "amp_max", "residual_max", "rayleigh_rel_max", "asym_max", "light_fraction_min")
if set(need) - set(L) or any(L[k] is None for k in need): raise SystemExit(f"STOP(lines): lines.json lacks {sorted(k for k in need if L.get(k) is None)}")
sys.path.insert(0, HERE)
import prob, uniform

N = int(sys.argv[1]); os.makedirs(HERE + "/out", exist_ok=True); outs = {k: f"{HERE}/out/count_{N}_{k}.json" for k in prob.SHIFTS}
if any(os.path.exists(p) for p in outs.values()): raise SystemExit("STOP(once): this grid has been counted")
E = prob.load(N); np = E["np"]
nu = {p: prob.MU_WANT[p]/prob.RHO_WANT[p] for p in "LH"}; uni, mode = uniform.symbol(E, N, nu["L"]); cont = nu["L"]*2*np.pi**2*N**2

def one(place, shift):
    t0 = time.time(); ctr = prob.centre(N, shift); c0 = prob.circle(E, ctr); m = prob.mats(E, c0); r = prob.eig(E, m["A"], m["M"], m["Z"], m["ML"])
    lam, frac = r["lam"], r["frac"]; light = np.nonzero(frac >= L["light_fraction_min"])[0]
    o = dict(note="matrices of the START configuration c0 and its points; one step of the run uses c_m = c0 + tau/2 K* y0 and half-step carried points (r3r_d.step), so this is not the step's matrix itself",
             place=place, shift_in_h=shift, centre=ctr, N=N, Nc=E["NC"], lines=L, threads=E["threads"], ndof=int(m["S"].ndof), nz=r["nz"], asym=r["asym"], uniform_discrete=uni, uniform_mode_over_pi=mode, uniform_continuum=cont)
    for key, j in (("all", len(lam) - 1), ("light", int(light[-1]))):
        a = float(lam[j]); chk = r["check"](j); w = prob.where(E, m, r["V"][:, j])
        good = chk["residual"] <= L["residual_max"] and chk["rayleigh_longdouble_rel"] <= L["rayleigh_rel_max"] and r["asym"] <= L["asym_max"]
        v = prob.amp(a, L["M"], L["M"]*L["third"]//3)
        o[key] = dict(lam=a, light_fraction=float(frac[j]), over_uniform_discrete=a/uni, over_uniform_continuum=a/cont, check=chk, weight=w, table=prob.table(a),
                      verdict=dict(value=v, word=("読めない" if not good else "残らない" if v <= L["amp_max"] else "残る")))
    o["same_vector"] = bool(len(lam) - 1 == light[-1])
    o["top10"] = [dict(lam=float(lam[j]), light_fraction=float(frac[j])) for j in range(len(lam) - 1, len(lam) - 11, -1)]
    o["phase_bound_before_constraint"] = {p: prob.phase_bound(E, m, p) for p in "LH"}
    o.update(secs=time.time() - t0, peak_GB=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/2**20)
    json.dump(o, open(outs[place], "w"), indent=1, ensure_ascii=False); print("written", N, place, "secs %.0f GB %.2f" % (o["secs"], o["peak_GB"]), flush=True)

for place, shift in prob.SHIFTS.items(): one(place, shift)
