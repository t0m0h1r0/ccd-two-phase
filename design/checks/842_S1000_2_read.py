"""842_S1000_2_read.py SUMDIR RUNDIR : reads S (all momentum, density ratio 1000) by the fixed table LINES_S.md (ef97d456).
Own script, written from the table text only. Reads records only, runs nothing heavy. See 842_S1000_2.md section 1 for the fixed choices."""
import sys, os, json, math, glob
SUM, RUN = sys.argv[1], sys.argv[2]
GR = {24: (24, [8, 16, 24]), 36: (54, [18, 36, 54]), 48: (96, [32, 64, 96]), 60: (150, [50, 100, 150])}
PAIRS = [(24, 36), (36, 48), (48, 60)]
out = {}


def rd(f):
    return [json.loads(l) for l in open(f)]


res = {}
for N, (M, ks) in GR.items():
    recs = []
    for f in sorted(glob.glob(os.path.join(SUM, "r1000_%d_*.jsonl" % N)), key=lambda s: int(s.rsplit("_", 1)[1].split(".")[0])):
        recs += rd(f)
    rd_ = {r["k"]: r for r in recs}
    log = rd(os.path.join(RUN, "r1000_%d" % N, "log"))
    head = log[0]["head"]
    lines = [x for x in log if "lines" in x][0]
    rec = {x["rec"]["k"]: x["rec"] for x in log if "rec" in x and x["rec"]["k"] >= 1}
    done = [x for x in log if "done" in x]
    gate = {g["k"]: g for g in rd(os.path.join(RUN, "r1000_%d" % N, "gate.jsonl"))}
    res[N] = dict(M=M, ks=ks, S=rd_, head=head, lines=lines, rec=rec, done=done, gate=gate)

# ---- 2. settings, gate, tool rows
R = {}
for N, d in res.items():
    M = d["M"]; h = d["head"]; S = d["S"]
    g = dict(steps_sum=len(S), k_ok=sorted(S) == list(range(1, M + 1)), steps_run=len(d["rec"]), run_k_ok=sorted(d["rec"]) == list(range(1, M + 1)),
             gate_k_ok=sorted(d["gate"]) == list(range(1, M + 1)), done=bool(d["done"] and d["done"][-1].get("done")),
             r=h["r"], mmu=h["mmu"], shift=h["shift"], T=h["T"], tauM=h["tau"] * h["M"], M_head=h["M"], N_head=h["N"], CQ=d["lines"]["CQ"], lines=d["lines"]["lines"], theta=h["theta"], case=h["CASE"])
    over = [k for k, r in d["rec"].items() if any(r["stop"][key] > d["lines"]["lines"][key] for key in d["lines"]["lines"])]
    g["stop_over_steps"] = over; g["bad_w_steps"] = [k for k, r in d["rec"].items() if r["bad_w"]]
    g["gate_gapmax_max"] = max(max(x["gapmax"]) for x in d["gate"].values())
    g["gate_gapmax_gt1"] = [k for k, x in d["gate"].items() if max(x["gapmax"]) > 1]
    mass = [S[k]["massL"] + S[k]["massH"] for k in S]
    Mt = mass[0]; g["mass"] = Mt; g["mass_spread_rel"] = (max(mass) - min(mass)) / Mt
    g["row1_qend_max"] = max(S[k]["qend"] for k in S); g["row1_gap_max"] = max(max(S[k]["gap"]) for k in S)
    g["row2_ratio_max"] = max(S[k]["hand"][i] / (Mt * S[k]["umax"]) for k in S for i in (0, 1))
    R[N] = g
    d["Mt"] = Mt


def cum(d, k, key, ph=("L", "H")):
    """vector sum over steps 1..k and phases of record[key+phase][dir]"""
    return [math.fsum(d["S"][n][key + p][i] for n in range(1, k + 1) for p in ph) for i in (0, 1)]


T = {}
for N, d in res.items():
    Mt = d["Mt"]
    for j, k in enumerate(d["ks"]):
        Sv = cum(d, k, "S"); Rv = cum(d, k, "R")
        S = math.hypot(*Sv) / Mt
        f1 = math.hypot(*[math.fsum(d["S"][n]["R" + p][i] - d["S"][n]["S" + p][i] for n in range(1, k + 1) for p in "LH") for i in (0, 1)]) / Mt
        f2 = math.hypot(*[math.fsum(d["S"][n]["uni"][i] for n in range(1, k + 1)) for i in (0, 1)]) / Mt
        rhoL = d["S"][1]["massL"] / d["rec"][1]["mass_L"]; rhoH = d["S"][1]["massH"] / d["rec"][1]["mass_H"]
        Rr = d["head"]["R"]
        J = math.fsum((rhoL + rhoH) * d["S"][n]["umax"] * 2 * math.pi * Rr * max(d["rec"][n]["th_max"]) for n in range(1, k + 1)) / Mt
        J2 = math.fsum((rhoL + rhoH) * d["S"][n]["umax"] * 2 * math.pi * Rr * max(d["rec"][n]["e_n"].values()) for n in range(1, k + 1)) / Mt
        T[(N, j)] = dict(k=k, S=S, f1=f1, f2=f2, f=max(f1, f2), J=J, Jen=J2, Sdir=Sv, rhoL=rhoL, rhoH=rhoH)
slopes = []
for (a, b) in PAIRS:
    for j in range(3):
        sa, sb = T[(a, j)]["S"], T[(b, j)]["S"]
        slopes.append(dict(pair=(a, b), j=j, p=math.log(sa / sb) / math.log(b / a) if sa > 0 and sb > 0 else float("nan")))
print(json.dumps(dict(R=R, T={"%d_%d" % k: v for k, v in T.items()}, slopes=slopes), indent=1, default=str))
