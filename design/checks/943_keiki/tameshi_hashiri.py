"""計器と門の写しの、つながりの試し：試しだけの設定（tameshi_kankyo.py。格子 16・2 歩・半径 .3・密度比 10）の自作の小さい走り。基の問題でも、ほかの走りの状態でもない。
試しの走りの台本は、ts.py の設定の字だけを出力の場所で替えて作る（1 所ずつ在る事を確かめる）。  tameshi_hashiri.py 名
  ①計器の有無で、状態と記録がビットで同じ（kurabe.py）。1 ビット替えた偽物は外れる ②計器の行が 1 歩に 1 つ在り、全部の数が有限 ③計器の full.run と、元の門が別に出す omega が合う ④門の写しの元の欄が、元の門とビットで同じ ⑤試しの状態 ym の外の節点にわざと z を入れると、_a の欄は 1 ビットも動かず、走りの場の欄は動く ⑥足し算だけでない写しは流れない"""
import json, os, resource, shutil, subprocess, sys, time
sys.dont_write_bytecode = True; HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); import hitotsu; hitotsu.fix(); import numpy as np, tameshi_kankyo as K, terashi, kurabe
def inject(src, dst, size):
    """dst の st_001 の ym の、外の節点だけに、大きさ size の z を足す"""
    import run_keiki, fastA, r3t as T, stop, hat; T.D.setup(); q = dict(np.load(f"{src}/st_001.npz")); S = T.RM.space(q["cm"])["S"]; o = np.ones(S.ndof, bool); o[hat.kept(S)] = False; d = np.where(o, np.random.default_rng(9432).standard_normal(S.ndof), 0.); q["ym"] = q["ym"] + d*size/np.linalg.norm(d); np.savez(f"{dst}/st_001.npz", **q); print(json.dumps(hat.z(S, q["ym"])))
if sys.argv[1] == "--inject": inject(sys.argv[2], sys.argv[3], float(sys.argv[4])); sys.exit()
name = sys.argv[1]; W = os.path.join(HERE, "_out", name); os.makedirs(W + "/src"); T0 = time.time(); O = {}; BAD = []
def say(k, ok, **v): O[k] = dict(ok=bool(ok), **v); ok or BAD.append(k)
def py(*a): return subprocess.run([sys.executable, "-B", "-I", *a], cwd=W, env=K.environ(), capture_output=True, text=True, preexec_fn=lambda: resource.setrlimit(resource.RLIMIT_AS, (4*2**30,)*2))
def must(p):
    if p.returncode: raise SystemExit(p.stderr[-3000:])
    return p
s = terashi.read(os.path.join(terashi.STOP, "ts.py"))
for a, b in (("R = .26; TE = .075; M = {24: 24, 36: 54, 48: 96, 60: 150}[N]; CTR = np.array([.5473, .5119]) + SH/N", "R = .3; TE = .02; M = D.M; CTR = np.array([.52, .49]) + SH/N"), ("T3.NTH == 64*NC and T3.NGQ == 12 and D.r == float(os.environ['RHO']) in (1., 100., 1000.)", "D.r == 10."), (" and abs(TAU*N*N - 1.8) < 1e-12", "")): assert s.count(a) == 1, a; s = s.replace(a, b)
open(W + "/src/ts.py", "w").write(s); shutil.copy(os.path.join(terashi.STOP, "ts_gate.py"), W + "/src/ts_gate.py"); rk, rg = os.path.join(HERE, "run_keiki.py"), os.path.join(HERE, "run_gate.py")
t = time.time(); must(py(rk, "--tameshi", "--ts", "src/ts.py", "--nashi", "nashi")); t1 = time.time(); must(py(rk, "--tameshi", "--ts", "src/ts.py", "ari")); t2 = time.time(); n, m, bad = kurabe.bits(W + "/nashi", W + "/ari"); say("same_bits_with_and_without", not bad and n == 12 and m == 6, arrays=n, log_lines=m, different=bad, secs=[t1 - t, t2 - t1])
shutil.copytree(W + "/ari", W + "/bit"); q = dict(np.load(W + "/bit/s_002.npz")); q["y1"][7] = np.nextafter(q["y1"][7], 9.); np.savez(W + "/bit/s_002.npz", **q); b1 = kurabe.bits(W + "/nashi", W + "/bit")[2]; shutil.copytree(W + "/ari", W + "/log1"); L = open(W + "/log1/log").read().splitlines(); r = json.loads(L[4]); r["rec"]["theta"]["L"][-1] *= 1 + 1e-15; L[4] = json.dumps(r); open(W + "/log1/log", "w").write("\n".join(L) + "\n"); b2 = kurabe.bits(W + "/nashi", W + "/log1")[2]; say("one_bit_is_seen", len(b1) == 1 and "y1" in b1[0] and len(b2) == 1 and "theta" in b2[0], seen=[b1, b2])
k = [json.loads(l) for l in open(W + "/ari/keiki.jsonl")]
def leaves(d): return [q for v in (d.values() if isinstance(d, dict) else d) for q in leaves(v)] if isinstance(d, (dict, list)) else [d]
log = [json.loads(l) for l in open(W + "/ari/log")]; th = [q["rec"]["theta"] for q in log if q.get("rec", {}).get("k", 0) > 0]; want = {"half", "full", "gamma", "theta_pts", "theta_curve", "eps", "eps_last", "j_stop", "it", "trial", "z_mid", "z_end", "varpi", "len", "secs", "k", "t", "ndof"}
say("lines_of_the_instrument", "head" in k[0] and [q["k"] for q in k[1:]] == [1, 2] and set(k[1]) == want | {"z_0", "ndof_0"} and set(k[2]) == want and all(np.isfinite(leaves(k[1:]))) and all(len(q["theta_pts"][p]) == len(q["theta_curve"][p]) == len(q["eps"][p]) == len(t_[p]) - 1 and q["j_stop"][p][1] == t_[p][-1] for q, t_ in zip(k[1:], th) for p in "LH"), bytes_per_step=len(json.dumps(k[2])), read_secs=[q["secs"] for q in k[1:]], steps=k[1:])
for d in ("g_moto", "g_a", "g_z"): shutil.copytree(W + "/ari", f"{W}/{d}")
z = json.loads(must(py(os.path.abspath(__file__), "--inject", "ari", "g_z", "1e-7")).stdout); t = time.time()
code = f"import sys; sys.path[:0] = {[terashi.STEP, terashi.STOP]!r}; sys.argv = ['ts_gate.py', 'g_moto', '1']; f = 'src/ts_gate.py'; exec(compile(open(f).read(), f, 'exec'), dict(__name__='__main__', __file__=__import__('os').path.abspath(f)))"
must(py("-c", code)); t1 = time.time(); must(py(rg, "--tameshi", "--ts-dir", "src", "g_a", "1")); t2 = time.time(); must(py(rg, "--tameshi", "--ts-dir", "src", "g_z", "1")); g0, ga, gz = (json.loads(open(f"{W}/{d}/gate_1.jsonl").read()) for d in ("g_moto", "g_a", "g_z")); new = sorted({*ga} - {*g0}); e = lambda v: json.dumps(v)
say("gate_old_columns_same_bits", all(e(ga[q]) == e(g0[q]) for q in g0) and new == sorted(["eta_a", "m_a", "q_a", "kappa_a", "qend_a", "trial_eta", "trial_eta_a", "trial_qend", "trial_qend_a"]), old=len(g0), new=new, secs=[t1 - t, t2 - t1])
say("gate_z_injected", abs(z[0]/1e-7 - 1) < 1e-3 and all(e(gz[q]) == e(ga[q]) for q in ("eta_a", "m_a", "q_a")) and e(gz["kappa_a"][0]) == e(ga["kappa_a"][0]) and all(e(gz[q]) != e(ga[q]) for q in ("eta", "m", "q")) and gz["kappa"][0] > 100*ga["kappa"][0], z_read=z, without={q: ga[q] for q in ("eta", "eta_a", "m", "m_a", "q", "q_a", "kappa", "kappa_a", "qend", "qend_a")}, with_z={q: gz[q] for q in ("eta", "eta_a", "m", "m_a", "q", "q_a", "kappa", "kappa_a", "qend", "qend_a")}, trial={q: ga[q] for q in ga if q.startswith("trial")})
say("omega_of_the_gate", all(abs(k[1]["full"]["run"][p][0]/g0["omega"][j] - 1) < 1e-12 for j, p in enumerate("LH")), instrument=[k[1]["full"]["run"][p][0] for p in "LH"], gate=g0["omega"])
os.makedirs(W + "/fake"); [shutil.copy(os.path.join(HERE, f), W + "/fake/") for f in ("keiki.py", "utsushi.py", "hat.py", "terashi.py", "run_keiki.py", "run_gate.py", "ts_gate_a.py", "hitotsu.py")]
def swap(f, a, b): s = open(f).read(); assert s.count(a) == 1; open(f, "w").write(s.replace(a, b))
root = os.path.relpath(terashi.STEP, W + "/fake").split(os.sep); [swap(f"{W}/fake/{f}", 'os.path.join(HERE, "..", "..", "..", "crest", "step")', f"os.path.join(HERE, *{root!r})") for f in ("terashi.py", "run_keiki.py", "run_gate.py")]
swap(W + "/fake/utsushi.py", "if ch < 1e-15: break", "if ch < 1e-14: break"); swap(W + "/fake/ts_gate_a.py", "D.force(Pm, (k - .5)*TAU) - TAU/2*T3.SG*(Km.T @ qf)); rz = ", "D.force(Pm, (k - .4)*TAU) - TAU/2*T3.SG*(Km.T @ qf)); rz = "); p1, p2 = py("fake/run_keiki.py", "--tameshi", "--ts", "src/ts.py", "nise"), py("fake/run_gate.py", "--tameshi", "--ts-dir", "src", "g_a", "2")
say("changed_copies_do_not_start", p1.returncode and "the copy of one differs" in p1.stderr and not os.path.exists(W + "/nise") and p2.returncode and "differs from ts_gate.py" in p2.stderr and not os.path.exists(W + "/g_a/gate_2.jsonl"), said=[p.stderr.strip().splitlines()[-1][:160] for p in (p1, p2)])
O["failed"] = BAD; O["secs"] = time.time() - T0; O["children_peak_GB"] = resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss/2**20; print(json.dumps(O, indent=1)); sys.exit(int(bool(BAD)))
