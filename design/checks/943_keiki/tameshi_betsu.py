"""つながりの試しで始め外れた 2 項（計器の有無の比べ、門の状態に z を入れる）の、別の例での確かめ。例と線は、流す前にここに固定して commit した（1 度だけ流す。外れても直して流し直さない）。  tameshi_betsu.py 名
例：試しだけの設定（tameshi_kankyo.py）で、前と違う組＝3 歩・置き方 SHIFT .37（刻み .02/3。前は 2 歩・0・刻み .01）。基の問題でも、ほかの走りの状態でもない。
A  計器の有無の比べ。数は ts.py の書き出しの作りから先に数えた：
     配列 17 ＝ s_000〜s_003 の 4 個 × (c1, y1) 2 ＋ st_001〜st_003 の 3 個 × (cm, ym, t) 3
     記録 7 行 ＝ head・歩 0・lines・歩 1〜3・done。計器 4 行 ＝ head・歩 1〜3
   成る＝違う物が 0、かつ数が 17・7・4 ちょうど。外れる例＝計器つきの st_002 の ym の 1 つを 1 ビット替えた物で、違う物がちょうど 1 つ（st_002.npz: ym）。
B  門の歩 2 が終わりの係数として読む s_002 の y1 の、外の節点だけに z を入れる（前は歩 1 の中の ym）。
     入れる量 A ＝ 1000 × z0（z0＝入れる前の z のノルム。台本が読んで決める）
     線：|読み − A| ≤ z0 ＋ 2^-52·‖ŷ の外の節点‖。三角不等式で z0、残りは足し算の丸めの分。A に対する比で 1/1000 ＋ 丸め
   成る＝A を入れた読みが線の内。外れる例＝何も入れない読みと、A/2 を入れた読みは、同じ線の外。
   門：y1 は qend・trial_qend・kappa[1] にだけ入る（台本の読み）。成る＝その 3 つの走りの場の値は動き（ビットが違う。kappa[1] は 10 倍より大）、残りの全部の欄（_a の欄の全部と kappa[0] を含む）は 1 ビットも動かない。"""
import json, os, resource, shutil, subprocess, sys, time
sys.dont_write_bytecode = True; HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); import hitotsu; hitotsu.fix(); import numpy as np, tameshi_kankyo as K, terashi, kurabe
def inject():
    import run_keiki, fastA, r3t as T, stop, hat; T.D.setup(); q = dict(np.load("ari/s_002.npz")); y = q["y1"]; S = T.RM.space(q["c1"])["S"]; o = np.ones(S.ndof, bool); o[hat.kept(S)] = False
    d = np.where(o, np.random.default_rng(9433).standard_normal(S.ndof), 0.); d /= np.linalg.norm(d); z0 = hat.z(S, y); A = 1000*z0[0]; r = dict(z0=z0, A=A, line=z0[0] + 2.**-52*z0[1])
    for name, f in (("g_z", 1.), ("g_half", .5)): v = np.where(o, y + f*A*d, y); np.savez(f"{name}/s_002.npz", c1=q["c1"], y1=v); r[name] = hat.z(S, v)
    print(json.dumps(r))
if sys.argv[1] == "--inject": inject(); sys.exit()
W = os.path.join(HERE, "_out", sys.argv[1]); os.makedirs(W + "/src"); T0 = time.time(); O = {}; BAD = []
def say(k, ok, **v): O[k] = dict(ok=bool(ok), **v); ok or BAD.append(k)
def py(*a):
    p = subprocess.run([sys.executable, "-B", "-I", *a], cwd=W, env={**K.environ(), "M": "3", "SHIFT": ".37"}, capture_output=True, text=True, preexec_fn=lambda: resource.setrlimit(resource.RLIMIT_AS, (4*2**30,)*2))
    if p.returncode: raise SystemExit(p.stderr[-3000:])
    return p.stdout
s = terashi.read(os.path.join(terashi.STOP, "ts.py"))
for a, b in (("R = .26; TE = .075; M = {24: 24, 36: 54, 48: 96, 60: 150}[N]; CTR = np.array([.5473, .5119]) + SH/N", "R = .3; TE = .02; M = D.M; CTR = np.array([.52, .49]) + SH/N"), ("T3.NTH == 64*NC and T3.NGQ == 12 and D.r == float(os.environ['RHO']) in (1., 100., 1000.)", "D.r == 10."), (" and abs(TAU*N*N - 1.8) < 1e-12", "")): assert s.count(a) == 1, a; s = s.replace(a, b)
with open(W + "/src/ts.py", "w") as f: f.write(s)
rk, rg = os.path.join(HERE, "run_keiki.py"), os.path.join(HERE, "run_gate.py"); py(rk, "--tameshi", "--ts", "src/ts.py", "--nashi", "nashi"); py(rk, "--tameshi", "--ts", "src/ts.py", "ari")
n, m, bad = kurabe.bits(W + "/nashi", W + "/ari"); kl = len(open(W + "/ari/keiki.jsonl").read().splitlines())
shutil.copytree(W + "/ari", W + "/bit"); q = dict(np.load(W + "/bit/st_002.npz")); q["ym"][11] = np.nextafter(q["ym"][11], 9.); np.savez(W + "/bit/st_002.npz", **q); b1 = kurabe.bits(W + "/nashi", W + "/bit")[2]
say("A_same_bits_with_and_without", not bad and (n, m, kl) == (17, 7, 4), arrays=n, log_lines=m, instrument_lines=kl, different=bad); say("A_one_bit_is_seen", b1 == ["st_002.npz: ym"], seen=b1)
for d in ("g_a", "g_z", "g_half"): shutil.copytree(W + "/ari", f"{W}/{d}")
z = json.loads(py(os.path.abspath(__file__), "--inject")); off = lambda v: abs(v - z["A"]); say("B_reading", off(z["g_z"][0]) <= z["line"], put=z["A"], read=z["g_z"][0], off=off(z["g_z"][0]), line=z["line"], before=z["z0"]); say("B_wrong_amounts_are_outside", off(z["z0"][0]) > z["line"] and off(z["g_half"][0]) > z["line"], nothing_put=z["z0"][0], half_put=z["g_half"][0])
for d in ("g_a", "g_z"): py(rg, "--tameshi", "--ts-dir", "src", d, "2")
a, b = (json.loads(open(f"{W}/{d}/gate_2.jsonl").read()) for d in ("g_a", "g_z")); e = lambda v: json.dumps(v); own = {"qend", "trial_qend", "kappa"}; moved = sorted(k for k in a if e(a[k]) != e(b[k]))
say("B_gate", set(a) == set(b) and len(a) == 25 and set(moved) == own and e(a["kappa"][0]) == e(b["kappa"][0]) and b["kappa"][1] > 10*a["kappa"][1], columns=len(a), moved=moved, without={k: a[k] for k in ("qend", "qend_a", "kappa", "kappa_a")}, with_z={k: b[k] for k in ("qend", "qend_a", "kappa", "kappa_a")})
O["failed"] = BAD; O["secs"] = time.time() - T0; print(json.dumps(O, indent=1)); sys.exit(int(bool(BAD)))
