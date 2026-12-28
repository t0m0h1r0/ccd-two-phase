"""hiraku1044.py の試し。自分で作った偽の記録だけを使う（本物の置き場を読まない）。許さない欄には印（数 98765.4321 と、字 HIMITSU）を入れ、出た字のどこにも無い事を見る。python -I tameshi1044.py"""
import json, os, subprocess, sys, tempfile, hashlib, math
HERE = os.path.dirname(os.path.abspath(__file__)); X, S = 98765.4321, "HIMITSU"; A, B, C = "MA_h_36_2", "MA_h_36_1", "MA_l_36_2"
def make(d, fail, seq, tweak=None, broken=None, why=None, seq2=None, steps=2):
    """fail：止まった値（線 3.2350e-12）。seq：歩ごとの theta_it（A の歩 1・2。B・C は歩 1〜5 で、seq2 が無ければ同じ形）。steps：A が終えた歩の数"""
    t = d + "/ki"; [os.makedirs(f"{t}/{q}") for q in ("design/checks/980_dai", "crest/step/setups/stop_tau_h4")]; f = {"run980.py": "design/checks/980_dai", "stop.py": "crest/step/setups/stop_tau_h4", "theta.py": "crest/step"}
    for k, q in f.items(): open(f"{t}/{q}/{k}", "w").write("nise " + k)
    sh = {k: hashlib.sha256(("nise " + k).encode()).hexdigest() for k in f}; tau = 1/720; u = .01*tau/36**4; ln = dict(curve=2.6e-14, solve=u, theta=u/(2*math.sqrt(2*math.pi*.26)), map=8.9e-16); ln["curve"] = min(1e-13*.26, u); ex = []
    for n in (A, B, C):
        _, dr, _, pos = n.split("_"); rl, rh = (1e-3, 1.) if dr == "l" else (1., 1e-3); ps = {"1": [.5, .5], "2": [.5 + .31/36, .5 + .17/36]}[pos]; o = f"{d}/dan2/{n}"; os.makedirs(o)
        h = dict(name=n, kind="MA", drop=dr, pos=pos, kazu=None, hyou="a"*64, notes=dict(uzu_heikin=[X, X]), ten=64, kn=True, U=[X, X], N=36, Nc=24, M=720, r=rh/rl, rL=rl, rH=rh, muL=.01, muH=.01, theta=.08, NTH=1536, WT="mass", WL=rl/(rl + rh), SGM=.1, R=.26, center=ps, T=1., tau=tau, force=False, load=False, CQ=.01, DEEP=0, start_sha256=hashlib.sha256(pos.encode()).hexdigest(), sha256=sh)
        if tweak and n == A: h.update(tweak)
        v = dict(N="36", M="720", RHO=repr(rh/rl), CQ="unset"); json.dump(dict(script="run980.py", values=v, case=dict(RHO=v["RHO"]), himitsu=S), open(o + ".run980.env.json", "w")); L = [dict(head=h), dict(lines=ln, CQ=.01), dict(rec=dict(k=0, E=X, kin_U=X))]
        for k in range(1, steps + 1 if n == A else 6): z = seq if n == A or not seq2 else seq2; q = z[min(k, len(z)) - 1]; L.append(dict(rec=dict(k=k, cells=[X], stop=dict(curve=1e-15, curve_it=[1e-9, 1e-15], solve=1e-13, map=2e-16, theta=max(a[-1] for a in q), theta_it=q if k <= 3 else [[X, X]]*2, himitsu=X), its=2, map_its=[5, 6], E=X, area=X, umax_L=X, u_rho=X, dsurf=X, work=X, kn=dict(work_s=X), E_step=dict(before=X, after=X), memo=S)))
        if n == A: L.append(dict(died=steps + 1, why=why or f"RuntimeError: stop line not reached: theta {fail:.2e} > {ln['theta']:.2e} (N = 36)", E=X))
        s = "".join(json.dumps(q) + "\n" for q in L)
        if broken == n: s = s.replace('"k": 2', f'"k": 2 {S} {X}', 1)
        open(o + "/log", "w").write(s); e = dict(nani="段 2", name=n, core_h=X, cells=[X], GB=X)
        e.update(dict(kekka="外れ", wake="途中で止まった：" + L[-1]["why"]) if n == A else dict(kekka="済み", steps=720, commit="b"*40, log_sha256=hashlib.sha256(s.encode()).hexdigest())); ex.append(e)
        for g in ("gate.jsonl", "bn.json"): open(f"{o}/{g}", "w").write(f"{S} {X}")
    open(d + "/deguchi.jsonl", "w").write("".join(json.dumps(q, ensure_ascii=False) + "\n" for q in ex + [dict(name="S2_l_36_1", wake=S, core_h=X)])); open(d + "/gamen.txt", "w").write(f"{S} {X}"); return t
fast = [[[1e-7, 5e-13], [2e-7, 8e-13]], [[1e-7, 6e-13], [2e-7, 9e-13]], [[1e-7, 7e-13], [2e-7, 9e-13]]]; slow = [[[1e-7, 1e-8, 1e-9, 1e-10, 2e-11, 3e-12]]*2]*3; high = [[[1e-7, 3e-12]]*2]*3
CASES = [("下がった後の底", dict(fail=1.2e-11, seq=fast), "語：⑤ ほか"), ("遅い反復", dict(fail=1.2e-11, seq=slow), "語：②"), ("発散", dict(fail=3e-6, seq=fast), "語：④"), ("終わりの値が線の近く", dict(fail=1.2e-11, seq=high), "語：⑤ 分けられない"),
    ("設定の外れ", dict(fail=1.2e-11, seq=fast, tweak=dict(NTH=3072)), "語：①"), ("版の外れ", dict(fail=1.2e-11, seq=fast, tweak=dict(sha256={"theta.py": "c"*64})), "語：①"), ("字の欄に長い文", dict(fail=1.2e-11, seq=fast, tweak=dict(WT=f"{S} {X}")), "語：①"),
    ("壊れた行", dict(fail=1.2e-11, seq=fast, broken=B), "止めた：log の 5 行めが JSON でない"), ("知らない止まり方", dict(fail=0., seq=fast, why=f"ValueError: {S} {X}"), "型に合わない"), ("欄が無い", dict(fail=1.2e-11, seq=[[[1e-7, 5e-13]]]*3, tweak=dict(tau=None)), "止めた：")]
ha = dict(NTH=3072); hi, lo = [[[1e-5, 5e-13]]*2]*3, [[[1e-11, 5e-13]]*2]*3; kata = [["x", 5e-13]]*2; cur = "RuntimeError: stop line not reached: curve 1.00e-12 > 2.60e-14 (N = 36)"
CASES += [("④の r_0 は止まった本だけ（比べる本の r_0 が v より大きい）", dict(fail=3e-6, seq=fast, seq2=hi), "語：④"), ("④の r_0 は止まった本だけ（比べる本の r_0 が v より小さい）", dict(fail=1.2e-11, seq=fast, seq2=lo), "語：⑤ ほか")]
for nm, kw, w5 in [("型に合わない止まり方", dict(fail=0., seq=fast, why=f"ValueError: {S} {X}"), "止まった行が無いか"), ("theta でない止まり方", dict(fail=0., seq=fast, why=cur), "止まった項目が theta でない"), ("終えた歩が無い", dict(fail=1.2e-11, seq=fast, steps=0), "止まる前に終えた歩が無い"), ("列の型が違う", dict(fail=1.2e-11, seq=[kata]*3, seq2=fast), "列の型が違う")]:
    CASES += [(nm, kw, f"語：⑤ 分けられない（{w5}"), (nm + "＋設定の外れ", dict(kw, tweak=ha), "語：①")]      # ①が先
bad = 0
for name, kw, want in CASES:
    for ex in ([], ["--r0-fuse"]):
        with tempfile.TemporaryDirectory() as d:
            t = make(d, **kw); p = subprocess.run([sys.executable, "-I", HERE + "/hiraku1044.py", d, "--tree", t, *ex], capture_output=True, text=True); s = p.stdout + p.stderr
            more = not ex or "1.00e-07, " not in s.split("== 3.")[-1]; w = "語：⑤ 分けられない" if ex and want.startswith("語：") and "①" not in want and "（" not in want else want
            ok = S not in s and "98765" not in s and "9.88e+04" not in s and d not in s and w in s and more and "Traceback" not in s; bad += not ok; print("通る" if ok else "外れ", name, *ex)
            if not ok: print(s[-1500:])
            if name == CASES[0][0] and not ex and "--miseru" in sys.argv: print(s)
print("全部通った" if not bad else f"外れ {bad}"); sys.exit(bool(bad))
