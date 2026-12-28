"""dan980.py の試し：偽の台帳・偽の走りだけで、順・止まる条件・出口の記録を見る（本物の台帳も、方式の 1 歩も呼ばない）。python tameshi_dan980.py 空の置き場
偽の走りは、作った記録（値は意味の無い数）を書く。場合ごとに、わざと 1 つだけ外す。"""
import sys, os, json, subprocess, shutil; HERE = os.path.dirname(os.path.abspath(__file__)); T = os.path.abspath(sys.argv[1]); BAD = []; NO = [0]
def row(n, ok, more=""): NO[0] += 1; print("ok  " if ok else "BAD ", f"{NO[0]:2d}", n, more); ok or BAD.append(n)
FAKE = r'''import sys, json, os, numpy as np
d, what = sys.argv[1], sys.argv[2]; n = os.path.basename(d); C = json.load(open(os.environ["NISE"])); dg = "/dougu/" in d; ari = "--nashi" not in sys.argv; M = 320; K = 64 if dg else M; os.makedirs(d, exist_ok=True)
open(os.environ["NISE"] + ".yobi", "a").write(f"{what} {'dougu' if dg else 'dan1'} {n}\n"); kz = json.load(open(C["kotei"]))["hyou"]["SM"]["v"]
if what == "bn": print(json.dumps(dict(name=n, B_N="1e-4"))); sys.exit(0)
if what == "gate": open(d + "/gate.jsonl", "w").writelines(json.dumps(dict(k=k)) + "\n" for k in [1, *range(10, M + 1, 10)]); sys.exit(0)
if C.get("shinu") == n and not dg: K = 7
kn = dict(dual_s=1e-15, dual_e=1e-16, work_s=1e-18, work_e=1e-19, abs_work_s=1e-18, abs_work_e=1e-19, L0=1.7, L1=1.7, mu=1., dA=1e-17, sg=.1, before=.005, after=.005, abs_visc=1e-5, abs_force=0., n_pts=80000, n_curve=800, ndof=[900, 900], secs=.02, rss_up_GB=0.)
if C.get("okii") and dg: kn["work_s"] = 1e-6
def rec(k):
    a = dict(k=k, E=.005, kin_U=0., surf_U=0., umax_L=1e-9, umax_H=1e-9, mass_L=.2, mass_H=.8, sat=float("nan"), area=.2124, cells=[0, 0], u_rho=1e-9, e_L=float("inf"), q_mid=1e-15)
    if k: a.update(work=0., dsurf=0., q_mid=1e-15, q_end=1e-16, resid=1e-16, stop=dict(theta=1e-12, map=2e-16, solve=1e-15, curve=1e-16), E_step=dict(before=.005, after=.005, visc=1e-5), step_secs=C["byou"], step_cpu=C["byou"])
    if k and ari: a["kn"] = dict(kn, **({"dual_s": float("nan")} if C.get("nan") == n and not dg and k == 5 else {}))
    if C.get("kakeru") == n and k == 9 and not dg: del a["kn"]
    return a
h = dict(name=n, kn=ari, hyou=kz, M=M, N=24, U=[0., 0.], force=False, SGM=.1, tau=1/320, rL=1e-3, rH=1., muL=.01, muH=.01)
with open(d + "/log", "w") as f:
    for q in [dict(head=h), *(dict(rec=rec(k)) for k in range(K + 1))]: f.write(json.dumps(q) + "\n")
    f.write(json.dumps(dict(died=K, why="nise") if K == 7 else dict(paused=K, secs=1., cpu=900., peak_GB=1., E_next=[0, 0]) if dg else dict(done=True, secs=1., cpu=1800., peak_GB=1., E_next=[0, 0])) + "\n")
for k in range(K + 1): np.savez(f"{d}/s_{k:03d}.npz", y1=np.array([float(k), 1e-3 if C.get("bit") == n and ari else 0.]))
for k in range(1, K + 1): np.savez(f"{d}/st_{k:03d}.npz", ym=np.array([float(k)]))
sys.exit(2 if K == 7 else 0)
'''
def ba(name, **c):
    """1 つの場合。（符号, まとめ, 呼んだ物の並び, 出口の記録）"""
    d = f"{T}/{name}"; os.makedirs(d); w = lambda f, s: open(f"{d}/{f}", "w").write(s); w("nise.json", json.dumps(dict(dict(byou=5., kotei=HERE + "/kotei980.json"), **c))); w("fake.py", FAKE)
    w("go.sh", f'exec "$PYTHON" {d}/fake.py "$@"\n'); w("dougu.sh", f'n=$(basename "$2"); "$PYTHON" {d}/fake.py "$2/nashi/$n" run --nashi; "$PYTHON" {d}/fake.py "$2/ari/$n" run; "$PYTHON" {HERE}/dougu980.py "$2/ari/$n" "$2/nashi/$n"\n')
    w("daicho.sh", f'echo "$2 $3 $4" >> {d}/daicho.txt; k=$(wc -l < {d}/daicho.txt); if [ -e {d}/kotowaru ] && [ $k -gt $(cat {d}/kotowaru) ]; then echo "$2: NO (nise)"; echo "$2: not started"; exit 1; fi; [ "$1" = run ] && [ "$5" = -- ] || exit 9; shift 5; exec "$@"\n')
    if c.get("kotowaru"): w("kotowaru", str(c["kotowaru"]))
    return d, lambda *a: subprocess.run([sys.executable, HERE + "/dan980.py", d + "/out", "--ledger", d + "/daicho.sh", "--go", d + "/go.sh", "--dougu", d + "/dougu.sh", "--shiken", *a], env=dict(os.environ, NISE=d + "/nise.json", PYTHON=sys.executable), capture_output=True, text=True)
def yomu(d): f = d + "/nise.json.yobi"; return json.load(open(d + "/out/deguchi.json")), [l.split() for l in open(f)] if os.path.exists(f) else []
assert not os.path.exists(T) or not os.listdir(T), "空の置き場が要る"
d, go = ba("yoi"); p = go(); q, y = yomu(d); D = [n for w, g, n in y if g == "dan1" and w == "run"]; row("全部通る：符号 0、12 本とも済み", p.returncode == 0 and len(q["sumi"]) == 12 and not q["NOT_RUN"], p.stdout[-120:] + p.stderr[-300:] if p.returncode else ""); row("  道具の走り 2 つ（無し・有り）が先、段 1 は 12 本ずつ、B_N は S の 10 本、門は 12 本", [g for w, g, n in y][:4] == ["dougu"]*4 and len(D) == 12 == len(set(D)) and sum(w == "bn" for w, *_ in y) == 10 and sum(w == "gate" for w, *_ in y) == 12 and all("_24_" in n for *_, n in y)); row("  全部が台帳を通った", len(open(d + "/daicho.txt").readlines()) == 2 + 12 + 10 + 12); row("  出口の記録に、段 1 の値が出ない", not any(k in open(d + "/out/deguchi.jsonl").read() + open(d + "/out/deguchi.json").read() for k in ("u_rho", "dual_s", "B_N"))); n = len(y); p = go(); row("  速度 0 で割る欄の inf・nan では止めず、名を書く", [q["yuugen_de_nai_ran"] for q in map(json.loads, open(d + "/out/deguchi.jsonl")) if "yuugen_de_nai_ran" in q] == [["e_L", "sat"]]*12); row("  もう 1 度流しても、何も流し直さない", p.returncode == 0 and len(yomu(d)[1]) == n)
d, go = ba("bitS", bit="S2_l_24_1"); p = go(); q, y = yomu(d); row("外れる例：S の足しがビットで違う → S を流さず、M4 だけ流す", p.returncode == 4 and q["sumi"] == ["MA_l_24_1", "MA_h_24_1"] and len(q["NOT_RUN"]) == 10 and "ビット" in q["tometa_kami"]["S"])
d, go = ba("okii", okii=1); p = go(); q, y = yomu(d); row("外れる例：ΣK_n が V/10000 を超える → M4 だけ止まる", p.returncode == 4 and list(q["tometa_kami"]) == ["M4"] and len(q["sumi"]) == 10)
d, go = ba("hiyou", byou=12.3); p = go(); q, y = yomu(d); row("外れる例：費用が 210 を超える → 段 1 を 1 本も流さない", p.returncode == 4 and not q["sumi"] and len(q["NOT_RUN"]) == 12 and not any(g == "dan1" for w, g, n in y))
d, go = ba("shinu", shinu="S0_h_24_1"); p = go(); q, y = yomu(d); row("外れる例：1 本が途中で止まる → その紙の残りを始めない、M4 は続ける", p.returncode == 4 and q["hazure"] == ["S0_h_24_1"] and q["sumi"] == ["S0_l_24_1", "MA_l_24_1", "MA_h_24_1"] and len(q["NOT_RUN"]) == 8)
for k, t in (("nan", "有限でない数"), ("kakeru", "欄が欠けた")): d, go = ba(k, **{k: "MA_l_24_1"}); p = go(); q, y = yomu(d); row(f"外れる例：{t} → M4 の残りを始めない", p.returncode == 4 and q["hazure"] == ["MA_l_24_1"] and list(q["NOT_RUN"]) == ["MA_h_24_1"] and t in q["tometa_kami"]["M4"])
d, go = ba("daicho", kotowaru=5); p = go(); q, y = yomu(d); a = p.returncode == 5 and "台帳が断った" in q["matsu"] and 0 < len(q["sumi"]) < 12; os.remove(d + "/kotowaru"); p = go(); q, y = yomu(d); D = [n for w, g, n in y if g == "dan1" and w == "run"]; row("台帳が断る → 新しく始めない。後で続けると、済んだ物を飛ばして全部済む", a and p.returncode == 0 and len(q["sumi"]) == 12 and len(D) == 12 == len(set(D)))
d, go = ba("sanbon"); p = go("-j", "3"); q, y = yomu(d); row("同時 3 本でも、12 本を 1 度ずつ", p.returncode == 0 and len(q["sumi"]) == 12); p = go("--yotei"); row("--yotei は何も流さない", p.returncode == 0 and len(yomu(d)[1]) == len(y) and p.stdout.count("\n") == 15)
p = subprocess.run([sys.executable, HERE + "/dan980.py", T + "/x", "--ledger", "x", "--go", "/bin/true"], capture_output=True, text=True); row("外れる例：偽の走りは --shiken でしか使えない", p.returncode != 0 and not os.path.exists(T + "/x"))
print(f"{NO[0]} rows, {len(BAD)} bad" + (": " + "; ".join(BAD) if BAD else "")); sys.exit(bool(BAD))
