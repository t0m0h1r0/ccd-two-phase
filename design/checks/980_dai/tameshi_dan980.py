"""dan980.py の試し：偽の台帳・偽の走りだけで、順・止まる条件・出口の記録を見る（本物の台帳も、方式の 1 歩も呼ばない）。python tameshi_dan980.py 空の置き場
偽の走りは、作った記録（値は意味の無い数）を書く。場合ごとに、わざと 1 つだけ外す。"""
import sys, os, json, subprocess, shutil; HERE = os.path.dirname(os.path.abspath(__file__)); T = os.path.abspath(sys.argv[1]); BAD = []; NO = [0]
def row(n, ok, more=""): NO[0] += 1; print("ok  " if ok else "BAD ", f"{NO[0]:2d}", n, more); ok or BAD.append(n)
FAKE = r'''import sys, json, os, numpy as np
d, what = sys.argv[1], sys.argv[2]; n = os.path.basename(d); C = json.load(open(os.environ["NISE"])); dg = "/dougu/" in d; ari = "--nashi" not in sys.argv; N = int(n.split("_")[2]); M = round(N*N/1.8); K = 64 if dg else M; os.makedirs(d, exist_ok=True)
open(os.environ["NISE"] + ".yobi", "a").write(f"{what} {'dougu' if dg else d.split('/')[-2]} {n}\n"); kz = json.load(open(C["kotei"]))["hyou"]["SM"]["v"]
if what == "bn": print(json.dumps(dict(name=n, B_N="1e-4"))); sys.exit(0)
if what == "gate": open(d + "/gate.jsonl", "w").writelines(json.dumps(dict(k=k)) + "\n" for k in [1, *range(10, M + 1, 10)]); sys.exit(0)
if C.get("shinu") == n and not dg: K = 7
kn = dict(dual_s=1e-15, dual_e=1e-16, work_s=1e-18, work_e=1e-19, abs_work_s=1e-18, abs_work_e=1e-19, L0=1.7, L1=1.7, mu=1., dA=1e-17, sg=.1, before=.005, after=.005, abs_visc=1e-5, abs_force=0., n_pts=80000, n_curve=800, ndof=[900, 900], secs=.02, rss_up_GB=0.)
if C.get("okii") and dg: kn["work_s"] = 1e-6
def rec(k):
    a = dict(k=k, E=.005, kin_U=0., surf_U=0., umax_L=1e-9, umax_H=1e-9, mass_L=.2, mass_H=.8, sat=float("nan"), area=.2124, cells=[0, 0], u_rho=1e-9, e_L=float("inf"), q_mid=1e-15)
    if k: a.update(work=0., dsurf=0., q_mid=1e-15, q_end=1e-16, resid=1e-16, stop=dict(theta=1e-12, map=2e-16, solve=1e-15, curve=1e-16), E_step=dict(before=.005, after=.005, visc=1e-5), step_secs=C["byou"], step_cpu=C["byou"], rss_GB=C.get("gb", 1.))
    if k and ari: a["kn"] = dict(kn, **({"dual_s": float("nan")} if C.get("nan") == n and not dg and k == 5 else {}))
    if C.get("kakeru") == n and k == 9 and not dg: del a["kn"]
    return a
h = dict(name=n, kn=ari, hyou=kz, M=M, N=N, U=[0., 0.], force=False, SGM=.1, tau=1/M, rL=1e-3, rH=1., muL=.01, muH=.01)
with open(d + "/log", "w") as f:
    for q in [dict(head=h), *(dict(rec=rec(k)) for k in range(K + 1))]: f.write(json.dumps(q) + "\n")
    f.write(json.dumps(dict(died=K, why="nise") if K == 7 else dict(paused=K, secs=1., cpu=900., peak_GB=1., E_next=[0, 0]) if dg else dict(done=True, secs=1., cpu=1800., peak_GB=1., E_next=[0, 0])) + "\n")
for k in range(K + 1): np.savez(f"{d}/s_{k:03d}.npz", y1=np.array([float(k), 1e-3 if C.get("bit") == n and ari else 0.]))
for k in range(1, K + 1) if dg else (): np.savez(f"{d}/st_{k:03d}.npz", ym=np.array([float(k)]))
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
if __import__("kotei980").Kazu().karappo("MA_l_24_1"): print("流せない：この版は M4 の点の数を替える枝で、ten.V が空（kotei980.json）。M4 と S を一緒に流す段 1・段 2 はこの版では始まらない。M4 の試しは tameshi_m4980.py、S は枝 n/980-dai の版"); sys.exit(3)
d, go = ba("yoi"); p = go(); q, y = yomu(d); D = [n for w, g, n in y if g == "dan1" and w == "run"]; row("全部通る：符号 0、12 本とも済み", p.returncode == 0 and len(q["sumi"]) == 12 and not q["NOT_RUN"], p.stdout[-120:] + p.stderr[-300:] if p.returncode else ""); row("  道具の走り 2 つ（無し・有り）が先、段 1 は 12 本ずつ、B_N は S の 10 本、門は 12 本", [g for w, g, n in y][:4] == ["dougu"]*4 and len(D) == 12 == len(set(D)) and sum(w == "bn" for w, *_ in y) == 10 and sum(w == "gate" for w, *_ in y) == 12 and all("_24_" in n for *_, n in y)); row("  全部が台帳を通った", len(open(d + "/daicho.txt").readlines()) == 2 + 12 + 10 + 12); row("  出口の記録に、段 1 の値が出ない", not any(k in open(d + "/out/deguchi.jsonl").read() + open(d + "/out/deguchi.json").read() for k in ("u_rho", "dual_s", "B_N"))); n = len(y); p = go(); row("  速度 0 で割る欄の inf・nan では止めず、名を書く", [q["yuugen_de_nai_ran"] for q in map(json.loads, open(d + "/out/deguchi.jsonl")) if "yuugen_de_nai_ran" in q] == [["e_L", "sat"]]*12); row("  もう 1 度流しても、何も流し直さない", p.returncode == 0 and len(yomu(d)[1]) == n)
d, go = ba("bitS", bit="S2_l_24_1"); p = go(); q, y = yomu(d); row("外れる例：S の足しがビットで違う → S を流さず、M4 だけ流す", p.returncode == 4 and q["sumi"] == ["MA_l_24_1", "MA_h_24_1"] and len(q["NOT_RUN"]) == 10 and "ビット" in q["tometa_kami"]["S"])
d, go = ba("okii", okii=1); p = go(); q, y = yomu(d); row("外れる例：ΣK_n が V/10000 を超える → M4 だけ止まる", p.returncode == 4 and list(q["tometa_kami"]) == ["M4"] and len(q["sumi"]) == 10)
d, go = ba("hiyou", byou=12.3); p = go(); q, y = yomu(d); row("外れる例：費用が 210 を超える → 段 1 を 1 本も流さない", p.returncode == 4 and not q["sumi"] and len(q["NOT_RUN"]) == 12 and not any(g == "dan1" for w, g, n in y))
d, go = ba("shinu", shinu="S0_h_24_1"); p = go(); q, y = yomu(d); row("外れる例：1 本が途中で止まる → その紙の残りを始めない、M4 は続ける", p.returncode == 4 and q["hazure"] == ["S0_h_24_1"] and q["sumi"] == ["S0_l_24_1", "MA_l_24_1", "MA_h_24_1"] and len(q["NOT_RUN"]) == 8)
for k, t in (("nan", "有限でない数"), ("kakeru", "欄が欠けた")): d, go = ba(k, **{k: "MA_l_24_1"}); p = go(); q, y = yomu(d); row(f"外れる例：{t} → M4 の残りを始めない", p.returncode == 4 and q["hazure"] == ["MA_l_24_1"] and list(q["NOT_RUN"]) == ["MA_h_24_1"] and t in q["tometa_kami"]["M4"])
d, go = ba("daicho", kotowaru=5); p = go(); q, y = yomu(d); a = p.returncode == 5 and "台帳が断った" in q["matsu"] and 0 < len(q["sumi"]) < 12; os.remove(d + "/kotowaru"); p = go(); q, y = yomu(d); D = [n for w, g, n in y if g == "dan1" and w == "run"]; row("台帳が断る → 新しく始めない。後で続けると、済んだ物を飛ばして全部済む", a and p.returncode == 0 and len(q["sumi"]) == 12 and len(D) == 12 == len(set(D)))
d, go = ba("sanbon"); p = go("-j", "3"); q, y = yomu(d); row("同時 3 本でも、12 本を 1 度ずつ", p.returncode == 0 and len(q["sumi"]) == 12); p = go("--yotei"); row("--yotei は何も流さない", p.returncode == 0 and len(yomu(d)[1]) == len(y) and p.stdout.count("\n") == 15)
p = subprocess.run([sys.executable, HERE + "/dan980.py", T + "/x", "--ledger", "x", "--go", "/bin/true"], capture_output=True, text=True); row("外れる例：偽の走りは --shiken でしか使えない", p.returncode != 0 and not os.path.exists(T + "/x"))
# ---- 段 2：段 1 の出口は、上の「全部通る」の物を使う
import dan980 as DN, argparse, contextlib, io
def ba2(name, d1=T + "/yoi/out", **c): d, _ = ba(name, **c); return d, lambda *a: subprocess.run([sys.executable, HERE + "/dan980.py", d + "/out", "--dan", "2", "--dan1", d1, "--ledger", d + "/daicho.sh", "--go", d + "/go.sh", "--shiken", *a], env=dict(os.environ, NISE=d + "/nise.json", PYTHON=sys.executable), capture_output=True, text=True)
def hashiri(y): return [n for w, g, n in y if w == "run"]
JU6 = ["MA", "MC", "S2", "S3"]; d, go = ba2("2yoi"); p = go(); q, y = yomu(d); D = hashiri(y); row("段 2：全部通る：符号 0、16 本（MA 6・MC 2・S2 6・S3 2。全部格子 36）を 1 度ずつ", p.returncode == 0 and len(q["sumi"]) == 16 == len(set(D)) == len(D) and [sum(n[:2] == k for n in D) for k in JU6] == [6, 2, 6, 2] and all("_36_" in n for n in D) and all(g == "dan2" for w, g, n in y), p.stdout[-200:] + p.stderr[-400:] if p.returncode else ""); row("  B_N は S の 8 本、門は 16 本、全部が台帳を通った。道具の走りは流し直さない", sum(w == "bn" for w, *_ in y) == 8 and sum(w == "gate" for w, *_ in y) == 16 and len(open(d + "/daicho.txt").readlines()) == 40)
row("  出口と画面に、段 2 の値が出ない", not any(k in open(d + "/out/deguchi.jsonl").read() + open(d + "/out/deguchi.json").read() + p.stdout for k in ("u_rho", "dual_s", "B_N"))); n = len(y); p = go(); row("  もう 1 度流しても、何も流し直さない", p.returncode == 0 and len(yomu(d)[1]) == n)
p = go("--yosou"); v = json.loads(p.stdout); w = 12*1800/3600 + 12*320*.6/3600 + 2*.5 + 16*1.; w2 = 5/20.8*(2*4.56*1.1 + 3.2 + 6*4.56) + 5/31*4*6.8; row("  見込みが手の数と同じ（段 1 6 ＋ 門 .64 ＋ 道具 1 ＋ 済み 16 本 ＋ まだ流せない組）", abs(v["dan12"] - w - w2) < .05, f"{v['dan12']:.2f} {w + w2:.2f}")
d, go = ba2("2hiyou", byou=60.); p = go(); q, y = yomu(d); row("段 2 の外れる例：1 歩が見積もりの 3 倍 → 1 本めの後に 210 を超える見込みで止まる", p.returncode == 4 and hashiri(y) == ["MA_l_36_1"] and len(q["NOT_RUN"]) == 15 and "210" in q["tometa_kami"]["S"])
d, go = ba2("2shinu", shinu="MA_h_36_1"); p = go(); q, y = yomu(d); row("段 2 の外れる例：1 本が途中で止まる → M4 の残りを始めない、S は 8 本とも続ける", p.returncode == 4 and q["hazure"] == ["MA_h_36_1"] and q["sumi"][0] == "MA_l_36_1" and len(q["sumi"]) == 9 and len(q["NOT_RUN"]) == 6)
d, go = ba2("2tomeru"); os.makedirs(d + "/out"); open(d + "/out/TOMERU_S", "w"); p = go("-j", "3"); q, y = yomu(d); row("段 2：TOMERU_S を置く → S を始めず、M4 の 8 本だけ（同時 3 本）", p.returncode == 4 and sorted(q["sumi"]) == sorted(set(hashiri(y))) and len(q["sumi"]) == 8 and all(n[0] == "M" for n in q["sumi"]))
def d1ho(name, f, g): x = f"{T}/{name}"; shutil.copytree(T + "/yoi/out", x, ignore=shutil.ignore_patterns("dan1", "*.npz")); k = json.load(open(f"{x}/{f}")); g(k); json.dump(k, open(f"{x}/{f}", "w")); return x
for name, f, g, t in (("a", "deguchi.json", lambda k: k["hazure"].append("S0_l_24_1"), "段 1 の 12 本"), ("b", "deguchi.json", lambda k: k["sumi"].pop(), "段 1 の 12 本"), ("c", "dougu/MA_l_24_1/kekka.json", lambda k: k.update(sumK_320=1.), "道具の走り"), ("d", "dougu/S2_l_24_1/kekka.json", lambda k: k.update(bit=False), "道具の走り")):
    d, go = ba2("2mae" + name, d1ho("d1" + name, f, g)); p = go(); q, y = yomu(d); row(f"段 2 の外れる例：段 1 の出口が外れ（{name}）→ 1 本も始めない", p.returncode == 5 and not y and t in q["matsu"])
d, go = ba2("2yotei"); p = go("--yotei"); row("段 2：--yotei は何も流さない（16 本 ＋ 見積もり 1 行）", p.returncode == 0 and p.stdout.count("\n") == 17 and not os.path.exists(d + "/nise.json.yobi"), p.stdout.splitlines()[-1])
o = argparse.Namespace(out=d + "/kigen", dan1=T + "/yoi/out", ledger=d + "/daicho.sh", go=d + "/go.sh", dougu="", shiken=True, yosou=False, yotei=False, j=1); K0 = DN.KIGEN; DN.KIGEN = "2020-01-01T00:00:00Z"
with contextlib.redirect_stdout(io.StringIO()): e = DN.Dan2(o).main()
DN.KIGEN = K0; row("段 2 の外れる例：枠の終わりを過ぎる見込み → 始めない", e == 5 and not os.path.exists(d + "/nise.json.yobi")); a = DN.Dan2(o); row("計算に使うファイルの照らし：段 1 の版とは同じ、その前の版とは違う、無い版は違う", a.onaji("7b53d4572e6d6eeab5b2afc6b66b8a6938dfadb9") and not a.onaji("d2281aa4e68a594115c37a3f4a1c1c8e6e091a35") and not a.onaji("0"*40) and not a.onaji(None))
p = subprocess.run([sys.executable, HERE + "/dan980.py", T + "/y", "--dan", "2", "--ledger", "x"], capture_output=True, text=True); row("外れる例：--dan 2 は --dan1 が無いと始まらない", p.returncode != 0 and not os.path.exists(T + "/y"))
print(f"{NO[0]} rows, {len(BAD)} bad" + (": " + "; ".join(BAD) if BAD else "")); sys.exit(bool(BAD))
