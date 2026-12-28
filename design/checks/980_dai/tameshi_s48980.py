"""s48980.py（S0 の格子 48 の 2 本）の試し：偽の台帳・偽の走り・写しの木だけ。python tameshi_s48980.py 空の置き場
写しの木 T/ki：この 980_dai・crest/step・tools/ops を写した別の git（元の git の物は読むだけの置き場として見る）。元の木・本物の台帳・方式の 1 歩には触れない。
偽の台帳は budget.py の run と同じ形（子を subprocess.call し、finally で予約を消す）で、T/nise の下の台本しか起こさない。偽の走りは PID を書き残し、終わりに 1 つも残らない事を見る。"""
import sys, os, json, re, subprocess, time, signal, shutil; HERE = os.path.dirname(os.path.abspath(__file__)); R = os.path.normpath(HERE + "/../../.."); T = os.path.abspath(sys.argv[1]); BAD = []; NO = [0]
def row(n, ok, more=""): NO[0] += 1; print("ok  " if ok else "BAD ", f"{NO[0]:2d}", n, "" if ok else more, flush=True); ok or BAD.append(n)
assert not os.path.exists(T) or not os.listdir(T), "空の置き場が要る"; os.environ.update(OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1", MKL_NUM_THREADS="1"); os.environ.pop("PYTHON", None)
def oku(f, s): os.makedirs(os.path.dirname(f), exist_ok=True); open(f, "w", encoding="utf-8").write(s)
def kae(t, *L):
    for a, b in L: assert t.count(a) == 1, a; t = t.replace(a, b)
    return t
# ---- 写しの木
KI = T + "/ki"; DAI = KI + "/design/checks/980_dai"; os.makedirs(DAI); os.makedirs(KI + "/tools/ops"); [shutil.copy(f"{HERE}/{f}", DAI) for f in os.listdir(HERE) if os.path.isfile(f"{HERE}/{f}")]; shutil.copy(R + "/tools/ops/run_names.py", KI + "/tools/ops"); shutil.copytree(R + "/crest/step", KI + "/crest/step", ignore=shutil.ignore_patterns("__pycache__"))
def git(*a, d=KI): return subprocess.run(["git", "-C", d, "-c", "user.name=tameshi", "-c", "user.email=tameshi", *a], capture_output=True, text=True, check=True).stdout.strip()
git("init", "-q"); oku(KI + "/.git/objects/info/alternates", git("rev-parse", "--path-format=absolute", "--git-common-dir", d=R) + "/objects\n"); oku(KI + "/.git/info/exclude", "__pycache__/\n"); git("add", "-A"); git("commit", "-qm", "a"); H0 = git("rev-parse", "HEAD"); sys.path[:0] = [DAI, KI + "/tools/ops"]; sys.dont_write_bytecode = True; import s48980 as S, dan980 as DN, run_names as RN
modosu = lambda: git("reset", "-q", "--hard", H0); NA = S.HON; SM = json.load(open(DAI + "/kotei980.json"))["hyou"]["SM"]["v"]
# ---- 段 1・段 2 の出口の作り物（段 2 は、M4 が止まり S は全部済み：本物と同じ形）
def deguchi(name, f1=lambda q: 0, f2=lambda q: 0, fk=lambda q: 0):
    d = f"{T}/mae/{name}"; M4 = {"M4": "MA_h_36_2：途中で止まった"}; q1 = dict(commit=S.NAGASHITA["段 1"], hyou=SM, sumi=list(DN.DAN1), hazure=[], NOT_RUN={}, tometa_kami={}); q2 = dict(commit=S.NAGASHITA["段 2"], hyou=SM, sumi=[n for n in DN.DAN2 if n[0] == "S" or n == "MA_l_36_1"], hazure=["MA_h_36_2"], NOT_RUN={"MC_l_36_1": "x"}, tometa_kami=M4); k = dict(name="S2_l_24_1", bit=True, steps=64)
    f1(q1); f2(q2); fk(k); oku(d + "/1/deguchi.json", json.dumps(q1)); oku(d + "/1/dougu/S2_l_24_1/kekka.json", json.dumps(k)); oku(d + "/2/deguchi.json", json.dumps(q2)); return d
YOI = deguchi("yoi")
# ---- 偽の走り（tameshi_dan980 の物に、PID・眠り・切れ・点の数・上限の写しを足す）
FAKE = 'import os, sys, resource; open(os.environ["NISE"] + ".pid", "a").write(f"{os.getpid()} {sys.argv[2]} {os.path.basename(sys.argv[1])} {resource.getrlimit(resource.RLIMIT_AS)[0]}\\n")\n' + kae(open(HERE + "/tameshi_dan980.py", encoding="utf-8").read().split("FAKE = r'''")[1].split("'''")[0], ('if what == "bn"', '__import__("time").sleep(C.get("neru", {}).get(what + " " + n, 0))\nif what == "bn"'), ("h = dict(name=n,", 'h = dict(ten=C.get("ten", 64), name=n,'), ('    f.write(json.dumps(dict(died=K', '    if C.get("kireru") != n: f.write(json.dumps(dict(died=K'))
DAICHO = r'''import sys, os, json, fcntl, subprocess
T, D = sys.argv[1], sys.argv[2]; a = sys.argv[3:]; assert a[0] == "run" and a[4] == "--"
def yoyaku(f):
    with open(D + "/lock", "w") as k: fcntl.flock(k, fcntl.LOCK_EX); g = D + "/yoyaku.json"; r = json.load(open(g)) if os.path.exists(g) else {}; f(r); json.dump(r, open(g, "w"))
if not (a[5] == "bash" and a[6].startswith(T + "/nise/")): print("偽の台帳：置き場の偽物のほかは起こさない"); sys.exit(9)
if os.path.exists(D + "/kotowaru_" + a[1]): print(f"{a[1]}: NO (nise)"); print(f"{a[1]}: not started"); sys.exit(1)
yoyaku(lambda r: r.update({a[1]: a[2:4]})); open(D + "/yonda.txt", "a").write(" ".join([*a[1:4], a[8]]) + "\n"); print(f"{a[1]}: yes (nise)")
try: sys.exit(subprocess.call(a[5:]))
finally: yoyaku(lambda r: r.pop(a[1], None))
'''
def ba(name, D=None, mae=YOI, **c):
    d = f"{T}/nise/{name.replace(' ', '_')}"; D = D or d + "/daicho"; os.makedirs(D, exist_ok=True); oku(d + "/fake.py", FAKE); kaeru = lambda **c: oku(d + "/nise.json", json.dumps(dict(dict(byou=20., kotei=DAI + "/kotei980.json"), **c))); kaeru(**c); oku(d + "/go.sh", f'"$PYTHON" {d}/fake.py "$@"\nexit $?\n')
    if not os.path.exists(D + "/daicho.sh"): oku(D + "/daicho.py", DAICHO); oku(D + "/daicho.sh", f'exec {sys.executable} -I {D}/daicho.py {T} {D} "$@"\n')
    def go(*a, matsu=True, mita=("--mita", "1000000000"), out=d + "/out", ki=DAI):
        p = subprocess.Popen([sys.executable, "-B", ki + "/s48980.py", out, "--dan1", mae + "/1", "--dan2", mae + "/2", "--ledger", D + "/daicho.sh", "--go", d + "/go.sh", "--shiken", "--mihari", ".2", *mita, *a], env=dict(os.environ, NISE=d + "/nise.json"), stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
        if not matsu: return p
        t = p.communicate()[0]; f = out + "/deguchi.json"; return p.returncode, t, json.load(open(f)) if os.path.exists(f) else {}
    return d, go, kaeru
def pid(d, w="", n=""): f = d + "/nise.json.pid"; return [(int(q[0]), q[1], q[2], int(q[3])) for q in map(str.split, open(f) if os.path.exists(f) else []) if w in ("", q[1]) and n in ("", q[2])]
def iru(p):
    try: return open(f"/proc/{p}/stat").read().rsplit(")", 1)[1].split()[0] not in "ZX"
    except OSError: return False
def matsu(f, s=60):
    t = time.time()
    while not f():
        if time.time() - t > s: return False
        time.sleep(.05)
    return True
gyou = lambda t: [l.split("：", 1)[1] for l in t.splitlines() if "へ 1 行" in l]; yoyaku = lambda D: json.load(open(D + "/yoyaku.json")); hashiri = lambda d: [x[2] for x in pid(d, "run")]; jotai = lambda d: RN.read(d + "/out/namae.jsonl")[1]; HAJIMENAI = ["組 S｜止まった本 無し｜始まらない本 S0_l_48_1・S0_h_48_1"]
# ---- 偽物が使われている事
D0 = T + "/nise/d0"; d, go, _ = ba("yoi", D0); p = subprocess.run(["bash", D0 + "/daicho.sh", "run", "x", "1", "1", "--", "bash", DAI + "/go980.sh", "x", "run"], capture_output=True, text=True); row("偽の台帳は、偽物のほか（写しの木の go980.sh）を起こさない", p.returncode == 9 and not os.path.exists(D0 + "/yoyaku.json"), p.stdout + p.stderr)
r, t, q = go(mita=()); row("外れる例：--mita（V 検証の番号）が無い → 始まらない", r == 1 and "流してよい" in t and not pid(d), t[-200:]); r, t, q = go("--yotei"); row("--yotei：2 本の量と見積もり。何も流さない", r == 0 and [l.split("：")[0].split()[-1] for l in t.splitlines()[:2]] == NA and t.count("\n") == 3 and "12.6 5" in t and "2.0 5" in t and "見積もり 9.8" in t and not pid(d), t[-500:])
# ---- 全部通る
r, t, q = go(); Y = [l.split() for l in open(D0 + "/yonda.txt")]; row("全部通る：S0 の軽い滴・重い滴の順に、走り → B_N → 門。鳴らない", r == 0 and q["sumi"] == NA and not q["NOT_RUN"] and not gyou(t) and [(x[0], x[3]) for x in Y] == [(n, w) for n in NA for w in ("run", "bn", "gate")], t[-400:]); row("  台帳に取る量：走り 12.6、B_N 0.02、門 2.0 コア時間、5 GB", [(x[1], x[2]) for x in Y] == [("12.6", "5"), ("0.02", "5"), ("2.0", "5")]*2, str(Y)); row("  走り・B_N・門の 6 つ全部に、1 本ごとの上限 12 GB が効いている", len(pid(d)) == 6 and all(x[3] == 12*2**30 for x in pid(d)), str(pid(d)))
row("  状態 1281 個（s_1000 の後の 4 桁の名を含む）、門 129 歩の本が「済み」", all(len([f for f in os.listdir(f"{d}/out/hon/{n}") if f.startswith("s_")]) == 1281 and len(open(f"{d}/out/hon/{n}/gate.jsonl").readlines()) == 129 for n in NA)); z = "".join(open(f"{d}/out/{f}", encoding="utf-8").read() for f in os.listdir(d + "/out") if os.path.isfile(f"{d}/out/{f}") and f != "gamen.txt") + t; row("  画面・出口・名の記録に、測った値が出ない", not any(k in z for k in ("u_rho", "dual_s", "B_N", "umax", "kin_U")))
n = len(pid(d)); r, t, q = go("-j", "2"); r1, t1, _ = go("--yosou"); row("  もう 1 度流しても、何も流し直さない。--yosou は「済み」", r == 0 and len(pid(d)) == n and set(jotai(d).values()) == {"済み"} and json.loads(t1) == {x: "済み" for x in NA}, t[-300:]); o = subprocess.run([sys.executable, "-I", RN.__file__, "show", d + "/out/namae.jsonl"], capture_output=True, text=True); row("  run_names.py show：済み 2、符号 0", o.returncode == 0 and "済み（2）" in o.stdout, o.stdout)
# ---- 始めない形
for n, f, s in (("段 1 の S に外れ", dict(f1=lambda q: q["hazure"].append("S0_l_24_1")), "段 1 の S の 10 本"), ("段 1 の S が 1 本足りない", dict(f1=lambda q: q["sumi"].remove("S0_h_24_1")), "段 1 の S の 10 本"), ("段 2 の S に止め", dict(f2=lambda q: q["tometa_kami"].update(S="x")), "段 2 の S の 8 本"), ("段 2 の表が違う", dict(f2=lambda q: q.update(hyou="0"*64)), "段 2 の S の 8 本"), ("段 2 の版が違う", dict(f2=lambda q: q.update(commit="0"*40)), "段 2 の S の 8 本"), ("S の道具の走りがビットで違う", dict(fk=lambda q: q.update(bit=False)), "道具の走り")):
    e, ge, _ = ba("mae_" + n, mae=deguchi("x_" + n, **f)); r, t, q = ge(); row(f"外れる例：{n} → 1 本も始めない。2 本の名の 1 行", r == 5 and s in q["matsu"] and not pid(e) and gyou(t) == HAJIMENAI, str(q.get("matsu")) + t[-300:])
def kiwoba(name, f, s, tsugi=None):
    """写しの木を f で替えて始めようとする。shiken の porcelain の飛ばしを使わない口（本物の go の道のまま、偽の台帳）で見る"""
    e, ge, _ = ba(name); f(); p = subprocess.run([sys.executable, "-B", DAI + "/s48980.py", e + "/out", "--dan1", YOI + "/1", "--dan2", YOI + "/2", "--ledger", e + "/daicho/daicho.sh", "--mita", "1000000000"], capture_output=True, text=True); modosu(); q = json.load(open(e + "/out/deguchi.json")); row(f"外れる例：{name} → 始めない", p.returncode == 5 and s in q["matsu"] and not os.path.exists(e + "/daicho/yoyaku.json") and gyou(p.stdout) == HAJIMENAI, str(q.get("matsu")) + p.stdout[-300:] + p.stderr[-300:])
def tasu(f, s): open(KI + "/" + f, "a").write(s)
J = lambda k, v: (lambda j: (j["hyou"].update(SM=dict(v=v, moto="x")) if k == "SM" else j["kyotsu"]["tau_h2"].update(v=v), oku(DAI + "/kotei980.json", json.dumps(j, ensure_ascii=False))))(json.load(open(DAI + "/kotei980.json"))); ci = lambda: git("commit", "-qam", "b")
kiwoba("crest_step に commit していない替え", lambda: tasu("crest/step/r3t.py", "# x\n"), "commit していない"); kiwoba("crest_step を替えて commit した", lambda: (tasu("crest/step/r3t.py", "# x\n"), ci()), "段 1 を流した版と違う"); kiwoba("数の紙を替えて commit した", lambda: (J("tau", 1.7), ci()), "を流した版と違う"); kiwoba("hyou.SM が表の SHA-256 と違う", lambda: (J("SM", "0"*64), ci()), "SHA-256 と違う")
e, ge, _ = ba("betsu"); oku(e + "/out/deguchi.json", "{}"); r, t, q = ge(); row("外れる例：ほかの走りの置き場を OUT に渡した → 何も書かず、始めない", r == 5 and os.listdir(e + "/out") == ["deguchi.json"] and open(e + "/out/deguchi.json").read() == "{}" and not pid(e) and gyou(t) == ["OUT が空でなく、この台本の始めの記録が無い（ほかの走りの置き場。何も書いていない）。P 統括 へ 1 行：" + HAJIMENAI[0]], t)
def naka(d, pre): return subprocess.run([sys.executable, "-B", "-c", f"import sys, argparse, s48980 as S, dan980 as DN; {pre}; d = sys.argv[1]; sys.exit(S.S48(argparse.Namespace(out=d + '/out', dan1=sys.argv[2] + '/1', dan2=sys.argv[2] + '/2', ledger=d + '/daicho/daicho.sh', go=d + '/go.sh', dougu=None, shiken=True, mita='1', j=1, yotei=False, yosou=False, mihari=.2)).main())", d, YOI], cwd=DAI, env=dict(os.environ, NISE=d + "/nise.json", PYTHON=sys.executable), capture_output=True, text=True)
e, ge, _ = ba("kigen"); p = naka(e, "DN.KIGEN = '2020-01-01T00:00:00Z'"); row("外れる例：枠の終わりまでに終わらない見込み → 始めない。2 本の名", p.returncode == 5 and not pid(e) and gyou(p.stdout) == HAJIMENAI, p.stdout[-300:] + p.stderr[-300:]); p = naka(e, "S.TEN = 256"); row("外れる例：点の数が決まりと違う → 始めない（同じ OUT で、前に始めなかった後も見直せる）", p.returncode == 5 and "点の数" in p.stdout and not pid(e), p.stdout[-300:] + p.stderr[-300:])
r, t, q = ge(); row("  直れば、同じ OUT で 2 本とも済む", r == 0 and q["sumi"] == NA, t[-300:])
# ---- 止まる形
e, ge, k = ba("shinu", neru={"run S0_h_48_1": 4}, shinu="S0_l_48_1"); r, t, q = ge("-j", "2"); row("1 本が died（S は INVALID で FAIL ではない）→ 流れているもう 1 本は、門まで終わる", r == 4 and q["hazure"] == ["S0_l_48_1"] and q["sumi"] == ["S0_h_48_1"] and gyou(t) == ["組 S｜止まった本 S0_l_48_1｜始まらない本 無し"], t[-400:]); n = len(pid(e)); k(); r, t, q = ge(); row("  もう 1 度流しても、止まった本を流し直さない", r == 4 and len(pid(e)) == n, t[-300:]); e, ge, k = ba("shinu1", shinu="S0_l_48_1"); r, t, q = ge(); row("1 本ずつの時：残りを始めない。名の 1 行", r == 4 and hashiri(e) == ["S0_l_48_1"] and list(q["NOT_RUN"]) == ["S0_h_48_1"] and gyou(t) == ["組 S｜止まった本 S0_l_48_1｜始まらない本 S0_h_48_1"], t[-400:])
for n, c, s in (("有限でない数", dict(nan="S0_l_48_1"), "有限でない数"), ("欄が欠けた", dict(kakeru="S0_l_48_1"), "欄が欠けた"), ("頭の点の数が 256", dict(ten=256), "点の数")): e, ge, _ = ba("hazure_" + n, **c); r, t, q = ge(); row(f"外れる例：{n} → 外れ。残りを始めない", r == 4 and q["hazure"] == ["S0_l_48_1"] and s in q["tometa_kami"]["S"] and hashiri(e) == ["S0_l_48_1"] and "始まらない本 S0_h_48_1" in "".join(gyou(t)), t[-300:])
D = T + "/nise/d1"; oku(D + "/x", ""); e, ge, _ = ba("tomeru", D, neru={"run S0_l_48_1": 120, "run S0_h_48_1": 120}); oku(T + "/nise/hito/go980.sh", 'sleep 90 & echo $! > "$1/pid"; wait\n'); g = T + "/nise/hito/S0_l_48_1"; os.makedirs(g); p = ge("-j", "2", matsu=False); matsu(lambda: len(hashiri(e)) == 2); hito = subprocess.Popen(["bash", D + "/daicho.sh", "run", "HITO", "1", "1", "--", "bash", T + "/nise/hito/go980.sh", g, "run"], stdout=subprocess.DEVNULL); matsu(lambda: os.path.exists(g + "/pid") and open(g + "/pid").read().strip()); ph = int(open(g + "/pid").read()); t0 = time.time(); oku(e + "/out/TOMERU_S", ""); t = p.communicate()[0]; q = json.load(open(e + "/out/deguchi.json"))
row("TOMERU_S を置く（読みで FAIL）→ 流れている 2 本が PID で止まる", p.returncode == 4 and time.time() - t0 < 40 and len(pid(e)) == 2 and not any(iru(x[0]) for x in pid(e)) and sorted(q["NOT_RUN"]) == sorted(NA) and not q["sumi"], t[-400:]); row("  1 行：止まった本 2、始まらない本 無し", gyou(t) == ["組 S｜止まった本 S0_l_48_1・S0_h_48_1｜始まらない本 無し"], str(gyou(t))); row("  ほかの者の、同じ名の台本の走りは流れ続け、その予約だけが残る", iru(ph) and hito.poll() is None and list(yoyaku(D)) == ["HITO"], str(yoyaku(D))); os.kill(ph, signal.SIGTERM); hito.wait()
r, t, q = ge(); row("  TOMERU_S が在る間は、もう 1 度流しても始まらない", r == 4 and len(pid(e)) == 2, t[-300:]); e, ge, _ = ba("saki"); oku(e + "/out/TOMERU_S", ""); r, t, q = ge(); row("始める前から TOMERU_S が在る → 1 本も始めず、2 本の名", r == 4 and not pid(e) and gyou(t) == HAJIMENAI, t[-300:])
# ---- 待つ形と続き
e, ge, k = ba("kireru", kireru="S0_l_48_1"); r, t, q = ge(); a = r == 5 and not q["hazure"] and gyou(t)[:1] == ["組 S｜止まった本 S0_l_48_1｜始まらない本 S0_h_48_1"]; X = f"{e}/out/hon/S0_l_48_1"; [os.remove(f"{X}/s_{i:03d}.npz") for i in range(1001, 1281)]; r1, t1, _ = ge("--yosou"); k(); r2, t2, q2 = ge(); y = [l.split() for l in open(e + "/daicho/yonda.txt")]; row("done も died も無く切れた（時間・メモリ・人）→ FAIL にせず待つ。名の 1 行", a, t[-300:]); row("  --yosou：1000 歩まで、残りの時間が出る（記録は開かない）", r1 == 0 and json.loads(t1)["S0_l_48_1"]["ho"] == 1000 and json.loads(t1)["S0_h_48_1"] == "まだ", t1); row("  続ければ 2 本とも済み、続きの走りは残り 280 歩の分（2.8 コア時間）だけを取る", r2 == 0 and q2["sumi"] == NA and [x[1] for x in y if x[3] == "run"] == ["12.6", "2.8", "12.6"] and not gyou(t2), str(y) + t2[-300:])
e, ge, _ = ba("kotowaru"); oku(e + "/daicho/kotowaru_S0_l_48_1", ""); r, t, q = ge(); a = r == 5 and "台帳が断った" in q["matsu"] and gyou(t) == HAJIMENAI and not pid(e); os.remove(e + "/daicho/kotowaru_S0_l_48_1"); r1, t1, q1 = ge(); row("台帳が断る → 始めず 2 本の名。後で続けると済む", a and r1 == 0 and q1["sumi"] == NA, t[-300:] + t1[-300:]); e, ge, _ = ba("commit", kireru="S0_l_48_1"); ge(); git("commit", "-q", "--allow-empty", "-m", "c"); r, t, q = ge(); modosu(); row("外れる例：続きの時に木の commit が違う → 続けない", r == 5 and "始めた時の commit" in q["matsu"] and len(pid(e)) == 1, str(q.get("matsu")))
# ---- 本物の go980.sh・env.sh・envgate.py・kotei980.py を通す（方式を読む 3 つの台本だけを、何もしない偽物に替えた写しの木）
[oku(f"{DAI}/{w}980.py", 'import sys; print("nise", sys.argv[1].rsplit("/", 1)[-1])\n') for w in ("run", "bn", "gate")]; os.makedirs(T + "/mon"); K = {}
for n in NA:
    for w in ("run", "bn", "gate"): p = subprocess.run(["bash", DAI + "/go980.sh", f"{T}/mon/{n}", w], env=dict(os.environ, PYTHON=sys.executable), capture_output=True, text=True); f = f"{T}/mon/{n}.{w}980.py.env.json"; f = f if os.path.exists(f) else f"{T}/mon/{n}.{w}980.env.json"; K[n, w] = p.returncode == 0 and p.stdout.strip().endswith("nise " + n) and {k: float(v) for k, v in json.load(open(f))["values"].items() if k in ("NC", "M", "NTH", "RHO", "RV", "SHIFT", "OPENBLAS_NUM_THREADS")}
modosu(); row("本物の入口と環境の門：2 本の走り・B_N・門の 6 つとも通り、NC 32・1280 歩・NTH 2048（64 x 32）・粘性比 1・スレッド 1、密度比（外 ÷ 滴）は 1000 と 1/1000", all(K[n, w] == dict(NC=32., M=1280., NTH=2048., RHO=x, RV=1., SHIFT=0., OPENBLAS_NUM_THREADS=1.) for n, x in zip(NA, (1000., .001)) for w in ("run", "bn", "gate")), str(K))
f = [int(l.split()[0]) for r, _, F in os.walk(T + "/nise") for x in F if x.endswith(".pid") for l in open(f"{r}/{x}")] + [ph]; row(f"起こした偽の走りの PID {len(f)} 個のうち、残る物は 0", len(f) > 30 and not any(map(iru, f)), str([x for x in f if iru(x)]))
print(f"{NO[0]} rows, {len(BAD)} bad" + (": " + "; ".join(BAD) if BAD else "")); sys.exit(bool(BAD))
