"""紙の止め（dan980.korosu・tomeru・shiraseru）の試し：偽の台帳・偽の走りだけ。python tameshi_tomeru980.py 空の置き場 [budget.py の道]
見る物：FAIL の紙の、流れている走りが PID で止まる・予約が閉じる・名の 1 行が出る。ほかの紙・ほかの台本・ほかの者の走りは止まらない。止まりが無ければ鳴らない。
偽の台帳は budget.py の run と同じ形（python が子を subprocess.call し、finally で予約を消す）。この置き場の下の台本しか起こさない。budget.py の道を渡すと、その写しを置き場へ移し、記録もそこに置いて、同じ事を本物の字で見る（本物の台帳の記録には触れない）。
子プロセスは PID を書き残し、終わりに 1 つも残らない事を見る。"""
import sys, os, json, re, subprocess, time, threading, signal; HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); __import__("utsusu980").nagasu(__file__, sys.argv[1]); T = os.path.abspath(sys.argv[1]); BAD = []; NO = [0]
def row(n, ok, more=""): NO[0] += 1; print("ok  " if ok else "BAD ", f"{NO[0]:2d}", n, "" if ok else more, flush=True); ok or BAD.append(n)
assert not os.path.exists(T) or not os.listdir(T), "空の置き場が要る"; __import__("ops980").oku(T); import dan980 as DN, g7980 as G, kotei980 as KO; import run_names as RN; os.environ.update(OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1", MKL_NUM_THREADS="1")
hiku = lambda f: open(f"{HERE}/{f}", encoding="utf-8").read().split("FAKE = r'''")[1].split("'''")[0]; PID = 'import os, sys, signal; open(os.environ["NISE"] + ".pid", "a").write(f"{os.getpid()} {sys.argv[2]} {os.path.basename(sys.argv[1])} {\'dougu\' if \'/dougu/\' in sys.argv[1] else \'hon\'}\\n")\n'
def kae(t, *L):
    for a, b in L: assert t.count(a) == 1, a; t = t.replace(a, b)
    return PID + t
NERU = 'Z = C.get("neru", {}).get(what + " " + n, 0) if "/dougu/" not in d else 0; __import__("time").sleep(Z)\n'
FAKES = dict(g7=kae(hiku("tameshi_g7980.py"), ('if what == "gate"', NERU + 'if what == "gate"')), dan=kae(hiku("tameshi_dan980.py"), ('if what == "bn"', NERU + 'if what == "bn"')), w=kae(hiku("tameshi_w980.py"), ('if what == "gate"', NERU + 'if what == "gate"')))
FAKES["wb"] = FAKES["w"]
for a, b in (('K = 64 if dg else M;', 'K = 64 if dg and q[0] == "B" else M;'), ('["hyou"]["W"]["v"]', '["hyou"]["B" if q[0] == "B" else "Wh"]["v"]'), ('cells=[int(bool(X.get("cells")) and k > 50), 0]', 'bad_w=0, cells=[(k > 28)*6*int(q[0] == "B"), 0]'), ('if dg else dict(done=True', 'if dg and K < M else dict(done=True')): assert FAKES["wb"].count(a) == 1, a; FAKES["wb"] = FAKES["wb"].replace(a, b)
DAICHO = r'''import sys, os, json, time, fcntl, subprocess
T, D = sys.argv[1], sys.argv[2]; a = sys.argv[3:]; assert a[0] == "run" and a[4] == "--"; b = a[8:] if a[6].endswith("/980_dai/jogen980.sh") else a[5:]      # b：上限の包みの中の命令
def yoyaku(f):
    with open(D + "/lock", "w") as k: fcntl.flock(k, fcntl.LOCK_EX); g = D + "/yoyaku.json"; r = json.load(open(g)) if os.path.exists(g) else {}; f(r); json.dump(r, open(g, "w"))
if not (b[0] == "bash" and b[1].startswith(T + "/")): print("偽の台帳：置き場の外の台本は起こさない"); sys.exit(9)
if os.path.exists(D + "/osoi_" + a[1]): open(D + "/kiita_" + a[1], "w").close(); time.sleep(3)
if os.path.exists(D + "/kotowaru_" + a[1]): print(f"{a[1]}: NO (nise)"); print(f"{a[1]}: not started"); sys.exit(1)
yoyaku(lambda r: r.update({a[1]: a[2:4]})); print(f"{a[1]}: yes (nise)")
try: sys.exit(subprocess.call(a[5:]))
finally: yoyaku(lambda r: r.pop(a[1], None)); open(D + "/tojita.txt", "a").write(a[1] + "\n")
'''
def oku(f, s): os.makedirs(os.path.dirname(f), exist_ok=True); open(f, "w").write(s)
def ba(name, kata, daicho=None, **c):
    """1 つの場合の置き場。go(段, …)：台本を終わりまで。d/daicho：偽の台帳の記録（daicho を渡せば、それを使う）"""
    d = f"{T}/{name}"; os.makedirs(d + "/out"); D = daicho or d + "/daicho"; os.makedirs(D, exist_ok=True); oku(d + "/fake.py", FAKES[kata]); oku(d + "/nise.json", json.dumps(dict(dict(kotei=HERE + ("/kotei_wb980.json" if kata == "wb" else "/kotei980.json"), **(dict(byou=5.) if kata == "dan" else {})), **c)))
    oku(d + "/go.sh", f'"$PYTHON" {d}/fake.py "$@"\nexit $?\n'); n = 'n=$(basename "$2"); '; F = f'"$PYTHON" {d}/fake.py'; oku(d + "/dougu.sh", n + f'{F} "$2/nashi/$n" run --nashi; {F} "$2/ari/$n" run' + (f'; "$PYTHON" {HERE}/dougu980.py "$2/ari/$n" "$2/nashi/$n"' if kata == "dan" else "") + "\n")
    if not os.path.exists(D + "/daicho.sh"): oku(D + "/daicho.py", DAICHO); oku(D + "/daicho.sh", f'exec "$PYTHON" -I {D}/daicho.py {T} {D} "$@"\n')
    env = dict(os.environ, NISE=d + "/nise.json", PYTHON=sys.executable); K = ["--ledger", D + "/daicho.sh", "--go", d + "/go.sh", "--dougu", d + "/dougu.sh", "--shiken"]
    def go(dan, *a, matsu=True):
        h = [HERE + "/dan980.py", d + "/out", *K] if kata == "dan" else [HERE + "/" + dict(g7="g7980.py", w="w980.py", wb="wb_dan980.py")[kata], *(["B"] if kata == "wb" else []), d + "/out", *K, "--naru", "1", "--mihari", ".2", "--dan", str(dan), *(["--chikiroku", d + "/chi.json"] if kata in ("w", "wb") else [])]
        p = subprocess.Popen([sys.executable, *h, *a], env=env, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True); return (p.communicate()[0], p.returncode) if matsu else p
    return d, go
def pid(d, w="", n=""): f = d + "/nise.json.pid"; return [(int(q[0]), q[1], q[2]) for q in map(str.split, open(f) if os.path.exists(f) else []) if q[3] == "hon" and w in ("", q[1]) and n in ("", q[2])]
def iru(p):
    try: return open(f"/proc/{p}/stat").read().rsplit(")", 1)[1].split()[0] not in "ZX"
    except OSError: return False
def matsu(f, s=60):
    t = time.time()
    while not f():
        if time.time() - t > s: return False
        time.sleep(.05)
    return True
gyou = lambda t: [l for l in t.splitlines() if "へ 1 行" in l]; yomu = lambda d, f: json.load(open(f"{d}/out/{f}")); yoyaku = lambda D: json.load(open(D + "/yoyaku.json")); jotai = lambda d, f: RN.read(f"{d}/out/{f}")[1]; NOKORI = []
def mae(d): return [n for q, w, n in pid(d, "run")]
# ---- 先に：偽物が使われている事
D0 = T + "/daicho0"; d, go = ba("nise", "g7", D0); p = subprocess.run(["bash", D0 + "/daicho.sh", "run", "x", "1", "1", "--", "bash", HERE + "/go980.sh", "x", "run"], env=dict(os.environ, PYTHON=sys.executable), capture_output=True, text=True); row("偽の台帳は、置き場の外の台本（本物の go980.sh）を起こさない", p.returncode == 9 and not os.path.exists(D0 + "/yoyaku.json"), p.stdout + p.stderr); t, r = go(0); q = open(D0 + "/tojita.txt").read().split(); row("  台本は偽の台帳を通り、偽の走りだけを起こした（道具の走り 4 組）。止まりが無いので鳴らない", r == 0 and sorted(q) == sorted(G.DOUGU) and not gyou(t) and yoyaku(D0) == {}, t[-300:])
# ---- G7 が FAIL。同じ偽の台帳の上に、ほかの台本（B）と、ほかの者の同じ名の台本の走りが流れている
import wb_dan980 as S; k = KO.Kazu().d; eb = lambda n: k["W", "eps" if n[2] == "l" else "epsh"]; CHI = [{**dict(name=n, eps=eb(n), jikoku=16, chi=dict(S.T_CHI) if n == "W_h_24_1" else dict(ari=.07, nokosu=.07, nashi=.08), zenbu_uchi=True), **({} if n[0] == "B" else dict(kari7_kappaR_min=.5, kari8_aida=[2.4, 3.0], kari17_W_kappa=.7))} for n in S.WL.CHI + S.CHIH + ["B_l_48_1", "B_h_48_1"]]
def bba(name, D=None, **c):
    d, go = ba(name, "wb", D, **c); oku(d + "/chi.json", json.dumps(CHI)); oku(d + "/out/tameshi.txt", "15 rows, 0 bad\n25 rows, 0 bad\n4 rows, 0 bad\n"); [oku(f"{d}/{a}/hon/W_{x}_48_1/deguchi.json", "{}") for a, x in (("karui", "l"), ("omoi", "h"))]; return d, lambda dan, *a, **q: go(dan, "--karui", d + "/karui", "--omoi", d + "/omoi", "--kime", "2", *a, **q)
D = T + "/daicho1"; db, gb = bba("hoka_B", D, neru={"run B_l_48_1": 25, "run B_h_48_1": 25}); gb(0); pb = gb(1, "-j", "2", matsu=False); matsu(lambda: len(pid(db, "run")) == 2)
oku(T + "/hito/out/hon/PS_l_24_1/go980.sh", 'sleep 40 & echo $! > "$1"; wait\n'); hito = subprocess.Popen(["bash", D + "/daicho.sh", "run", "HITO", "1", "1", "--", "bash", T + "/hito/out/hon/PS_l_24_1/go980.sh", T + "/hito/pid"], env=dict(os.environ, PYTHON=sys.executable), stdout=subprocess.DEVNULL); matsu(lambda: os.path.exists(T + "/hito/pid") and open(T + "/hito/pid").read().strip()); ph = int(open(T + "/hito/pid").read())
d, go = ba("g7", "g7", D, neru={"run PS_l_24_1": 120, "run PL_l_24_1": 2}, hon_PL_l_24_1=dict(shinu=1)); go(0); t0 = time.time(); t, r = go(1, "-j", "2"); dt = time.time() - t0; q = yomu(d, "deguchi_1.json"); P = pid(d, "run", "PS_l_24_1"); L = gyou(t)
row("G7：1 本が died → 流れていた同じ紙の走りが止まる", r == 4 and dt < 40 and len(P) == 1 and not iru(P[0][0]) and q["hazure"] == ["PL_l_24_1"] and q["sumi"] == ["P0_l_24_1"], f"{dt:.0f} 秒 {P} {t[-300:]}"); row("  始めない本は始まっていない", mae(d) == ["P0_l_24_1", "PS_l_24_1", "PL_l_24_1"] or sorted(mae(d)) == ["P0_l_24_1", "PL_l_24_1", "PS_l_24_1"], str(mae(d)))
row("  1 行：紙・止まった本（止めた本を含む）・始まらない本・渡し先。1 度だけ", L == ["P 統括 へ 1 行（分かったその回のうち）：組 G7｜止まった本 PS_l_24_1・PL_l_24_1｜始まらない本 PSe_l_24_1"], str(L)); row("  同じ行が名の記録にも在り、画面と記録に値が無い", [x["line"] for x in map(json.loads, open(d + "/out/namae_1.jsonl")) if x["e"] == "渡す"] == L and not any(w in open(d + "/out/namae_1.jsonl").read() + t for w in ("dumax", "surf_U", "before_U", "umax")))
row("  止めた走りの予約は、台帳の側で閉じた。ほかの者の予約は残る", sorted(yoyaku(D)) == ["B_h_48_1", "B_l_48_1", "HITO"] and "PS_l_24_1" in open(D + "/tojita.txt").read().split(), str(yoyaku(D)))
row("  ほかの紙（B の 2 本。別の台本）も、ほかの者の同じ名の台本も流れ続けている", all(iru(x[0]) for x in pid(db, "run")) and len(pid(db, "run")) == 2 and iru(ph) and pb.poll() is None and hito.poll() is None); o = subprocess.run([sys.executable, "-I", RN.__file__, "show", d + "/out/namae_1.jsonl"], capture_output=True, text=True); row("  show：済み 1・止まった 2・始めない 1（符号 4）", o.returncode == 4 and "済み（1）" in o.stdout and "止まった（2）" in o.stdout and "始めない（1）：PSe_l_24_1" in o.stdout, o.stdout)
n = len(pid(d)); t, r = go(1, "-j", "2"); row("  もう 1 度流しても、何も始まらない", r == 4 and len(pid(d)) == n, t[-300:]); t = pb.communicate()[0]; q = yomu(db, "deguchi_1.json"); row("  その B は、2 本とも済み、鳴らない（止まりの無い対照）", pb.returncode == 0 and len(q["sumi"]) == 2 and not gyou(t) and set(jotai(db, "namae_1.jsonl").values()) == {"済み"}, t[-300:]); os.kill(ph, signal.SIGTERM); hito.wait()
# ---- 1 つの台本に 2 つの紙（M4 と S）
d, go = ba("m4s", "dan", neru={"run S0_l_24_1": 12, "run S0_h_24_1": .5, "run MA_l_24_1": 5, "run MA_h_24_1": 120}, shinu="MA_l_24_1"); t, r = go(1, "-j", "3"); q = yomu(d, "deguchi.json"); L = gyou(t); P = pid(d, "run", "MA_h_24_1"); y = [x.get("name") for x in map(json.loads, open(d + "/out/deguchi.jsonl")) if x.get("kekka") in ("外れ", "済み", "止めた") and x["nani"] == "段 1"]
row("同じ台本の 2 つの紙：M4 の 1 本が died → M4 のもう 1 本が止まる", r == 4 and len(P) == 1 and not iru(P[0][0]) and q["hazure"] == ["MA_l_24_1"] and list(q["NOT_RUN"]) == ["MA_h_24_1"], t[-400:]); row("  その時に流れていた S の本は止まらず、S は 10 本とも済む", len(q["sumi"]) == 10 and all(n[0] == "S" for n in q["sumi"]) and y.index("MA_l_24_1") < y.index("S0_l_24_1") and len(pid(d, "run", "S0_l_24_1")) == 1, str(y)); row("  1 行は M4 だけ（S は載らない）", len(L) == 1 and "組 M4｜止まった本 MA_l_24_1・MA_h_24_1｜始まらない本 無し" in L[0] and yoyaku(d + "/daicho") == {}, str(L))
d, go = ba("s", "dan", neru={"run S0_l_24_1": 6, "run S0_h_24_1": 2}, shinu="S0_h_24_1"); t, r = go(1, "-j", "2"); q = yomu(d, "deguchi.json"); L = gyou(t); row("S の died は INVALID（FAIL ではない）→ 流れている S は終わり、残りを始めない。1 行に 8 本の名", r == 4 and q["sumi"] == ["S0_l_24_1", "MA_l_24_1", "MA_h_24_1"] and len(L) == 1 and "組 S｜止まった本 S0_h_24_1｜始まらない本 " + "・".join(n for n in DN.DAN1[4:]) in L[0], str(L) + t[-300:])
# ---- B・W
d, go = bba("B", neru={"run B_l_48_1": 2, "run B_h_48_1": 120}, hon_B_l_48_1=dict(shinu=1)); go(0); t, r = go(1, "-j", "2"); L = gyou(t); P = pid(d, "run", "B_h_48_1"); row("B：1 本が died → もう 1 本が止まり、1 行", r == 4 and len(P) == 1 and not iru(P[0][0]) and len(L) == 1 and "組 B｜止まった本 B_l_48_1・B_h_48_1｜始まらない本 無し" in L[0] and yoyaku(d + "/daicho") == {}, t[-400:])
d, go = ba("W", "w", neru={"run W_l_48_1_60": 6, "run W_l_48_2_60": 2}, hon_W_l_48_2_60=dict(shinu=1)); oku(d + "/chi.json", json.dumps(CHI)); oku(d + "/out/nami.txt", "15 rows, 0 bad\n"); go(0); go(1); t, r = go(2, "--kime", "2", "-j", "2"); q = yomu(d, "deguchi_2.json"); L = gyou(t); row("W：1 本が died（INVALID。表の 5.4 節の 4）→ 流れている物は終わりまで。1 行に、始めない 10 本の名", r == 4 and q["sumi"] == ["W_l_48_1_60"] and len(L) == 1 and "組 W｜止まった本 W_l_48_2_60｜始まらない本 " + "・".join(q["NOT_RUN"]) in L[0] and len(q["NOT_RUN"]) == 10, str(L) + t[-300:])
# ---- 止まる時の細かい場合
d, go = ba("mon", "g7", neru={"gate PS_l_24_1": 120, "run PL_l_24_1": 4}, hon_PL_l_24_1=dict(shinu=1)); go(0); t, r = go(1, "-j", "2"); P = pid(d, "gate", "PS_l_24_1"); row("門を流している本も止まる", r == 4 and len(P) == 1 and not iru(P[0][0]) and "止まった本 PS_l_24_1・PL_l_24_1｜始まらない本 PSe_l_24_1" in "".join(gyou(t)), t[-400:])
d, go = ba("osoi", "g7", neru={"run PS_l_24_1": 120, "run PL_l_24_1": 0}, hon_PL_l_24_1=dict(shinu=1)); go(0); oku(d + "/daicho/osoi_PS_l_24_1", ""); t, r = go(1, "-j", "2"); P = pid(d, "run", "PS_l_24_1"); row("台帳の答えを待っている間に FAIL → 起きた所で止まる（残らない）。予約も残らない", r == 4 and os.path.exists(d + "/daicho/kiita_PS_l_24_1") and not any(iru(x[0]) for x in P) and yoyaku(d + "/daicho") == {} and jotai(d, "namae_1.jsonl")["PS_l_24_1"] in ("止まった", "始めない"), f"{P} {t[-400:]}")
d, go = ba("kireta", "g7", neru={"run PS_l_24_1": 5}, hon_PL_l_24_1=dict(kireru=1)); go(0); t, r = go(1, "-j", "2"); q = yomu(d, "deguchi_1.json"); L = gyou(t); row("done も died も無く切れた（時間・メモリ。NOT RUN）→ 流れている物は止めず、1 行は出る", r == 5 and q["sumi"] == ["P0_l_24_1", "PS_l_24_1"] and len(L) == 1 and "止まった本 PL_l_24_1｜始まらない本 PSe_l_24_1" in L[0], str(L) + t[-300:])
d, go = ba("kotowaru", "g7"); go(0); oku(d + "/daicho/kotowaru_PS_l_24_1", ""); t, r = go(1); L = gyou(t); row("台帳が断る → 断られた本は「止まった」でなく「始まらない」に、残りと並ぶ", r == 5 and len(L) == 1 and "止まった本 無し｜始まらない本 PS_l_24_1・PL_l_24_1・PSe_l_24_1" in L[0], str(L)); os.remove(d + "/daicho/kotowaru_PS_l_24_1"); t, r = go(1); row("  続ければ済み、鳴らない", r == 0 and not gyou(t) and set(jotai(d, "namae_1.jsonl").values()) == {"済み"}, t[-300:])
d, go = ba("dougu", "g7", PS_l_24_1=dict(bit=1)); t, r = go(0); L = gyou(t); row("道具の走りの外れ → 流さない本の名が 1 行", r == 4 and len(L) == 1 and "組 G7｜止まった本 無し｜始まらない本 PS_l_24_1・PSe_l_24_1・PS_l_36_1・PSm_l_36_1" in L[0], str(L)); d, go = ba("dougu_shinu", "g7", PL_h_24_1=dict(shinu=1)); t, r = go(0); L = gyou(t); row("道具の走りの died → その道具の走りの名と、流さない本の名", r == 4 and len(L) == 2 and "止まった本 道具 PL_h_24_1" in L[0] and "始まらない本 PL_h_36_1" in L[1], str(L))
for n, s in (("SIGTERM を聞かない走り → SIGKILL", 'trap "" TERM; echo $$ > "$1"; while :; do sleep .2; done\n'), ("計器が一時停止（SIGSTOP）した走りも止まる", 'echo $$ > "$1"; kill -STOP $$; sleep 60\n')):
    f = f"{T}/x{len(NOKORI)}"; oku(f + "/a.sh", s); oku(f + "/daicho.py", DAICHO); p = subprocess.Popen([sys.executable, "-I", f + "/daicho.py", T, f, "run", "x", "1", "1", "--", "bash", f + "/a.sh", f + "/pid"], stdout=subprocess.DEVNULL); matsu(lambda: os.path.exists(f + "/pid") and open(f + "/pid").read().strip()); time.sleep(.3); q = DN.korosu(p, 4.); NOKORI += q; row(n, int(open(f + "/pid").read()) in q and p.poll() is not None and not any(map(iru, q)) and yoyaku(f) == {}, str(q))
if len(sys.argv) > 2:      # 本物の budget.py の字の写し。記録・根は置き場の中
    f = T + "/budget"; os.makedirs(f + "/ki"); oku(f + "/budget.py", open(sys.argv[2], encoding="utf-8").read()); env = dict(os.environ, BUDGET_ROOT=T, BUDGET_DIR=f + "/ki", PYTHON=sys.executable); oku(f + "/daicho.sh", f'export BUDGET_ROOT={T} BUDGET_PAUSE={T} BUDGET_DIR={f}/ki BUDGET_LOOSE=record BUDGET_LIMIT=24\nexec "$PYTHON" -I {f}/budget.py "$@"\n'); show = lambda: json.loads(subprocess.run(["bash", f + "/daicho.sh", "show"], env=env, capture_output=True, text=True).stdout)
    a = show(); m = subprocess.Popen(["bash", f + "/daicho.sh", "meter"], env=env); row("budget.py の写し：記録は置き場の中で、予約は空（本物の台帳ではない）", a["reserved"] == {} and os.path.exists(f + "/ki/state.json")); matsu(lambda: "meter" in open(f + "/ki/state.json").read()); d, go = ba("hon_no_ji", "g7", f, neru={"run PS_l_24_1": 120, "run PL_l_24_1": 3}, hon_PL_l_24_1=dict(shinu=1)); go(0); p = go(1, "-j", "2", matsu=False); a = matsu(lambda: len(pid(d, "run")) >= 3); a = show()["reserved"]; t = p.communicate()[0]; P = pid(d, "run", "PS_l_24_1"); b = show()["reserved"]; m.terminate(); m.wait()
    row("  流れている間は予約が在り、止めた後は 1 つも残らない。走りも残らない", "PS_l_24_1" in a and b == {} and p.returncode == 4 and len(P) == 1 and not iru(P[0][0]) and "止まった本 PS_l_24_1・PL_l_24_1" in "".join(gyou(t)), f"{a} {b} {t[-300:]}")
f = [int(l.split()[0]) for r, _, F in os.walk(T) for x in F if x.endswith(".pid") for l in open(f"{r}/{x}")] + NOKORI + [ph]; row(f"起こした偽の走りの PID {len(f)} 個のうち、残る物は 0", len(f) > 50 and not any(map(iru, f)), str([x for x in f if iru(x)]))
print(f"{NO[0]} rows, {len(BAD)} bad" + (": " + "; ".join(BAD) if BAD else "")); sys.exit(bool(BAD))
