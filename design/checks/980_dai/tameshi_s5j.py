"""s45980.py（段 5）の -j の上限と枠の終わりの試し：偽の台帳・偽の走り・写しの木だけ。python -B tameshi_s5j.py 空の置き場
写しの木 T/ki：この 980_dai・crest/step・tools/ops を写した別の git（元の git の物は読むだけの置き場として見る）。元の木・本物の台帳・方式の 1 歩には触れない。
偽の台帳は、T/nise の下の台本しか起こさない。予約のたびに、同時に持っている数を書く。kagiri に数 k が在ると、走りの予約は k 本までで、その後は日の線の字で断る。
上限の数は、この版の GB から決める（GB 5 → 6 本、GB 7 → 5 本）。符号：0 通る、1 外れ。"""
import sys, os, json, re, subprocess, time, shutil, ast
HERE = os.path.dirname(os.path.abspath(__file__)); R = os.path.normpath(HERE + "/../../.."); T = os.path.abspath(sys.argv[1]); BAD = []; NO = [0]
def row(n, ok, more=""): NO[0] += 1; print("ok  " if ok else "BAD ", f"{NO[0]:2d}", n, "" if ok else more, flush=True); ok or BAD.append(n)
assert not os.path.exists(T) or not os.listdir(T), "空の置き場が要る"
os.environ.update(OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1", MKL_NUM_THREADS="1"); os.environ.pop("PYTHON", None); sys.dont_write_bytecode = True
def oku(f, s): os.makedirs(os.path.dirname(f), exist_ok=True); open(f, "w", encoding="utf-8").write(s)
def kae(t, *L):
    for a, b in L: assert t.count(a) == 1, a; t = t.replace(a, b)
    return t
KI = T + "/ki"; DAI = KI + "/design/checks/980_dai"; os.makedirs(DAI); os.makedirs(KI + "/tools/ops")
[shutil.copy(f"{HERE}/{f}", DAI) for f in os.listdir(HERE) if os.path.isfile(f"{HERE}/{f}")]; shutil.copy(R + "/tools/ops/run_names.py", KI + "/tools/ops"); shutil.copytree(R + "/crest/step", KI + "/crest/step", ignore=shutil.ignore_patterns("__pycache__"))
def git(*a, d=KI): return subprocess.run(["git", "-C", d, "-c", "user.name=tameshi", "-c", "user.email=tameshi", *a], capture_output=True, text=True, check=True).stdout.strip()
git("init", "-q"); oku(KI + "/.git/objects/info/alternates", git("rev-parse", "--path-format=absolute", "--git-common-dir", d=R) + "/objects\n"); oku(KI + "/.git/info/exclude", "__pycache__/\n"); git("add", "-A"); git("commit", "-qm", "a")
sys.path[:0] = [DAI, KI + "/tools/ops"]; import s45980 as S, dan980 as DN
S.HON = S.DANS[5][0]; NA = S.HON; SM = json.load(open(DAI + "/kotei980.json"))["hyou"]["SM"]["v"]
J = 6 if S.GB == 5 else 5
print(f"GB={S.GB} 上限の本数={J} KIGEN={DN.KIGEN}")
row("上限の本数 × GB は 40 GB の内", J*S.GB <= 40)
row("KIGEN は 2027-01-06T15:00:00Z", DN.KIGEN == "2027-01-06T15:00:00Z")
row("1 本ごとの上限 12 GB・秒の見積もりは替えていない", S.KAGIRI == 12 and S.BYOUS[5] == (88.5, 3.8))
# ---- 段 1・段 2 の出口の作り物
D = T + "/mae"
q1 = dict(commit=S.NAGASHITA["段 1"], hyou=SM, sumi=list(DN.DAN1), hazure=[], NOT_RUN={}, tometa_kami={})
q2 = dict(commit=S.NAGASHITA["段 2"], hyou=SM, sumi=list(DN.DAN2), hazure=[], NOT_RUN={}, tometa_kami={})
oku(D + "/1/deguchi.json", json.dumps(q1)); oku(D + "/1/dougu/S2_l_24_1/kekka.json", json.dumps(dict(name="S2_l_24_1", bit=True, steps=64))); oku(D + "/2/deguchi.json", json.dumps(q2))
# ---- 偽の走り（tameshi_dan980 の物。歩の数は名の 5 つ目、点の数と眠りを足す）
src = open(HERE + "/tameshi_dan980.py", encoding="utf-8").read().split("FAKE = r'''")[1].split("'''")[0]
FAKE = 'import os, resource, sys; open(os.environ["NISE"] + ".pid", "a").write(f"{os.getpid()} {sys.argv[2]} {os.path.basename(sys.argv[1])} {resource.getrlimit(resource.RLIMIT_AS)[0]}\\n")\n' + kae(src,
    ('M = round(N*N/1.8)', 'M = int(n.split("_")[4])'), ('h = dict(name=n,', 'h = dict(ten=64, name=n,'),
    ('if what == "bn"', '__import__("time").sleep(C.get("neru", 0) if what == "run" else 0)\nif what == "bn"'))
DAICHO = r'''import sys, os, json, fcntl, subprocess
T, D = sys.argv[1], sys.argv[2]; a = sys.argv[3:]; assert a[0] == "run" and a[4] == "--"
if not (a[5] == "bash" and a[6].startswith(T + "/nise/")): print("偽の台帳：置き場の偽物のほかは起こさない"); sys.exit(9)
hashiri = a[-1] == "run"
with open(D + "/lock", "w") as k:
    fcntl.flock(k, fcntl.LOCK_EX); g = D + "/yoyaku.json"; r = json.load(open(g)) if os.path.exists(g) else {}
    n = sum(l.split()[-1] == "run" for l in open(D + "/yonda.txt")) if os.path.exists(D + "/yonda.txt") else 0
    if hashiri and os.path.exists(D + "/kagiri") and n >= int(open(D + "/kagiri").read()): print(f"{a[1]}: NO (day would reach 999.0 > 191.5 core-hours)"); print(f"{a[1]}: not started"); sys.exit(5)
    r[a[1]] = [a[2], a[3]]; json.dump(r, open(g, "w")); open(D + "/yonda.txt", "a").write(" ".join([*a[1:4], a[-1]]) + "\n")
    open(D + "/douji.txt", "a").write(f"{len(r)} {sum(float(v[1]) for v in r.values())}\n")
print(f"{a[1]}: yes (nise)", flush=True)
try: sys.exit(subprocess.call(a[5:]))
finally:
    with open(D + "/lock", "w") as k: fcntl.flock(k, fcntl.LOCK_EX); g = D + "/yoyaku.json"; r = json.load(open(g)); r.pop(a[1], None); json.dump(r, open(g, "w"))
'''
def ba(name, **c):
    d = f"{T}/nise/{name}"; os.makedirs(d + "/daicho"); oku(d + "/fake.py", FAKE); oku(d + "/nise.json", json.dumps(dict(byou=20., kotei=DAI + "/kotei980.json", **c)))
    oku(d + "/go.sh", f'"$PYTHON" {d}/fake.py "$@"\nexit $?\n'); oku(d + "/daicho/daicho.py", DAICHO); oku(d + "/daicho/daicho.sh", f'exec {sys.executable} -I {d}/daicho/daicho.py {T} {d}/daicho "$@"\n')
    def go(*a):
        p = subprocess.run([sys.executable, "-B", DAI + "/s45980.py", d + "/out", "--dan", "5", "--dan1", D + "/1", "--dan2", D + "/2", "--ledger", d + "/daicho/daicho.sh", "--go", d + "/go.sh", "--shiken", "--mihari", ".2", "--mita", "1000000000", *a], env=dict(os.environ, NISE=d + "/nise.json"), capture_output=True, text=True, timeout=600)
        f = d + "/out/deguchi.json"; return p.returncode, p.stdout + p.stderr, json.load(open(f)) if os.path.exists(f) else {}
    return d, go
def yomu(f): return [l.split() for l in open(f)] if os.path.exists(f) else []
def pid(d, w): return [q[2] for q in yomu(d + "/nise.json.pid") if q[1] == w]
def douji(d): L = yomu(d + "/daicho/douji.txt"); return max(int(q[0]) for q in L), max(float(q[1]) for q in L)
gyou = lambda t: [l.split("：", 1)[1] for l in t.splitlines() if "へ 1 行" in l]
# ---- 偽物が使われている事
d, go = ba("nise"); p = subprocess.run(["bash", d + "/daicho/daicho.sh", "run", "x", "1", "1", "--", "bash", DAI + "/go980.sh", "x", "run"], capture_output=True, text=True)
row("偽の台帳は、偽物のほか（写しの木の go980.sh）を起こさない", p.returncode == 9 and not os.path.exists(d + "/daicho/yoyaku.json"), p.stdout + p.stderr)
# ---- 上限の本数で、6 本を 1 度ずつ
d, go = ba("zenbu", neru=8); r, t, q = go("-j", str(J)); y = yomu(d + "/daicho/yonda.txt")
row(f"-j {J}：6 本とも済み。走り・門は 6 本を 1 度ずつ", r == 0 and sorted(q.get("sumi", [])) == sorted(NA) and sorted(pid(d, "run")) == sorted(NA) and sorted(pid(d, "gate")) == sorted(NA) and not q["NOT_RUN"], t[-600:])
row(f"  同時の予約は {J} 本・{J*S.GB} GB まで上がる", douji(d) == (J, float(J*S.GB)), str(douji(d)))
row(f"  台帳に取る量：走り 18.4 コア時間・{S.GB} GB、門 0.8", sorted({(x[1], x[2], x[3]) for x in y if x[3] in ("run", "gate")}) == sorted({("18.4", str(S.GB), "run"), ("0.8", str(S.GB), "gate")}), str(y))
row("  全部の子に、1 本ごとの上限 12 GB", all(int(x[3]) == 12*2**30 for x in yomu(d + "/nise.json.pid")))
n = len(pid(d, "run")); r, t, q = go("-j", str(J)); row("  もう 1 度流しても、何も流し直さない", r == 0 and len(pid(d, "run")) == n, t[-400:])
r, t, q = go("-j", str(J + 1)); row(f"外れる例：-j {J + 1} は受けない", r == 2 and "invalid choice" in t, t[-300:])
# ---- 日の線に当たった時（走りの予約を 4 本で断る）
d, go = ba("sen", neru=8); oku(d + "/daicho/kagiri", "4"); r, t, q = go("-j", str(J)); ran = pid(d, "run"); rest = sorted(set(NA) - set(ran))
row("日の線：4 本が始まり、残り 2 本は始めない（符号 5）", r == 5 and len(ran) == 4 and len(rest) == 2 and "台帳が断った" in str(q.get("matsu")), str(q.get("matsu")) + t[-600:])
row("  流れていた 4 本は、門まで終わって済み。外れ・止めは無い", sorted(q["sumi"]) == sorted(ran) and sorted(pid(d, "gate")) == sorted(ran) and not q["hazure"] and not q["tometa_kami"], str(q))
row("  渡す行（断りごとに 1 行。名は重なり得る）：名を合わせると残りの 2 本だけ、止まった本 無し", sorted({x for l in gyou(t) for x in l.split("始まらない本 ")[1].split("・")}) == rest and all("止まった本 無し" in l for l in gyou(t)), str(gyou(t)))
os.remove(d + "/daicho/kagiri"); r, t, q = go("-j", str(J))
row("  線が空いた後の同じ命令で、残り 2 本だけが流れて 6 本済み（済みの 4 本は流し直さない）", r == 0 and sorted(q["sumi"]) == sorted(NA) and sorted(pid(d, "run")) == sorted(NA) and sorted(pid(d, "run")[4:]) == rest, t[-600:])
print(f"{NO[0]} rows, {len(BAD)} bad" + (": " + "; ".join(BAD) if BAD else "")); sys.exit(bool(BAD))
