"""#1046 の試験。python test_run_names.py 空の置き場 [dan980.py の在る木]
1〜：道具だけ（本物のプロセスは、この試験が起こした物だけ）。
木を渡すと、掘りの紙の 6 節の形：n/980-dai の b6c9030a の木の写しで、偽の台帳・偽の走り（tameshi_dan980.py の物）を使い、段 2 の MA_h_36_2 だけを途中で止める。
直しの無い台本（落ちるべき形）と、下の 5 所を足した写し、対照（全部済む）を比べる。本物の台帳・gh・走りは呼ばない。木の dan980.py は書き替えて、終わりに戻す。
呼んだ側の環境と HOME は引き継がない。偽の gh などが先に当たる事を確かめ、違えば止まる（kakuri）。"""
import contextlib, io, json, os, subprocess, sys, shutil

HERE = os.path.dirname(os.path.abspath(__file__))
TOOL = os.path.abspath(HERE + "/../../../tools/ops/run_names.py")
sys.path.insert(0, os.path.dirname(TOOL))
import run_names as RN

T = os.path.abspath(sys.argv[1])
assert not os.path.exists(T) or not os.listdir(T), "空の置き場が要る"
d = T   # 5 役の場所の印の下では流さない
while True:
    if os.path.exists(os.path.join(d, ".arh-team")):
        sys.exit("置き場が 5 役の場所の下に在る。流さない")
    if os.path.dirname(d) == d:
        break
    d = os.path.dirname(d)
os.makedirs(T, exist_ok=True)
BAD, NO = [], [0]
NISE = ("gh", "git", "ssh", "scp", "curl", "wget")   # 名で呼ばれたら失敗する偽物を置く命令


def kakuri(base, ato=()):
    """子に渡す環境を一から組み、この試験の環境も同じ物に替える（呼んだ側の環境と HOME は引き継がない）。
    名で呼ぶ命令が偽物である事を確かめ、違えば止まる。ato は PATH の偽物の後ろに足す所"""
    home, nise, tmp = base + "/home", base + "/bin", base + "/tmp"
    for d in (home, nise, tmp):
        os.makedirs(d, exist_ok=True)
    for c in NISE:
        with open(f"{nise}/{c}", "w") as f:
            # 木の台本は git で差し替えた版を照らすので、木を渡した時だけ、読む 4 つを本物へ通す
            toosu = 'if [ "$1" = -C ]; then case "$3" in status|rev-parse|show|diff) exec /usr/bin/git "$@";; esac; fi\n' if c == "git" and ato else ""
            f.write(f"#!/bin/sh\n{toosu}echo nise-{c} >&2\nexit 97\n")
        os.chmod(f"{nise}/{c}", 0o700)
    env = {"PATH": os.pathsep.join([nise, *ato]), "HOME": home, "TMPDIR": tmp, "LANG": "C.UTF-8", "PYTHONDONTWRITEBYTECODE": "1",
           "OMP_NUM_THREADS": "1", "OPENBLAS_NUM_THREADS": "1", "MKL_NUM_THREADS": "1", "NUMEXPR_NUM_THREADS": "1",
           "GIT_CONFIG_NOSYSTEM": "1", "GIT_CONFIG_GLOBAL": "/dev/null", "GIT_TERMINAL_PROMPT": "0", "GIT_ALLOW_PROTOCOL": "", "GIT_OPTIONAL_LOCKS": "0"}
    os.environ.clear()
    os.environ.update(env)
    code = f"import json, os, shutil; print(json.dumps([dict(os.environ), {{c: shutil.which(c) for c in {NISE!r}}}]))"
    r = subprocess.run([sys.executable, "-I", "-c", code], env=env, capture_output=True, text=True)
    got, which = json.loads(r.stdout) if r.returncode == 0 else ({}, {})
    if any(got.get(k) != v for k, v in env.items()) or set(got) - set(env) - {"LC_CTYPE"} or which != {c: f"{nise}/{c}" for c in NISE} or os.listdir(home):
        sys.exit("隔離が確かめられない（子の環境・HOME・命令の場所）。残りは流さない")
    for c in NISE:   # 場所が偽物と分かった後で、名で呼ぶ
        p = subprocess.run([c, "--version"], env=env, capture_output=True, text=True)
        if (p.returncode, p.stderr) != (97, f"nise-{c}\n"):
            sys.exit(f"隔離が確かめられない（{c} が偽物でない）。残りは流さない")
    print("隔離の確かめ：子の環境と HOME は空の置き場の物。偽物：" + "・".join(NISE), flush=True)
    return env


ENV = kakuri(T + "/kakuri")


def row(what, ok, more=""):
    NO[0] += 1
    print("ok " if ok else "BAD", f"{NO[0]:2d}", what, "" if ok else more, flush=True)
    ok or BAD.append(what)


def show(p):
    r = subprocess.run([sys.executable, "-I", TOOL, "show", p], capture_output=True, text=True, env=ENV)
    return r.returncode, r.stdout


K = {"M4": ["a", "b", "c"], "S": ["d", "e"]}
p = T + "/u.jsonl"
n = RN.Namae(p, K, "P 統括")
n.hajime("a"); n.sumi("a"); n.hajime("b"); n.hajime("d")
r, o = show(p)
row("対照：途中の走りは 予定・済み・走行中 が名で並び、渡す行は無い（符号 0）", r == 0 and "予定（2）：c・e" in o and "済み（1）：a" in o and "走行中（2）：b・d" in o and "へ 1 行" not in o, o)
lines = n.tome(["M4"], tomatta=["b"])
r, o = show(p)
row("落ちるべき形：組を止めた時点で、組・止まった本・始めない本・渡し先の 1 行。ほかの組は載らない", len(lines) == 1 and "組 M4｜止まった本 b｜始まらない本 c" in lines[0] and lines[0].startswith("P 統括 へ") and r == 4 and "走行中（1）：d" in o and "組 S" not in o, o)
row("同じ組をもう一度止めても、同じ行をくり返し出さない", n.tome(["M4"]) == [])
n.sumi("d"); n.hajimenai(["e"]); r, o = show(p)
row("台帳などの待ちで始まらない本も、名で渡す", r == 4 and "組 S｜止まった本 無し｜始まらない本 e" in o, o)
n2 = RN.Namae(p, K, "P 統括"); n2.hajime("e"); n2.sumi("e"); r, o = show(p)
row("流し直し：前の状態が残り、後で始まった本は始めないから外れる", "組 S" not in o and "済み（3）：a・d・e" in o and "組 M4" in o, o)
q = T + "/c.jsonl"
m = RN.Namae(q, K, "P 統括")
for x in "abcde":
    m.hajime(x); m.sumi(x)
r, o = show(q)
row("対照：全部済めば、何も鳴らない（符号 0、台本が終わった後でも）", r == 0 and "へ 1 行" not in o and "済み（5）" in o, o)
q = T + "/dead.jsonl"
code = f"import sys; sys.path.insert(0, {os.path.dirname(TOOL)!r}); import run_names as R; n = R.Namae({q!r}, {{'M4': ['a', 'b']}}, 'P 統括'); n.hajime('a')"
subprocess.run([sys.executable, "-I", "-c", code], check=True, env=ENV)
r, o = show(q)
row("台本のプロセスが居なくなれば、走行中だった本は止まった、残りは名を出して鳴る", r == 4 and "止まった（1）：a" in o and "始まっていない本が在る（b）" in o, o)
with open(q, "a") as f:
    f.write('{"e": "済み", "na')
r2, o2 = show(q)
n3 = RN.Namae(q, {"M4": ["a", "b"]}, "P 統括"); n3.sumi("a"); r3, o3 = show(q)
row("書きかけの行は飛ばすが数えて鳴り、次の行はつながらない", r2 == 4 and "読めない行が 1 行" in o2 and r3 == 4 and "済み（1）：a" in o3 and "読めない行が 1 行" in o3, o2 + o3)
with open(q, "ab") as f:
    f.write('{"e": "済み", "names": ["'.encode() + "止".encode()[:2])
with open(q, "ab") as f:
    f.write(b'\n[1]\n{"e": "x"}\n')
n3.sumi("b"); r, o = show(q)
row("字の途中で切れた行・辞書でない行が在っても読め、次の行も書ける", r == 4 and "済み（2）：a・b" in o and "読めない行が 3 行" in o, o)

# 落ちた後の流し直し（D）と二重の起動（E）：前の台本の「走行中」を隠さない
def dead_then(path):
    code = f"import sys; sys.path.insert(0, {os.path.dirname(TOOL)!r}); import run_names as R; n = R.Namae({path!r}, {{'M4': ['m1', 'm2', 'm3']}}, 'P 統括'); n.hajime('m1')"
    subprocess.run([sys.executable, "-I", "-c", code], check=True, env=ENV)
    return RN.Namae(path, {"M4": ["m1", "m2", "m3"]}, "P 統括")
q = T + "/d.jsonl"; m = dead_then(q); r, o = show(q)
row("流し直し・二重の起動：前の台本の走行中は、生きた台本が在っても止まったに数えて鳴る", r == 4 and "止まった（1）：m1" in o and "走行中（0）" in o, o)
lines = m.tome(["M4"])
row("その組を止めた時の行に、前の台本の本が「止まった」で載り、行は記録にも残る", len(lines) == 1 and "止まった本 m1｜始まらない本 m2・m3" in lines[0] and lines[0] in open(q, encoding="utf-8").read(), str(lines))
q = T + "/d2.jsonl"; m = dead_then(q); m.hajime("m1"); r, o = show(q)
row("対照：流し直しがその本を流し始めれば、走行中に戻る", r == 0 and "走行中（1）：m1" in o, o)
m.sumi("m1"); m.hajime("m2"); got = m.hajimenai(["m1", "m3"], tori=["m2"])
row("hajime の後で始められなかった本（tori）は始めないに移る。ほかの走行中は移さない", len(got) == 1 and "始まらない本 m2・m3" in got[0], str(got))
q = T + "/j.jsonl"; m = RN.Namae(q, {"M4": ["a", "b"], "S": ["c"]}, "P 統括"); m.hajime("a"); got = m.tome(["S"], tomatta=["a"]); RN.Namae(q, {"M4": ["b"]}, "P 統括"); r, o = show(q)
row("別の組の止まった本も行に出る。流し直しで名を減らしても、前の名は消えない", len(got) == 2 and "止まった（1）：a" in o and r == 4, o + str(got))
bad = 0
for k, to in (({}, "P"), ({"M4": []}, "P"), ({"M4": ["a"]}, " "), ({"M4": ["a"], "S": ["a"]}, "P")):
    try:
        RN.Namae(T + "/e.jsonl", k, to)
    except ValueError:
        bad += 1
try:
    n.sumi("zz")
except ValueError:
    bad += 1
row("本の名・渡し先が欠けた形と、予定に無い名は断る。記録が無ければ符号 2", bad == 5 and not os.path.exists(T + "/e.jsonl") and show(T + "/nai")[0] == 2)

# 段 2：PID の使い回しと、居るか確かめられない形
def kaeru(name, **kae):
    """生きたこの台本の走行中の行の欄を替える（None は欄を消す）"""
    q = T + f"/{name}.jsonl"; m = RN.Namae(q, {"M4": ["a", "b"]}, "P 統括"); m.hajime("a")
    rows = [json.loads(x) for x in open(q, encoding="utf-8")]
    for k, v in kae.items():
        rows[-1].pop(k) if v is None else rows[-1].update({k: v})
    open(q, "w", encoding="utf-8").writelines(json.dumps(x, ensure_ascii=False) + "\n" for x in rows)
    return show(q)


r, o = kaeru("onaji")
row("対照：欄を替えなければ走行中で鳴らない", r == 0 and "走行中（1）：a" in o and "分からない" not in o, o)
r, o = kaeru("tsukai", start="1")
row("PID の使い回し（同じ PID で始まりの刻みが違う）は、止まった疑いに数える", r == 4 and "止まった（1）：a" in o and "止まった疑い" in o, o)
r, o = kaeru("boot", boot="x", ns=None, start=None)
row("起動が違う（boot_id）：ほかの欄に依らず居ない", r == 4 and "止まった（1）：a" in o, o)
r, o = kaeru("init", init="1x", ns="pid:[1]")
row("起動が違う（/proc/1 の刻み。入れ物の再起動）：名前空間が違っても、先に印を見て居ない", r == 4 and "止まった（1）：a" in o and "分からない" not in o, o)
r, o = kaeru("onajikido")
row("同じ起動で処理が居れば、数えない", r == 0 and "走行中（1）：a" in o, o)
r, o = kaeru("noin", init=None)
row("起動の印が行に無ければ「分からない」", r == 4 and "分からない" in o and "止まった（0）" in o, o)
q = T + "/furui.jsonl"; m = RN.Namae(q, {"M4": ["a", "b"]}, "P 統括"); m.hajime("a")
rows = [{k: v for k, v in json.loads(x).items() if k not in ("boot", "init", "ns")} for x in open(q, encoding="utf-8")]
open(q, "w", encoding="utf-8").writelines(json.dumps(x, ensure_ascii=False) + "\n" for x in rows)
r, o = show(q)
watasu = [x for x in o.splitlines() if x.startswith("P 統括 へ 1 行")]
row("起動の印が無い前の版の記録でも、show は走行中と未開始の両方で渡し先へ 1 行を出す", r == 4 and len(watasu) == 2 and "（a）" in watasu[1] and "（b）" in watasu[0], o)
q = T + "/nagashi.jsonl"; m = RN.Namae(q, {"M4": ["a"], "S": ["b"]}, "P 統括"); m.hajime("a")
rows = [{k: v for k, v in json.loads(x).items() if k not in ("boot", "init", "ns")} for x in open(q, encoding="utf-8")]
open(q, "w", encoding="utf-8").writelines(json.dumps(x, ensure_ascii=False) + "\n" for x in rows)
yonda = os.path.getsize(q)
m = RN.Namae(q, {"M4": ["a"], "S": ["b"]}, "P 統括")
buf = io.StringIO()
with contextlib.redirect_stdout(buf):
    r = RN.matsu(q, yonda, 60, kankaku=0.05, uchikiri=1)
o = buf.getvalue()
row("流し直した台本が生きていても、matsu は前の版の走行中の本を渡し先へ出して 4", r == 4 and any(x.startswith("P 統括 へ 1 行") and "（a）" in x for x in o.splitlines()), o)
with contextlib.redirect_stdout(io.StringIO()):
    lines = m.tome(["M4"])
    nido = m.tome(["M4"])
row("流し直した台本の tome は、前の版の走行中の本を名で渡す（2 度目は出さない）", len(lines) == 1 and "止まったか分からない本 a" in lines[0] and nido == [], str(lines))
m = RN._watashi()
row("起動の印の値は、show の画面に出ない", all(str(m[k]) not in o and str(m[k]) not in kaeru("deta", start="1")[1] for k in ("boot", "ns")), "")
for name, kae in (("ns", dict(ns="pid:[1]")), ("nostart", dict(start=None)), ("noboot", dict(boot=None)), ("nons", dict(ns=None)), ("nopid", dict(pid=None)), ("yomenai", dict(pid="x"))):
    r, o = kaeru(name, **kae)
    row(f"確かめられない形（{name}）は「分からない」と出して鳴り、止まったに数えない", r == 4 and "分からない" in o and "走行中（1）：a" in o and "止まった（0）" in o, o)

# ---- 掘りの紙の 6 節の形
# 台本に足す 5 所（b6c9030a の字の後ろ・前に足すだけ。これからの台本に入れる時も同じ形）
ADD = [
    ("import sys, os, json, math, time, hashlib, subprocess, threading, argparse, concurrent.futures as cf\n", "after", f"sys.path.append({os.path.dirname(TOOL)!r}); import run_names as RN\n"),
    # 1 本目の前（道具の走りの前）に予定を書く
    ("    def main(s):\n        if s.o.yotei:\n            for n in DOUGU:", "replace",
     "    def yotei_wo_kaku(s):\n        s.namae = RN.Namae(s.out + '/namae.jsonl', {q: [x for x in s.DAN if kami(x) == q] for q in dict.fromkeys(map(kami, s.DAN))}, 'P 統括')\n    def main(s):\n        if s.o.yotei:\n            for n in DOUGU:"),
    ("        try: s.mae(); s.hanji([s.dougu(n) for n in DOUGU])\n", "replace", "        s.yotei_wo_kaku()\n        try: s.mae(); s.hanji([s.dougu(n) for n in DOUGU])\n"),
    ("        except Tomeru as e: s.wait = str(e); s.write(nani=\"道具の走り\", kekka=\"始めない\", wake=s.wait)\n", "replace",
     "        except Tomeru as e: s.wait = str(e); s.write(nani=\"道具の走り\", kekka=\"始めない\", wake=s.wait); s.namae.hajimenai(s.DAN)\n"),
    ("            t = sum(map(s.mit, s.DAN)); print(f\"見積もり：{t:.0f} コア時間、同時 {s.o.j} 本で約 {t/s.o.j:.0f} 時間・{s.o.j*s.gb} GB まで。段 1 ＋ 段 2 の見込み {s.yosou()['dan12']:.0f}（線 210）\"); return 0\n", "after", "        s.yotei_wo_kaku()\n"),
    # 飛ばす所
    ("        if os.path.exists(f): s.rec[name] = \"済み\"; return\n        if k in s.stop or s.wait: return\n", "replace",
     "        if os.path.exists(f): s.rec[name] = \"済み\"; s.namae.sumi(name); return\n        if k in s.stop or s.wait: s.namae.tome([k]) if k in s.stop else s.namae.hajimenai([name]); return\n"),
    # 「止まったかを見る」と hajime を、同じ鍵の中で
    ("        try:\n            s.mae(); t, mon = now(), 0.; ", "replace",
     "        try:\n            s.mae()\n            with s.namae.lock:\n                if k in s.stop: return\n                if s.wait: s.namae.hajimenai([name]); return\n                s.namae.hajime(name)\n            t, mon = now(), 0.; "),
    ("        except Tomeru as e: s.wait = str(e); s.write(nani=s.NANI, name=name, kekka=\"始めない\", wake=s.wait); return\n", "replace",
     "        except Tomeru as e: s.wait = str(e); s.write(nani=s.NANI, name=name, kekka=\"始めない\", wake=s.wait); s.namae.hajimenai([x for x in s.DAN if x not in s.rec], tori=[name]); return\n"),
    ("s.rec[name] = \"外れ\"; s.write(nani=s.NANI, name=name, kekka=\"外れ\", wake=\"・\".join(bad), hajime=t); return\n", "replace",
     "s.rec[name] = \"外れ\"; s.write(nani=s.NANI, name=name, kekka=\"外れ\", wake=\"・\".join(bad), hajime=t); s.namae.tome([k], tomatta=[name]); return\n"),
    ("s.rec[name] = \"済み\"; s.write(nani=s.NANI, kekka=\"済み\", **o)\n", "replace", "s.rec[name] = \"済み\"; s.namae.sumi(name); s.write(nani=s.NANI, kekka=\"済み\", **o)\n"),
]

if len(sys.argv) > 2:
    DAI = os.path.abspath(sys.argv[2]) + "/design/checks/980_dai"
    ORIG = open(DAI + "/dan980.py", encoding="utf-8").read()
    src = ORIG
    for a, how, b in ADD:
        assert src.count(a) == 1, ("台本の字が違う", a[:60])
        src = src.replace(a, a + b if how == "after" else b)
    tam = open(DAI + "/tameshi_dan980.py", encoding="utf-8").read()
    head = tam[: tam.index('assert not os.path.exists(T) or not os.listdir(T)')]
    # 木の台本は道具を名で呼び得るので、偽物の後ろに仮想環境と OS の道を足して、確かめ直す
    ENV = kakuri(T + "/kakuri", (os.path.dirname(sys.executable), "/usr/bin", "/bin"))
    NS = {"__file__": DAI + "/tameshi_dan980.py"}
    argv, sys.argv = sys.argv, ["tameshi", T + "/dai"]
    os.makedirs(T + "/dai")
    exec(compile(head, "tameshi_head", "exec"), NS)
    sys.argv = argv

    def dan(name, dan1=None, j=1, **c):
        d, go = NS["ba"](name, **c)
        a = () if dan1 is None else ("--dan", "2", "--dan1", dan1)
        a += ("-j", str(j))
        pr = go(*a)
        out = open(d + "/out/deguchi.jsonl", encoding="utf-8").read()
        return d, pr, json.load(open(d + "/out/deguchi.json")), out

    try:
        d1, pr, q1, _ = dan("dan1")
        row("偽の段 1 が全部済む（段 2 の入口）", pr.returncode == 0 and len(q1["sumi"]) == 12, pr.stdout[-300:] + pr.stderr[-600:])
        nokori = ["MA_l_36_3", "MA_h_36_3", "MC_l_36_1", "MC_h_36_1"]
        d, pr, q, out = dan("mae", d1 + "/out", shinu="MA_h_36_2")
        row("直しの無い台本：始めない 4 本の名が、画面の途中の行にも出口の行にも出ない（落ちるべき形）", q["hazure"] == ["MA_h_36_2"] and sorted(q["NOT_RUN"]) == sorted(nokori) and not any(x in out or x in pr.stdout for x in nokori), pr.stdout[-600:])
        ctl0 = dan("ctl0", d1 + "/out")
        open(DAI + "/dan980.py", "w", encoding="utf-8").write(src)
        d, pr, q, out = dan("ato", d1 + "/out", shinu="MA_h_36_2")
        L = pr.stdout.split("\n")
        row("渡す行は 1 度だけ（飛ばす本の数だけくり返さない）", sum(x.startswith("P 統括 へ") for x in L) == 1, pr.stdout[-900:])
        hit = [i for i, x in enumerate(L) if x.startswith("P 統括 へ") and "組 M4｜止まった本 MA_h_36_2｜始まらない本 " + "・".join(nokori) in x]
        later = [i for i, x in enumerate(L) if x.startswith("段 2 S2_") and x.endswith("済み")]
        row("足した台本：止まった直後に 4 本の名と渡し先の行が出る（ほかの組の残りより前）。流す本と結果は同じ", pr.returncode == 4 and bool(hit) and bool(later) and hit[0] < later[-1] and q["hazure"] == ["MA_h_36_2"] and sorted(q["NOT_RUN"]) == sorted(nokori), pr.stdout[-900:] + pr.stderr[-600:])
        r, o = show(d + "/out/namae.jsonl")
        row("show：止まった 1、始めない 4、済み 11、符号 4", r == 4 and "止まった（1）：MA_h_36_2" in o and "始めない（4）" in o and "済み（11）" in o and "走行中（0）" in o, o)
        d, pr, q, out = dan("ctl1", d1 + "/out")
        r, o = show(d + "/out/namae.jsonl")
        row("対照（全部済む）：渡す行は出ず、済んだ本は直しの無い台本と同じ、show は符号 0", pr.returncode == 0 == ctl0[1].returncode and q["sumi"] == ctl0[2]["sumi"] and "へ 1 行" not in pr.stdout and r == 0 and "済み（16）" in o, pr.stdout[-600:] + pr.stderr[-600:] + o)
        # 同時 3 本：渡す行の名は、実際に流れなかった本と同じ
        for n3_, c3 in (("j3", dict(shinu="MA_h_36_2")), ("j3b", dict(shinu="MA_h_36_1"))):
            d, pr, q, out = dan(n3_, d1 + "/out", j=3, **c3)
            r, o = show(d + "/out/namae.jsonl")
            named = set()
            for x in pr.stdout.split("\n"):
                if x.startswith("P 統括 へ"):
                    v = x.split("始まらない本 ")[1]
                    named |= set() if v == "無し" else set(v.split("・"))
            row(f"同時 3 本（{c3['shinu']} を止める）：始まらないと渡した名と show が、出口の NOT RUN と同じ", named == set(q["NOT_RUN"]) and f"始めない（{len(q['NOT_RUN'])}）" in o and "走行中（0）" in o, pr.stdout[-900:] + o)
        # n1：鍵の中で待ちに当たった本（ほかの本が待ちを立てた後）も、渡す行に名が出る
        a = "            s.mae()\n            with s.namae.lock:\n"
        assert src.count(a) == 1
        open(DAI + "/dan980.py", "w", encoding="utf-8").write(src.replace(a, "            s.mae()\n            if name == 'MA_l_36_2': s.wait = 'shiken：ここで待ち'\n            with s.namae.lock:\n"))
        d, pr, q, out = dan("kagimae", d1 + "/out")
        r, o = show(d + "/out/namae.jsonl")
        named = set()
        for x in pr.stdout.split("\n"):
            if x.startswith("P 統括 へ"):
                v = x.split("始まらない本 ")[1]
                named |= set() if v == "無し" else set(v.split("・"))
        row("鍵の中で待ちに当たった本も、渡した名に入る（出口の NOT RUN と同じ）", pr.returncode == 5 and "MA_l_36_2" in named and named == set(q["NOT_RUN"]), pr.stdout[-900:] + pr.stderr[-600:] + o)
        open(DAI + "/dan980.py", "w", encoding="utf-8").write(src)
        d, go = NS["ba"]("dmachi", kotowaru=1)
        pr = go()
        r, o = show(d + "/out/namae.jsonl")
        row("道具の走りの途中の待ち：12 本が始まらない行が出る", pr.returncode == 5 and r == 4 and "始めない（12）" in o and "P 統括 へ" in pr.stdout, pr.stdout[-600:] + pr.stderr[-600:] + o)
    finally:
        open(DAI + "/dan980.py", "w", encoding="utf-8").write(ORIG)
        shutil.rmtree(T + "/dai", ignore_errors=True)

print(f"{NO[0]} rows, {len(BAD)} bad")
sys.exit(bool(BAD))
