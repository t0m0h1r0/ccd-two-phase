"""#1046 の試験。python test_run_names.py 空の置き場 [dan980.py の在る木]
1〜：道具だけ（本物のプロセスは、この試験が起こした物だけ）。
木を渡すと、掘りの紙の 6 節の形：n/980-dai の b6c9030a の木の写しで、偽の台帳・偽の走り（tameshi_dan980.py の物）を使い、段 2 の MA_h_36_2 だけを途中で止める。
直しの無い台本（落ちるべき形）と、下の 5 所を足した写し、対照（全部済む）を比べる。本物の台帳・gh・走りは呼ばない。木の dan980.py は書き替えて、終わりに戻す。"""
import json, os, subprocess, sys, shutil

HERE = os.path.dirname(os.path.abspath(__file__))
TOOL = os.path.abspath(HERE + "/../../../tools/ops/run_names.py")
sys.path.insert(0, os.path.dirname(TOOL))
import run_names as RN

T = os.path.abspath(sys.argv[1])
assert not os.path.exists(T) or not os.listdir(T), "空の置き場が要る"
os.makedirs(T, exist_ok=True)
BAD, NO = [], [0]


def row(what, ok, more=""):
    NO[0] += 1
    print("ok " if ok else "BAD", f"{NO[0]:2d}", what, "" if ok else more, flush=True)
    ok or BAD.append(what)


def show(p):
    r = subprocess.run([sys.executable, "-I", TOOL, "show", p], capture_output=True, text=True)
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
subprocess.run([sys.executable, "-I", "-c", code], check=True)
r, o = show(q)
row("台本のプロセスが居なくなれば、残りの名を出して鳴る", r == 4 and "台本のプロセスが居ない" in o and "a・b" in o, o)
with open(q, "a") as f:
    f.write('{"e": "済み", "na')
r2, o2 = show(q)
n3 = RN.Namae(q, {"M4": ["a", "b"]}, "P 統括"); n3.sumi("a"); r3, o3 = show(q)
row("書きかけの行は飛ばし、次の行はつながらない", r2 == 4 and r3 == 0 and "済み（1）：a" in o3, o2 + o3)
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

# ---- 掘りの紙の 6 節の形
# 台本に足す 5 所（b6c9030a の字の後ろ・前に足すだけ。これからの台本に入れる時も同じ形）
ADD = [
    ("import sys, os, json, math, time, hashlib, subprocess, threading, argparse, concurrent.futures as cf\n", "after", f"sys.path.append({os.path.dirname(TOOL)!r}); import run_names as RN\n"),
    ("    def ippon(s, name):\n        k = kami(name); d = f\"{s.out}/{s.SUB}/{name}\"; f = d + \"/deguchi.json\"; H, Hm, gb = s.ryou(name)\n", "after",
     "        if not hasattr(s, 'namae'):\n            with s.lock:\n                if not hasattr(s, 'namae'): s.namae = RN.Namae(s.out + '/namae.jsonl', {q: [x for x in s.DAN if kami(x) == q] for q in dict.fromkeys(map(kami, s.DAN))}, 'P 統括')\n        if not os.path.exists(f) and (k in s.stop or s.wait): s.namae.tome([k]) if k in s.stop else s.namae.hajimenai([name])\n"),
    ("        if os.path.exists(f): s.rec[name] = \"済み\"; return\n", "replace", "        if os.path.exists(f): s.rec[name] = \"済み\"; s.namae.sumi(name); return\n"),
    ("        try:\n            s.mae(); t, mon = now(), 0.; ", "replace", "        try:\n            s.mae(); s.namae.hajime(name); t, mon = now(), 0.; "),
    ("        except Tomeru as e: s.wait = str(e); s.write(nani=s.NANI, name=name, kekka=\"始めない\", wake=s.wait); return\n", "replace",
     "        except Tomeru as e: s.wait = str(e); s.write(nani=s.NANI, name=name, kekka=\"始めない\", wake=s.wait); s.namae.hajimenai([x for x in s.DAN if x not in s.rec]); return\n"),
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
    NS = {"__file__": DAI + "/tameshi_dan980.py"}
    argv, sys.argv = sys.argv, ["tameshi", T + "/dai"]
    os.makedirs(T + "/dai")
    exec(compile(head, "tameshi_head", "exec"), NS)
    sys.argv = argv

    def dan(name, dan1=None, **c):
        d, go = NS["ba"](name, **c)
        a = () if dan1 is None else ("--dan", "2", "--dan1", dan1)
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
    finally:
        open(DAI + "/dan980.py", "w", encoding="utf-8").write(ORIG)
        shutil.rmtree(T + "/dai", ignore_errors=True)

print(f"{NO[0]} rows, {len(BAD)} bad")
sys.exit(bool(BAD))
