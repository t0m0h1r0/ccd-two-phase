"""#1048 の独立の確かめ（道具だけ）。python -I -B tool.py PR の木 空の置き場
道具は PR の tools/ops/run_names.py。起こすのは、この試しの python の子だけ。出るのは事実の行で、合否は紙で読む。"""
import sys, os, json, subprocess, hashlib
PR, T = map(os.path.abspath, sys.argv[1:3])
TOOL = PR + "/tools/ops/run_names.py"
sys.path.append(os.path.dirname(TOOL))
import run_names as RN
assert not os.path.exists(T) or not os.listdir(T), "空の置き場が要る"
os.makedirs(T, exist_ok=True)


def show(p):
    r = subprocess.run([sys.executable, "-I", "-B", TOOL, "show", p], capture_output=True, text=True)
    return r.returncode, (r.stdout + r.stderr[-200:]).strip()


def say(tag, *a):
    print(f"[{tag}]", *a, flush=True)


def ko(q, body):
    """別のプロセスで道具を使い、終わり（台本が落ちた形）まで"""
    code = f"import sys,os; sys.path.append({os.path.dirname(TOOL)!r}); import run_names as R\n" + body.replace("Q", repr(q))
    subprocess.run([sys.executable, "-I", "-B", "-c", code], check=True, capture_output=True)


def snap():
    return {f: (os.stat(f"{T}/{f}").st_mtime_ns, hashlib.sha256(open(f"{T}/{f}", "rb").read()).hexdigest()) for f in os.listdir(T)}


K = {"M4": ["m1", "m2", "m3", "m4", "m5"], "S": ["s1"]}
TO = "P 統括"

# 起きた形：1 本が止まり、残り 4 本が始まらない。ほかの紙は流れている
p = T + "/a.jsonl"
n = RN.Namae(p, K, TO)
n.hajime("m1"); n.hajime("s1")
L = n.tome(["M4"], tomatta=["m1"])
say("A 止まった形", L, show(p))
say("A 渡す行は記録の字に在るか", "へ 1 行" in open(p, encoding="utf-8").read())
before = snap(); show(p); say("A show は何も書かない", before == snap())

# 対照：全部 done（台本が終わった後でも）
p = T + "/b.jsonl"
ko(p, "n=R.Namae(Q, {'M4':['m1','m2']}, 'P 統括')\nfor x in ('m1','m2'): n.hajime(x); n.sumi(x)")
say("B 対照", show(p))

# 走行中に落ちた（外から呼ぶ）
p = T + "/c.jsonl"
ko(p, "n=R.Namae(Q, {'M4':['m1','m2','m3']}, 'P 統括')\nn.hajime('m1')")
say("C 落ちた", show(p))

# 落ちた後の流し直し：新しい台本が生きている間の、前の「走行中」
n = RN.Namae(p, {"M4": ["m1", "m2", "m3"]}, TO)
say("D 流し直し（生きている）", show(p))
say("D 流し直しで紙を止めた時の行", n.tome(["M4"]), show(p))

# 二重の起動：1 本目が m1 を流して落ち、2 本目は生きている
p = T + "/e.jsonl"
code = f"import sys,time; sys.path.append({os.path.dirname(TOOL)!r}); import run_names as R\nn=R.Namae({p!r}, {{'M4':['m1','m2']}}, 'P 統括'); n.hajime('m1'); print('ok', flush=True); time.sleep(60)"
one = subprocess.Popen([sys.executable, "-I", "-B", "-c", code], stdout=subprocess.PIPE, text=True)
one.stdout.readline()
two = RN.Namae(p, {"M4": ["m1", "m2"]}, TO)
one.kill(); one.wait()
say("E 二重の起動、1 本目が落ちた", show(p))

# 壊れた記録
def base(name):
    p = f"{T}/{name}.jsonl"
    n = RN.Namae(p, {"M4": ["m1", "m2"]}, TO)
    n.hajime("m1")
    return p, n


def last_cut(p, at):
    b = open(p, "rb").read()
    head, last = b[:-1].rsplit(b"\n", 1)
    open(p, "wb").write(head + b"\n" + last[:at(last)])


p, n = base("f"); n.tome(["M4"], tomatta=["m1"])
b = open(p, "rb").read().split(b"\n")
b = [x[: len(x) // 3] if (b'"e": "\xe6\xad\xa2' in x or b'"e": "\xe5\xa7\x8b' in x) else x for x in b]   # 止まった・始めないの行を欠く
open(p, "wb").write(b"\n".join(b))
say("F 止まった・始めないの行が欠けた（字の境目）", show(p))

p, n = base("g"); n.sumi("m1")
last_cut(p, lambda l: l.index("済".encode()) + 1)   # 字の途中で切れた行
say("G 字の途中で切れた行", show(p))
try:
    m = RN.Namae(p, {"M4": ["m1", "m2"]}, TO)
    say("G 流し直しの始め", "通る")
    m.hajime("m2")
    say("G その後の hajime", "通る", show(p))
except Exception as e:
    say("G 流し直しの道具が投げる", type(e).__name__)

p, n = base("h")
open(p, "a").write("5\n")
say("H 辞書でない JSON の行", show(p))

open(T + "/i.jsonl", "w").close()
say("I 空の記録", show(T + "/i.jsonl"))

# 名の欠け
p = T + "/j.jsonl"
n = RN.Namae(p, {"M4": ["m1", "m2"]}, TO)
n.tome(["M4"], tomatta=["m1"])
RN.Namae(p, {"M4": ["m2"]}, TO)
say("J 流し直しで名を減らした", show(p))
n = RN.Namae(T + "/k.jsonl", K, TO)
for what, f in (("予定に無い名の tomatta", lambda: n.tome(["M4"], tomatta=["zz"])), ("予定に無い名の hajimenai", lambda: n.hajimenai(["zz"])), ("無い組の tome", lambda: n.tome(["M9"]))):
    try:
        say("J " + what, "返り", f())
    except Exception as e:
        say("J " + what, "投げる", type(e).__name__)
say("J 別の組を渡した tome(tomatta)", n.tome(["S"], tomatta=["m1"]), show(T + "/k.jsonl")[0])
