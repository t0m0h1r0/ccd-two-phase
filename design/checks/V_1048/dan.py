"""#1048 の独立の確かめ（偽の走り）。python -I -B dan.py PR の木 b6c9030a の自分の木 空の置き場
台本は、PR の試験の ADD（足す字）を当てた別の名の写し（dan980_v.py。終わりに消す）。偽の台帳・偽の走りは木の tameshi_dan980.py の物。
PR の試験と替える所：止まる訳は NaN（停止の線）、同時 3 本、道具の走りの待ち、壊れた記録を残した流し直し。"""
import sys, os, json, ast, subprocess, shutil
PR, TREE, T = map(os.path.abspath, sys.argv[1:4])
TOOL = PR + "/tools/ops/run_names.py"
DAI = TREE + "/design/checks/980_dai"
test = open(PR + "/design/checks/1046_run_names/test_run_names.py", encoding="utf-8").read()
node = next(x for x in ast.parse(test).body if isinstance(x, ast.Assign) and getattr(x.targets[0], "id", "") == "ADD")
ADD = eval(ast.get_source_segment(test, node.value), {"os": os, "TOOL": TOOL})
src = open(DAI + "/dan980.py", encoding="utf-8").read()
for a, how, b in ADD:
    assert src.count(a) == 1
    src = src.replace(a, a + b if how == "after" else b)
tam = open(DAI + "/tameshi_dan980.py", encoding="utf-8").read()
NS = {"__file__": DAI + "/tameshi_dan980.py"}
assert not os.path.exists(T) or not os.listdir(T), "空の置き場が要る"
os.makedirs(T, exist_ok=True)
argv, sys.argv = sys.argv, ["tameshi", T]
exec(compile(tam[: tam.index("assert not os.path.exists(T) or not os.listdir(T)")], "tameshi_head", "exec"), NS)
sys.argv = argv
V = DAI + "/dan980_v.py"
assert not os.path.exists(V)


def say(tag, *a):
    print(f"[{tag}]", *a, flush=True)


def run(d, *a):
    return subprocess.run([sys.executable, "-B", V, d + "/out", "--ledger", d + "/daicho.sh", "--go", d + "/go.sh", "--dougu", d + "/dougu.sh", "--shiken", *a],
                          env=dict(os.environ, NISE=d + "/nise.json", PYTHON=sys.executable, PYTHONDONTWRITEBYTECODE="1"), capture_output=True, text=True)


def show(d):
    r = subprocess.run([sys.executable, "-I", "-B", TOOL, "show", d + "/out/namae.jsonl"], capture_output=True, text=True)
    return r.returncode, r.stdout.strip()


def okuri(pr):
    return [x for x in pr.stdout.split("\n") if x.startswith("P 統括 へ")]


def keys(d):
    return sorted({k for l in open(d + "/out/namae.jsonl", encoding="utf-8") for k in json.loads(l)})


try:
    open(V, "w", encoding="utf-8").write(src)
    d1, _ = NS["ba"]("dan1")
    p = run(d1)
    say("段 1 全部", p.returncode, len(json.load(open(d1 + "/out/deguchi.json"))["sumi"]), "渡す行", len(okuri(p)), "show", show(d1)[0])
    two = ("--dan", "2", "--dan1", d1 + "/out", "-j", "3")

    d, _ = NS["ba"]("nan", nan="MA_h_36_2")
    p = run(d, *two)
    q = json.load(open(d + "/out/deguchi.json"))
    say("停止の線 -j3", p.returncode, "外れ", q["hazure"], "流していない", sorted(q["NOT_RUN"]))
    say("停止の線 渡す行", okuri(p))
    L = p.stdout.split("\n")
    i = next((i for i, x in enumerate(L) if x.startswith("P 統括 へ")), None)
    say("停止の線 行の後に終わった本の数", None if i is None else sum(x.startswith("段 2 ") and x.endswith("済み") for x in L[i:]), p.stderr[-300:])
    say("停止の線 show", show(d))
    say("停止の線 記録の欄", keys(d))

    d, _ = NS["ba"]("ctl")
    p = run(d, *two)
    say("対照 -j3", p.returncode, "済み", len(json.load(open(d + "/out/deguchi.json"))["sumi"]), "渡す行", okuri(p), "show", show(d))

    # 道具の走りの途中で台帳が断る：段 1 の 12 本は 1 本も始まらない
    w, _ = NS["ba"]("machi", kotowaru=1)
    p = run(w)
    say("道具の走りの待ち", p.returncode, "渡す行", okuri(p), "記録が在る", os.path.exists(w + "/out/namae.jsonl"), "show", show(w))

    # 前の流しの書きかけ（字の途中）が記録の終わりに残った流し直し（全部済みの OUT）
    open(d1 + "/out/namae.jsonl", "ab").write('{"utc": "x", "e": "済'.encode()[:-1])
    p = run(d1)
    say("壊れた記録で流し直し", p.returncode, (p.stderr.strip().split("\n") or [""])[-1][:80], "show", show(d1))
finally:
    if os.path.exists(V):
        os.remove(V)
