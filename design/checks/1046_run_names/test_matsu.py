"""#1046 案 A（okosu・matsu）の試験。python3 -I test_matsu.py
偽の走り（下の FAKE）と偽の台帳（下の DAICHO）だけ。本物の台帳・gh・走りは呼ばない（子の PATH は偽の gh などの置き場だけ）。
呼んだ側の環境と HOME は引き継がない。偽物である事を先に確かめ、違えば止まる（kakuri）。
置き場は一時の場所に作って消す。止めるのは、この試験が起こしたプロセスだけ（PID と始まりの刻みで）。
①〜⑥は票の「残る場所」の 6 つ。偽の走りは、置き場の番号つきの指示（sumi 名 ／ hajime 名 ／ die 名 ／ end）を順に行う。"""
import json, os, shlex, shutil, signal, subprocess, sys, tempfile, time

sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
TOOL = os.path.abspath(HERE + "/../../../tools/ops/run_names.py")
sys.path.insert(0, os.path.dirname(TOOL))
import run_names as RN

M4 = [f"m{i}" for i in range(1, 6)]
S = [f"s{i}" for i in range(1, 12)]
ALL = M4 + S
FAKE = f"""import os, signal, subprocess, sys, time
sys.dont_write_bytecode = True
sys.path.insert(0, {os.path.dirname(TOOL)!r})
import run_names as R
rec, sashizu, saisho = sys.argv[1], sys.argv[2], sys.argv[3]
open(sashizu + "/tool", "w").write(R.__file__)
n = R.Namae(rec, {{"M4": {M4!r}, "S": {S!r}}}, "P 統括")
for x in saisho.split(",") if saisho != "-" else ():
    n.hajime(x)
open(sashizu + "/ready", "w").close()
i = 0
while True:
    f = sashizu + f"/{{i}}"
    if not os.path.exists(f):
        time.sleep(0.05); continue
    w = open(f).read().split(); i += 1
    if w[0] == "end":
        break
    if w[0] == "die":
        r = subprocess.run([sys.executable, "-I", "-c", "import os, signal; os.kill(os.getpid(), signal.SIGKILL)"])
        assert r.returncode != 0
        n.tome(["M4" if w[1].startswith("m") else "S"], tomatta=[w[1]])
    else:
        getattr(n, w[0])(w[1])
"""
DAICHO = """import subprocess, sys
i = sys.argv.index("--")
open(__file__ + ".used", "a").write(" ".join(sys.argv[1:3]) + "\\n")
sys.exit(subprocess.run(sys.argv[i + 1:]).returncode)
"""
T = tempfile.mkdtemp(prefix="t1046-")
_d = T   # 5 役の場所の印の下では流さない（偽の「止まった」本の道が、本物の一覧に足されるので）
while True:
    if os.path.exists(os.path.join(_d, ".arh-team")):
        os.rmdir(T)
        sys.exit("置き場が 5 役の場所の下に在る。流さない")
    if os.path.dirname(_d) == _d:
        break
    _d = os.path.dirname(_d)
ENV = None   # main の始めに kakuri で組む
BAD, NO, MINE, PROCS = [], [0], {}, []
NISE = ("gh", "git", "ssh", "scp", "curl", "wget")   # 名で呼ばれたら失敗する偽物を置く命令


def kakuri(base):
    """子に渡す環境を一から組み、この試験の環境も同じ物に替える（呼んだ側の環境と HOME は引き継がない）。
    名で呼ぶ命令が偽物である事を確かめ、違えば止まる"""
    home, nise, tmp = base + "/home", base + "/bin", base + "/tmp"
    for d in (home, nise, tmp):
        os.makedirs(d, exist_ok=True)
    for c in NISE:
        with open(f"{nise}/{c}", "w") as f:
            f.write(f"#!/bin/sh\necho nise-{c} >&2\nexit 97\n")
        os.chmod(f"{nise}/{c}", 0o700)
    env = {"PATH": nise, "HOME": home, "TMPDIR": tmp, "LANG": "C.UTF-8", "PYTHONDONTWRITEBYTECODE": "1",
           "OMP_NUM_THREADS": "1", "OPENBLAS_NUM_THREADS": "1", "MKL_NUM_THREADS": "1", "NUMEXPR_NUM_THREADS": "1"}
    os.environ.clear()
    os.environ.update(env)
    code = f"import json, os, shutil; print(json.dumps([dict(os.environ), {{c: shutil.which(c) for c in {NISE!r}}}]))"
    r = subprocess.run([sys.executable, "-I", "-c", code], env=env, capture_output=True, text=True, timeout=20)
    got, which = json.loads(r.stdout) if r.returncode == 0 else ({}, {})
    if any(got.get(k) != v for k, v in env.items()) or set(got) - set(env) - {"LC_CTYPE"} or which != {c: f"{nise}/{c}" for c in NISE} or os.listdir(home):
        sys.exit("隔離が確かめられない（子の環境・HOME・命令の場所）。残りは流さない")
    for c in NISE:   # 場所が偽物と分かった後で、名で呼ぶ
        p = subprocess.run([c, "--version"], env=env, capture_output=True, text=True, timeout=20)
        if (p.returncode, p.stderr) != (97, f"nise-{c}\n"):
            sys.exit(f"隔離が確かめられない（{c} が偽物でない）。残りは流さない")
    print("隔離の確かめ：子の環境と HOME は空の置き場の物。偽物：" + "・".join(NISE), flush=True)
    return env


def row(what, ok, more=""):
    NO[0] += 1
    print("ok " if ok else "BAD", f"{NO[0]:2d}", what, "" if ok else "\n" + str(more), flush=True)
    ok or BAD.append(what)


def alive(pid):
    return pid in MINE and RN._start(pid) == MINE[pid]


def until(f, sec=20):
    end = time.monotonic() + sec
    while not f():
        assert time.monotonic() < end, "待ちが切れた"
        time.sleep(0.05)


def text(p):
    return open(p, encoding="utf-8").read() if os.path.exists(p) else ""


class Run:
    """待ちの命令を 1 つ起こす（自分の組で。出力はファイル）"""
    def __init__(self, args):
        self.out = f"{T}/out{len(PROCS)}"
        with open(self.out, "wb") as f:
            self.p = subprocess.Popen([sys.executable, "-I", TOOL, *args], stdout=f, stderr=f, env=ENV, start_new_session=True)
        PROCS.append(self.p)

    def end(self, sec=20):
        code = self.p.wait(sec)
        return code, text(self.out)


class Hashiri:
    """偽の走り 1 つ。okosu で起こす"""
    def __init__(self, name, mikomi="60", more=(), rec=None, saisho="m1,s1,s2"):
        self.d = f"{T}/{name}"
        os.makedirs(self.d)
        self.rec, self.i = rec or self.d + "/namae.jsonl", 0   # rec を渡すと、同じ記録で流し直す
        self.w = Run(["okosu", self.rec, "--mikomi", mikomi, "--kankaku", "0.2", *more, "--",
                      sys.executable, "-I", T + "/daicho.py", "run", "nise", "0", "0", "--", sys.executable, "-I", T + "/fake.py", self.rec, self.d, saisho])
        until(lambda: os.path.exists(self.d + "/ready") and "切れたら流す命令" in text(self.w.out))
        head = text(self.w.out)
        self.wrapper = int(head.split("起こした：PID ")[1].split("。")[0])
        L = head.split("\n")
        self.first = L[[i for i, x in enumerate(L) if "切れたら流す命令" in x][0] + 1]   # この待ちが切れた時の命令
        e = [json.loads(x) for x in text(self.rec).split("\n") if '"yotei"' in x][-1]
        self.pid = e["pid"]
        MINE[self.wrapper], MINE[self.pid] = RN._start(self.wrapper), e["start"]

    def say(self, *cmds):
        for c in cmds:
            with open(self.d + "/tmp", "w") as f:
                f.write(c)
            os.rename(self.d + "/tmp", f"{self.d}/{self.i}")
            self.i += 1

    def wait_line(self, state, name):
        until(lambda: any(e and e["e"] == state and name in e.get("names", []) for e in RN._events(RN._bytes(self.rec))))


def tsugi(out):
    """出力の中の次の命令を、そのまま流せる引数にする。無ければ None"""
    L = out.split("\n")
    for i, x in enumerate(L):
        if x.startswith("次に流す命令"):
            a = shlex.split(L[i + 1])
            assert a[:2] == ["python3", "-I"] and a[2] == TOOL
            return a[3:]


def uchikiri():
    """打ち切り（後ろの命令の時間の上限の手前）と、掛け直しをまたぐ 2×見込み"""
    e = Hashiri("e", more=("--uchikiri", "2"))
    code, o = e.w.end()
    first = shlex.split(e.first)[3:]
    n = tsugi(o)
    row("打ち切り（okosu の待ち）：本が流れていて台本が居れば「まだ走っている」と次の命令（符号 5）。台本は生きたまま",
        code == 5 and "まだ走っている（3）：m1・s1・s2\n" in o and "timeout: 7200000" in o and n is not None and "--uchikiri" in n and alive(e.pid), o)
    h = n[n.index("--hajimari") + 1]
    row("掛け直しの命令は、始めの出力の命令と同じ始まりの時刻を持つ", h == first[first.index("--hajimari") + 1], [first, n])
    t = time.monotonic()
    code, o = Run(n).end()
    row("打ち切り（matsu）：上限の前には終わらず、始まりの時刻を変えずに次の命令を出す", code == 5 and time.monotonic() - t >= 2 and tsugi(o)[tsugi(o).index("--hajimari") + 1] == h, o)
    e.say("sumi s1")
    e.wait_line("済み", "s1")
    code, o = Run(tsugi(o)).end()
    row("知らせが出たら、次の命令は始まりの時刻を持たない（数え直し）", code == 0 and "済み（1）：s1\n" in o and "--hajimari" not in tsugi(o), o)
    e.say("sumi m1", "sumi s2")   # 台本は居るが、流れている本が無い
    e.wait_line("済み", "s2")
    code, o = Run(["matsu", e.rec, "--yonda", str(len(RN._bytes(e.rec))), "--mikomi", "60", "--kankaku", "0.2", "--uchikiri", "1"]).end()
    row("打ち切りの時に流れている本が無くても、始まっていない本が在り台本が居れば、掛け直しの命令を出す（符号 5）", code == 5 and tsugi(o) is not None and "流れている本は無い" in o and alive(e.pid), o)
    e.say(*[f"sumi {x}" for x in M4[1:] + S[2:-1]], f"die {S[-1]}")
    e.wait_line("止まった", S[-1])
    code, o = Run(["matsu", e.rec, "--yonda", str(len(RN._bytes(e.rec))), "--mikomi", "60", "--kankaku", "0.2", "--uchikiri", "1"]).end()
    row("打ち切りの時に全部の本が済みか止まったなら、掛け直しを勧めない（符号 3）", code == 3 and tsugi(o) is None and "始まっていない本も無い" in o and alive(e.pid), o)
    e.say("end")
    until(lambda: not alive(e.pid) and not alive(e.wrapper))

    f = Hashiri("f", mikomi="3", more=("--uchikiri", "2"))   # 2×見込み＝6 秒、打ち切り 2 秒
    w, codes, outs = f.w, [], []
    t = time.monotonic()
    while w and len(codes) < 10:
        code, o = w.end()
        codes.append(code)
        outs.append(o)
        n = tsugi(o)
        w = Run(n) if n else None
    row("2×見込みは掛け直しをまたいで数える：打ち切りのくり返しの後に超えて、掛け直しの命令を出さない（符号 3）",
        codes[-1] == 3 and set(codes[:-1]) == {5} and 2 <= len(codes) - 1 <= 3 and w is None and "止まりの疑い" in outs[-1] and time.monotonic() - t < 9 and alive(f.pid), [codes, outs])
    f.say("end")
    until(lambda: not alive(f.pid) and not alive(f.wrapper))
    r1 = Run(["matsu", f.rec, "--yonda", "0", "--mikomi", "60", "--uchikiri", "7000"]).end()
    row("打ち切りの既定は 6600 秒（2 時間より 10 分短い）で、延ばせない", RN.UCHIKIRI == 6600 and r1[0] == 2 and tsugi(r1[1]) is None, r1)


AIDA = f"""import os, signal, sys, time
sys.dont_write_bytecode = True
sys.path.insert(0, {os.path.dirname(TOOL)!r})
import run_names as R
pid, start = int(sys.argv[1]), sys.argv[2]
moto, kai = R._shirase, []


def hasamu(path, yonda):
    r = moto(path, yonda)
    if r:
        kai.append(1)
        if len(kai) == 2 and R._start(pid) == start:   # 知らせを読んだ直後に、偽の走りを PID で止める
            os.kill(pid, signal.SIGKILL)
            while R._start(pid) == start:
                time.sleep(0.05)
    return r


R._shirase = hasamu
sys.exit(R.main(sys.argv[3:]))
"""


def owaraseru(h):
    h.say("end")
    until(lambda: not alive(h.pid) and not alive(h.wrapper))


def nagashinaoshi_tometa():
    """M1 の 1 つめ：組を止めて終わった記録で流し直し、その組の 1 本目の前に台本が居なくなる"""
    g = Hashiri("g1")
    g.say(*[f"sumi {x}" for x in S], "die m1", "end")
    until(lambda: not alive(g.pid) and not alive(g.wrapper))
    g.w.end()
    h = Hashiri("g2", rec=g.rec, saisho="-")
    time.sleep(0.5)
    still = h.w.p.poll() is None
    os.kill(h.pid, signal.SIGKILL)
    code, o = h.w.end()
    row("M1：止まって終わった記録の流し直しで台本が居なくなると、前の台本の本も「始まっていない」と名が出る（符号 4）",
        still and code == 4 and "始まっていない本が在る（" + "・".join(ALL) + "）" in o, o)


def nagashinaoshi_zenbu():
    """M1 の 2 つめ：全部済んだ記録で流し直し、本の前（道具の走り）の間"""
    g = Hashiri("z1")
    g.say(*[f"sumi {x}" for x in ALL], "end")
    until(lambda: not alive(g.pid) and not alive(g.wrapper))
    g.w.end()
    h = Hashiri("z2", rec=g.rec, saisho="-")
    time.sleep(1.5)
    still = h.w.p.poll() is None
    row("M1：全部済んだ記録の流し直しでは、台本が生きている間「全部済んだ」で終わらない", still, text(h.w.out))
    h.say("die m1")
    code, o = h.w.end()
    row("M1：その後の停止が届く（符号 4、次の命令を出す）", still and code == 4 and "止まった（1）：m1" in o and tsugi(o) is not None, o)
    owaraseru(h)


def yonda_ato():
    """m2：知らせを読んだ直後に台本が落ちる"""
    open(T + "/aida.py", "w").write(AIDA)
    h = Hashiri("h")
    os.killpg(h.w.p.pid, signal.SIGKILL)
    h.w.p.wait(10)
    h.say("sumi s1")
    h.wait_line("済み", "s1")
    r = subprocess.run([sys.executable, "-I", T + "/aida.py", str(h.pid), MINE[h.pid], "matsu", h.rec, "--yonda", "0", "--mikomi", "60", "--kankaku", "0.2"],
                       capture_output=True, text=True, env=ENV, timeout=20)
    n = tsugi(r.stdout)
    code, o = Run(n).end() if n else (None, "")
    row("m2：知らせを読んだ直後に台本が落ちても「台本が居ない」で黙って終わらず、次の待ちで残りの名が出る（符号 4）",
        not alive(h.pid) and r.returncode == 0 and code == 4 and "始まっていない本が在る（" in o and "m2" in o, r.stdout + o)


def nijuu():
    """m3：生きた台本の在る記録で okosu をもう一度"""
    h = Hashiri("i")
    mark = T + "/nihonme"
    open(T + "/shirushi.py", "w").write("import sys\nopen(sys.argv[1], 'w').close()\n")
    code, o = Run(["okosu", h.rec, "--mikomi", "60", "--", sys.executable, "-I", T + "/shirushi.py", mark]).end()
    row("m3：生きた台本の在る記録では 2 本目を起こさない（符号 2）", code == 2 and "生きている" in o and not os.path.exists(mark) and alive(h.pid), o)
    deta = o.split("\n")[1].split()
    row("n1：断った時に出る待ちの命令は 0 から（まだ読んでいない停止を飛ばさない）", "matsu" in deta and deta[deta.index("--yonda") + 1] == "0", o)
    owaraseru(h)


def yotei_mae():
    """m4：前の記録が在り、今の予定の行の前に待ちが切れる"""
    g = Hashiri("y1")
    owaraseru(g)
    g.w.end()
    open(T + "/nemuru.py", "w").write("import time\ntime.sleep(60)\n")
    w = Run(["okosu", g.rec, "--mikomi", "60", "--kankaku", "0.2", "--", sys.executable, "-I", T + "/nemuru.py"])
    until(lambda: "起こした：PID " in text(w.out) and "\n" in text(w.out))
    pid = int(text(w.out).split("起こした：PID ")[1].split("。")[0])
    MINE[pid] = RN._start(pid)
    time.sleep(0.5)
    os.killpg(w.p.pid, signal.SIGKILL)
    w.p.wait(10)
    o = text(w.out)
    row("m4：予定の行の前に待ちが切れても、前の台本を見る matsu の命令は出ていない", alive(pid) and " matsu /" not in o and "予定の行を待っている" in o and g.rec + ".log" in o, o)
    os.kill(pid, signal.SIGKILL)


def shirushi_nashi():
    """起動の印の無い行（前の版の行）の台本が居ない：matsu も本の名と渡す行を出す"""
    gone = subprocess.Popen([sys.executable, "-I", "-c", "pass"], env=ENV)
    gone.wait(20)
    rec = T + "/furui.jsonl"
    me = {"pid": gone.pid, "start": "1"}
    with open(rec, "w", encoding="utf-8") as f:
        for e in (dict(e="yotei", kumi={"M4": ["m1"]}, watashisaki="P 統括", **me), dict(e="走行中", names=["m1"], **me)):
            f.write(json.dumps(e, ensure_ascii=False) + "\n")
    code, o = Run(["matsu", rec, "--yonda", "0", "--mikomi", "60"]).end()
    row("起動の印の無い行の台本が居ない：「分からない」本の名と P への 1 行が出る（符号 4）",
        code == 4 and "走行中の本の台本が居るか確かめられない（m1）" in o and "P 統括 へ 1 行" in o and "止まったか分からない本が在る（m1）" in o, o)


def main():
    global ENV
    ENV = kakuri(T + "/kakuri")
    for name, body in (("fake.py", FAKE), ("daicho.py", DAICHO)):
        with open(f"{T}/{name}", "w") as f:
            f.write(body)
        if text(f"{T}/{name}") != body:
            sys.exit(f"偽物の {name} が書けていない。残りは流さない")

    a = Hashiri("a")
    row("偽物の確かめ：偽の台帳を通り、偽の走りがこの木の道具を読み、子の PATH の gh は偽物",
        text(T + "/daicho.py.used").startswith("run nise") and text(a.d + "/tool") == TOOL and shutil.which("gh", path=ENV["PATH"]) == T + "/kakuri/bin/gh")
    if BAD:
        sys.exit("偽物の確かめが外れた。残りは流さない")

    time.sleep(1.5)
    row("③ 何も変わらない間は終わらない（okosu の待ち）", a.w.p.poll() is None, text(a.w.out))

    a.say("die m1")
    code, o = a.w.end()
    row("① 16 本の中の 1 本が died：全部の終わりを待たずに終わり、止まった本と始めない 4 本の名と渡す行が出る（符号 4）",
        code == 4 and alive(a.pid) and "止まった（1）：m1\n" in o and "始めない（4）：m2・m3・m4・m5\n" in o
        and "P 統括 へ 1 行（分かったその回のうち）：組 M4｜止まった本 m1｜始まらない本 m2・m3・m4・m5" in o and tsugi(o) is not None, o)

    nxt = tsugi(o)
    a.say("sumi s1")
    a.wait_line("済み", "s1")   # 待ちが居ない間の出来事
    code, o = Run(nxt).end()
    row("⑤ 掛け直す前の出来事を落とさず、すぐ終わる。前に知らせた本はくり返さない", code == 0 and "済み（1）：s1\n" in o and "m1" not in o.split("次に流す")[0] and "へ 1 行" not in o and tsugi(o) is not None, o)
    w = Run(tsugi(o))
    time.sleep(1.5)
    still = w.p.poll() is None
    a.say("sumi s2")
    code, o = w.end()
    row("③・⑤ 掛け直した待ちも、次の出来事まで終わらない", still and code == 0 and "済み（1）：s2\n" in o, o)
    a.say("end")
    until(lambda: not alive(a.pid) and not alive(a.wrapper))

    b = Hashiri("b")
    parent = open(f"/proc/{b.wrapper}/stat").read().rsplit(")", 1)[1].split()[1]
    os.killpg(b.w.p.pid, signal.SIGKILL)   # この試験が起こした待ちの組だけ
    b.w.p.wait(10)
    time.sleep(0.5)
    row("⑥ 待ちの命令（組ごと）を止めても、起こした走りは生きる。走りは待ちの命令の子でない", alive(b.pid) and alive(b.wrapper) and int(parent) != b.w.p.pid, parent)
    b.say("sumi s1")
    b.wait_line("済み", "s1")
    code, o = Run(shlex.split(b.first)[3:]).end()
    row("⑥ 起こした直後に出た命令で待ち直せる", code == 0 and "済み（1）：s1\n" in o, o)

    w = Run(tsugi(o))
    time.sleep(1.0)
    still = w.p.poll() is None
    assert alive(b.pid)
    os.kill(b.pid, signal.SIGKILL)   # この試験が起こした偽の走りを PID で
    code, o = w.end()
    row("④ 台本を PID で殺すと終わる：走行中の本は止まった、始まっていない本の名も出る。次の命令は出さない（符号 4）",
        still and code == 4 and "止まった（2）：m1・s2\n" in o and "始まっていない本が在る（" + "・".join(M4[1:] + S[2:]) + "）" in o and tsugi(o) is None, o)

    c = Hashiri("c")
    cmds = ["sumi m1"] + [f"{h} {x}" for x in ALL[1:] for h in ("hajime", "sumi")] + ["end"]
    cmds = [x for x in cmds if x not in ("hajime s1", "hajime s2")]
    c.say(*cmds[:5])
    w, outs, codes, sent = c.w, [], [], 5
    while w:
        code, o = w.end()
        codes.append(code)
        outs.append(o)
        n = tsugi(o)
        w = Run(n) if n else None
        c.say(*cmds[sent:sent + 8])
        sent += 8
    named = [x for o in outs for line in o.split("\n") if line.startswith("済み（") for x in line.split("）：")[1].split("・")]
    every = "".join(outs)
    row("② 全部済む対照：済みの名だけ（16 本が 1 度ずつ）で、渡す行は出ず、符号はすべて 0、最後は次の命令を出さない",
        sorted(named) == sorted(ALL) and set(codes) == {0} and not any(x in every for x in ("へ 1 行", "止まった", "始めない")), [codes, outs])

    t = time.monotonic()
    r1 = Run(["matsu", T + "/nai.jsonl", "--yonda", "0", "--mikomi", "60"]).end()
    open(T + "/kara.jsonl", "w").write('{"e": "済み", "names": ["x"]}\n')
    r2 = Run(["matsu", T + "/kara.jsonl", "--yonda", "0", "--mikomi", "60"]).end()
    r3 = Run(["matsu", c.rec, "--yonda", "3", "--mikomi", "60"]).end()
    r4 = Run(["okosu", T + "/nai2.jsonl", "--mikomi", "60", "--", sys.executable, "-I", "-c", "pass"]).end()
    row("記録が無い・予定の行が無い・読んだ所が行の切れ目でない・台本が予定を書かず終わる：待たずに落ちる（符号 2）",
        [r1[0], r2[0], r3[0], r4[0]] == [2, 2, 2, 2] and time.monotonic() - t < 15, [r1, r2, r3, r4])
    row("m6：台本が予定を書かずに終わった時の字に、出力の記録の場所が出る", T + "/nai2.jsonl.log" in r4[1], r4)

    d = Hashiri("d")
    os.killpg(d.w.p.pid, signal.SIGKILL)
    d.w.p.wait(10)
    size = str(len(RN._bytes(d.rec)))
    code, o = Run(["matsu", d.rec, "--yonda", size, "--mikomi", "0.5", "--kankaku", "0.2"]).end()
    nokori = [x for x, s in RN.read(d.rec)[1].items() if s in ("予定", "走行中")]
    row("何も起きないまま上限（見込みの 2 倍）：残る本の名を出し、符号 3 で、掛け直しの命令を出さない",
        code == 3 and tsugi(o) is None and alive(d.pid) and bool(nokori) and all(x in o for x in nokori), o)
    d.say("end")
    until(lambda: not alive(d.pid) and not alive(d.wrapper))
    row("show の使い方は前のまま", Run(["show", c.rec]).end()[0] == 0 and Run(["show"]).end()[0] == 2)
    for f in (uchikiri, nagashinaoshi_tometa, nagashinaoshi_zenbu, yonda_ato, nijuu, yotei_mae, shirushi_nashi):
        try:
            f()
        except Exception as ex:   # 1 つの形が落ちても、ほかの形を流す
            row(f"{f.__name__}：途中で落ちた", False, repr(ex))


try:
    main()
finally:
    for p in PROCS:
        if p.poll() is None:
            p.kill()
            p.wait(10)
    for pid in list(MINE):
        if alive(pid):
            os.kill(pid, signal.SIGKILL)
    time.sleep(0.5)
    left = []
    for x in os.listdir("/proc"):
        if x.isdigit() and int(x) != os.getpid():
            try:
                with open(f"/proc/{x}/cmdline", "rb") as f:
                    if os.fsencode(T) in f.read():
                        left.append(x)
            except OSError:
                pass
    row("試験の後に、この置き場を使う子が残っていない（読むだけで数える）", not left, left)
    shutil.rmtree(T)

print(f"{NO[0]} rows, {len(BAD)} bad")
sys.exit(bool(BAD))
