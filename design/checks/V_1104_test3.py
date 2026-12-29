"""PR #1104 の照らしの試し（V 検証の副が書いた。作った者の test_matsu.py とは別）。直した head の見直し用。python3 -I V_1104_test2.py
道具は HEAD_ の版を git show で一時の置き場に出して使う。偽の走りだけ。子の PATH は python3 の名だけを置いた偽の道。
止めるのは、この試しが起こした物だけ（PID と始まりの刻みで照らす）。判定は人がする：行は「見込み」と合うか違うかだけを書く。"""
import json, os, shlex, shutil, signal, subprocess, sys, tempfile, time

sys.dont_write_bytecode = True
HEAD_ = "4c5a96712ce69a00f4d4be082261d3d8a90d7a7b"
HERE = os.path.dirname(os.path.abspath(__file__))
T = tempfile.mkdtemp(prefix="v1104-")
os.makedirs(T + "/tool"); os.makedirs(T + "/bin")
TOOL = T + "/tool/run_names.py"
with open(TOOL, "wb") as f:
    f.write(subprocess.run(["git", "-C", HERE, "show", HEAD_ + ":tools/ops/run_names.py"], check=True, stdout=subprocess.PIPE,
                           env={"PATH": "/usr/bin:/bin", "HOME": T, "GIT_CONFIG_NOSYSTEM": "1", "GIT_NO_LAZY_FETCH": "1"}).stdout)   # 手元の版を読むだけ。認証の設定は見えない
os.symlink(sys.executable, T + "/bin/python3")
ENV = {"PATH": T + "/bin", "PYTHONDONTWRITEBYTECODE": "1", "LC_ALL": "C.UTF-8"}
sys.path.insert(0, T + "/tool")
import run_names as RN

FAKE = """import json, os, sys, time
sys.dont_write_bytecode = True
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)) + "/tool")
import run_names as R
rec, d, kumi = sys.argv[1], sys.argv[2], json.loads(sys.argv[3])
print("nise no gamen", flush=True)
open(d + "/pid", "w").write(f"{os.getpid()} {R._start(os.getpid())}")
open(d + "/used", "w").write(R.__file__)
i = 0
n = None
while True:
    f = f"{d}/{i}"
    if not os.path.exists(f):
        time.sleep(0.03); continue
    w = json.load(open(f)); i += 1
    if w[0] == "namae":
        n = R.Namae(rec, kumi, "P 統括")
    elif w[0] == "end":
        break
    elif w[0] == "raise":
        raise RuntimeError("nise no ayamari")
    elif w[0] == "raw":
        with open(rec, "ab") as g:
            g.write(w[1].encode())
    else:
        getattr(n, w[0])(*w[1:])
    open(f"{d}/{i - 1}.done", "w").close()
"""
open(T + "/fake.py", "w").write(FAKE)
MINE, PROCS, NO, BAD = {}, [], [0], []


def row(what, ok, more=""):
    NO[0] += 1
    print("合う  " if ok else "違う  ", f"{NO[0]:2d}", what, "" if ok else "\n--- 出た物\n" + str(more).replace(T, "<T>") + "\n---", flush=True)
    ok or BAD.append(NO[0])


def until(f, sec=15):
    end = time.monotonic() + sec
    while not f():
        assert time.monotonic() < end, "待ちが切れた"
        time.sleep(0.03)


def text(p):
    return open(p, encoding="utf-8").read() if os.path.exists(p) else ""


class W:
    def __init__(self, args, **k):
        self.o = f"{T}/out{len(PROCS)}"
        with open(self.o, "wb") as f:
            self.p = subprocess.Popen(args, **{**dict(stdin=subprocess.DEVNULL, stdout=f, stderr=f, env=ENV, start_new_session=True), **k})
        PROCS.append(self.p)

    def end(self, sec=12):
        """(符号か None＝まだ待っている, 出た字)"""
        try:
            return self.p.wait(sec), text(self.o)
        except subprocess.TimeoutExpired:
            return None, text(self.o)


def tool(*a, **k):
    return W([T + "/bin/python3", "-I", TOOL, *a], **k)


K = {"M4": ["m1", "m2", "m3", "m4", "m5"], "S": ["s1", "s2"]}


class H:
    def __init__(self, name, rec=None, kumi=K, go=True, how=tool, **k):
        self.d = f"{T}/{name}"
        os.makedirs(self.d)
        self.rec, self.i = rec or self.d + "/namae.jsonl", 0
        if go:
            self.say(["namae"], wait=False)
        self.w = how("okosu", self.rec, "--mikomi", "60", "--kankaku", "0.2", "--", T + "/bin/python3", "-I", T + "/fake.py", self.rec, self.d, json.dumps(kumi), **k)
        until(lambda: len(text(self.d + "/pid").split()) == 2 and os.path.exists(self.d + "/used"))
        p, s = text(self.d + "/pid").split()
        self.pid = int(p)
        MINE[self.pid] = s
        if go:
            until(lambda: os.path.exists(self.d + "/0.done"))

    def say(self, *cs, wait=True):
        for c in cs:
            with open(self.d + "/tmp", "w") as f:
                json.dump(c, f)
            os.rename(self.d + "/tmp", f"{self.d}/{self.i}")
            self.i += 1
        if wait:
            until(lambda: os.path.exists(f"{self.d}/{self.i - 1}.done"))

    def alive(self):
        return RN._start(self.pid) == MINE[self.pid]

    def kill(self):
        if self.alive():
            os.kill(self.pid, signal.SIGKILL)
        until(lambda: not self.alive())

    def first(self):
        until(lambda: text(self.w.o).split("切れたら流す命令")[-1].count("\n") >= 2 and "切れたら流す命令" in text(self.w.o))
        return text(self.w.o).split("切れたら流す命令")[1].split("\n")[1]


def nxt(o):
    L = o.split("\n")
    for i, x in enumerate(L):
        if x.startswith("次に流す命令"):
            return L[i + 1]


def sh(line):
    """出た字をそのままシェルで流す"""
    return W(["/bin/sh", "-c", line])


def main():
    a = H("a b'日本 $x")
    row("偽物の確かめ：偽の走りは一時の置き場の道具を読む。子の PATH に gh・git・台帳は無い",
        text(a.d + "/used") == TOOL and not any(shutil.which(x, path=ENV["PATH"]) for x in ("gh", "git", "ledger.sh")))
    a.say(["hajime", "m1"], ["hajime", "s1"])
    code, o = a.w.end(1.5)
    row("A3 走行中と予定だけでは終わらない", code is None, o)
    a.say(["tome", ["M4"], ["m1"]])
    code, o = a.w.end()
    row("A1・A17 途中の停止：止まった本・始めない 4 本・渡す行。符号 4", code == 4 and "止まらない" not in o and "組 M4｜止まった本 m1｜始まらない本 m2・m3・m4・m5" in o and a.alive(), o)
    a.say(["sumi", "s1"], ["hajime", "s2"], ["tome", ["S"], ["s2"]])
    code, o = sh(nxt(o)).end()
    row("A5・A8 空白・引用・日本語の道でも出た字のまま流せ、間の 2 件（済みと停止）が 1 度で出る", code == 4 and "済み（1）：s1" in o and "止まった（1）：s2" in o and "組 S｜止まった本 s2" in o and "組 M4" not in o, o)
    w = sh(nxt(o))
    code, o2 = w.end(1.5)
    a.say(["end"], wait=False)
    code2, o2 = w.end()
    row("A9 残りの無い走りの終わりで起き、次の命令を出さない", code is None and code2 == 0 and nxt(o2) is None and "居ない" in o2, o2)

    # A4
    b = H("b"); code, o = (b.kill(), b.w.end())[1]
    row("A4 予定の行だけの時に殺す：全部の名が出て符号 4", code == 4 and all(x in o for v in K.values() for x in v) and nxt(o) is None, o)
    b = H("b2"); b.say(["hajime", "m1"]); time.sleep(0.4); b.say(["sumi", "m1"])
    code, o = b.w.end(); w = sh(nxt(o)); time.sleep(0.6); b.kill(); code, o = w.end()
    row("A4 本と本の間に殺す：残りの名が出て符号 4", code == 4 and "m2・m3・m4・m5・s1・s2" in o, o)

    # A6
    for s in (signal.SIGTERM, signal.SIGINT, signal.SIGHUP):
        c = H("c" + s.name); c.first(); os.killpg(c.w.p.pid, s); c.w.end(); time.sleep(0.2)
        c.say(["hajime", "s1"], ["sumi", "s1"])
        code, o = sh(c.first()).end()
        row(f"A6 待ちの組へ {s.name}：走りは生きて記録も進み、始めの命令で待ち直せる", c.alive() and code == 0 and "済み（1）：s1" in o, o)
        c.kill()
    r, wfd = os.pipe()
    c = H("cp", how=lambda *x: tool(*x, stdout=wfd, stderr=wfd)); os.close(r); os.close(wfd)
    c.say(["hajime", "s1"], ["sumi", "s1"]); c.w.end(); c.say(["hajime", "s2"], ["sumi", "s2"])
    st = open(f"/proc/{c.pid}/stat").read().rsplit(")", 1)[1].split()
    row("A6 待ちの出力の管が閉じても走りは生きる。会話（session）も別", c.alive() and int(st[3]) != c.w.p.pid, st[:5]); c.kill()

    # A7・A14
    t = time.monotonic()
    open(T + "/kara", "w").close()
    r1, r2 = tool("matsu", T + "/nai", "--yonda", "0", "--mikomi", "60").end(), tool("matsu", T + "/kara", "--yonda", "0", "--mikomi", "60").end()
    r3 = tool("okosu", T + "/n3", "--mikomi", "60", "--", T + "/nai-meirei").end()
    r4 = tool("okosu", T + "/nai-oki/n4", "--mikomi", "60", "--", T + "/bin/python3", "-c", "pass").end()
    row("A7 記録無し・空・実行できない命令・置き場無し：待たずに符号 2", [x[0] for x in (r1, r2, r3, r4)] == [2] * 4 and time.monotonic() - t < 8, (r1, r2, r3, r4))
    d = H("d", go=False); d.say(["raise"], wait=False); code, o = d.w.end()
    row("A7 予定の行の前に台本が落ちる：符号 2。出力はファイルに残る", code == 2 and "nise no ayamari" in text(d.rec + ".log"), o)
    row("A14 その出力のファイルの場所が、出た字の中に在る", d.rec + ".log" in o, o)

    # A9
    b = H("e", kumi={"S": ["s1"]}); b.say(["hajime", "s1"], ["sumi", "s1"]); code, o = b.w.end()
    row("A9 全部済み：次の命令を出さない", code == 0 and nxt(o) is None and "へ 1 行" not in o, o); b.kill()

    # A11・A13
    f = H("f"); f.say(["hajime", "s1"], ["raw", '{"e": "済み", "na'])
    code, o = f.w.end(1.2); still = code is None
    f.say(["raw", 'mes": ["s1"], "pid": 1, "start": "1"}\n']); code, o = f.w.end()
    row("A11 書きかけの行：半分の間は待ち、残りが来たら出る", still and code == 0 and "済み（1）：s1" in o, o)
    w = sh(nxt(o)); f.say(["raw", "kowareta\n"]); code, o = w.end()
    row("A13 読めない行：在る事を出して符号 4", code == 4 and "読めない行が 1 行" in o, o)
    w = sh(nxt(o)); code, o = w.end(1.2)
    row("A13 同じ読めない行で、もう一度は起きない", code is None, o); f.kill()

    # A18
    g = H("g"); g.say(["hajimenai", ["s1"]]); code, o = g.w.end(); w = sh(nxt(o)); g.say(["hajime", "s1"], ["sumi", "s1"]); c2, o2 = w.end()
    row("A18 始めない → 後で始まって済む：どちらも出る", code == 4 and "始まらない本 s1" in o and c2 == 0 and "済み（1）：s1" in o2, o + o2); g.kill()

    # A12 流し直し
    h = H("h"); h.say(["hajime", "s1"], ["sumi", "s1"], ["hajime", "s2"], ["sumi", "s2"], ["hajime", "m1"], ["tome", ["M4"], ["m1"]]); h.say(["end"], wait=False); until(lambda: not h.alive())
    shutil.copy(h.rec, T + "/h.bak")
    h2 = H("h2", rec=h.rec); h2.say(["sumi", "s1"], ["sumi", "s2"])
    code, o = h2.w.end(); w = sh(nxt(o)) if nxt(o) else None; time.sleep(0.5); h2.kill(); code, o = w.end() if w else (code, o)
    row("A12・A4 止まった組を流し直した台本が、その組の 1 本目の前に落ちる：残り m1〜m5 の名が出て符号 4", code == 4 and all(x in o for x in K["M4"]), (code, o))
    shutil.copy(T + "/h.bak", h.rec)
    h3 = H("h3", rec=h.rec); h3.say(["sumi", "s1"], ["sumi", "s2"]); code, o = h3.w.end(); w = sh(nxt(o))
    h3.say(["hajimenai", ["m1"]]); c1, _ = w.end(1.5); h3.kill(); code, o = w.end()
    row("m5 流し直した台本が、止まっていた本を台帳の待ちで始めない：間は黙り、台本の終わりに m1〜m5 の名と符号 4（README の限りのとおり）", c1 is None and code == 4 and all(x in o for x in K["M4"]), (c1, code, o))

    k = H("k", kumi={"S": ["s1", "s2"]}); k.say(["hajime", "s1"], ["sumi", "s1"], ["hajime", "s2"], ["sumi", "s2"]); k.say(["end"], wait=False); until(lambda: not k.alive())
    k2 = H("k2", rec=k.rec, kumi={"S": ["s1", "s2"]}); code, o = k2.w.end(2)
    row("A12 全部済んだ記録の道で流し直し、道具の走りで本がまだ始まらない間：「全部済んだ」と言って終わらない", code is None, (code, o))
    k2.say(["hajime", "s1"], ["tome", ["S"], ["s1"]]); code, o = k2.w.end()
    row("M1 その後の停止が届く", code == 4 and "止まった（1）：s1" in o and nxt(o) is not None, (code, o)); k2.kill()

    # 前の記録が在る道で、新しい予定の行の前に待ちが切れる
    m = H("m", rec=h.rec, go=False); until(lambda: "起こした" in text(m.w.o)); time.sleep(0.4); os.killpg(m.w.p.pid, signal.SIGTERM); m.w.end(); o = text(m.w.o); code = None
    row("A6・A12 前の記録の在る道で、予定の行の前に待ちが切れる：前の台本を見る命令は出ていない。走りは生きる", "run_names.py matsu" not in o and m.alive(), (code, o))
    m.say(["namae"], ["hajime", "m1"], ["tome", ["M4"], ["m1"]]); code, o = tool("matsu", m.rec, "--yonda", "0", "--mikomi", "60", "--kankaku", "0.2").end()
    row("m4 その後に --yonda 0 で待ち直すと、今の停止が出て、次の命令も出る", code == 4 and "止まった本 m1" in o and nxt(o) is not None, (code, o)); m.kill()

    # 二重の起動
    p = H("p")
    code, o = tool("okosu", p.rec, "--mikomi", "60", "--", T + "/bin/python3", "-c", "pass").end()
    row("A12 台本が生きているのに同じ記録で okosu：断るか、知らせる", code == 2 and "起こした" not in o and p.alive(), (code, o))
    p.first(); os.killpg(p.w.p.pid, signal.SIGKILL); p.w.end(); p.say(["hajime", "m1"], ["tome", ["M4"], ["m1"]])   # 待ちが居ない間の停止
    code, o = tool("okosu", p.rec, "--mikomi", "60", "--kankaku", "0.2", "--", T + "/bin/python3", "-c", "pass").end()
    line = [x for x in o.split("\n") if "run_names.py matsu" in x]
    c2, o2 = sh(line[0]).end(2) if line else (None, "")
    row("n1 断られた時に出る「待つだけなら次の命令」：まだ読んでいない停止が出る", c2 == 4 and "m1" in o2, (code, o, c2, o2)); p.kill()

    # 終わりの読みと次の命令の間に台本が落ちる（中で挟む）
    q = H("q"); os.killpg(q.w.p.pid, signal.SIGKILL); q.w.end(); q.say(["hajime", "s1"], ["sumi", "s1"], ["hajime", "s2"])
    import contextlib, io
    moto, cnt, buf = RN._shirase, [0], io.StringIO()
    def hasamu(*x):
        r = moto(*x)
        cnt[0] += 1
        if cnt[0] == 2:
            q.kill()
        return r
    RN._shirase = hasamu
    with contextlib.redirect_stdout(buf):
        code = RN.matsu(q.rec, 0, 60, 0.2)
    RN._shirase = moto
    o = buf.getvalue(); c2, o2 = sh(nxt(o)).end() if nxt(o) else (None, "")
    row(f"A4・A5 知らせを読んだ直後に台本が落ちる（読み {cnt[0]} 回）：次の命令が出て、それで残りの名が出る", cnt[0] == 2 and not q.alive() and c2 == 4 and "m1" in o2 and "止まった（1）：s2" in o2, (code, o, c2, o2))


class Tokei:
    """偽の時計（この中だけ）。sleep は進めるだけ"""
    def __init__(self, at=()):
        self.t, self.at, self.naga = 1e9, list(at), 0.0
    def monotonic(self): return self.t - 5e8
    def time(self): return self.t
    def sleep(self, s):
        self.t += s
        while self.at and self.t >= self.at[0][0]:
            self.at.pop(0)[1]()


def jikan():
    """見込み 4 時間（2 倍は 8 時間）を、既定の 6600 秒の打ち切りのまま、偽の時計で"""
    import contextlib, io
    def nagasu(q, yonda, at=(), mikomi=14400.0):
        c = Tokei(at); RN.time = c; t0 = c.t; got = []; a = dict(yonda=yonda, hajimari=None)
        try:
            while len(got) < 20:
                b, s = io.StringIO(), c.t
                with contextlib.redirect_stdout(b):
                    code = RN.matsu(q.rec, a["yonda"], mikomi, hajimari=a["hajimari"])
                o = b.getvalue(); got.append((code, c.t - s, c.t - t0, o))
                if code != 5:
                    break
                w = shlex.split(nxt(o)); a = dict(yonda=int(w[w.index("--yonda") + 1]), hajimari=float(w[w.index("--hajimari") + 1])); c.t += 60
        finally:
            RN.time = time
        return got
    q = H("j"); os.killpg(q.w.p.pid, signal.SIGKILL); q.w.end(); q.say(["hajime", "s1"]); y = len(RN._bytes(q.rec))
    g = nagasu(q, y)
    row("A10 見込み 4 時間・何も起きない：1 回の待ちは 6600 秒まで、打ち切りは 4 回、2 倍（28800 秒）で符号 3 と「止まりの疑い」。次の命令は出ない。残る本の名が出る",
        [x[0] for x in g] == [5, 5, 5, 5, 3] and all(x[1] <= 6620 for x in g) and 28800 <= g[-1][2] <= 28830 and nxt(g[-1][3]) is None and "止まりの疑い" in g[-1][3] and "流れている本（1）：s1" in g[-1][3] and all(x in g[-1][3] for x in K["M4"] + ["s2"]), g)
    g = nagasu(q, y, [(1e9 + 20000, lambda: q.say(["tome", ["S"], ["s1"]]))])
    row("A10・A5 打ち切りを 3 回またいだ後の停止も、30 秒のうちに名が出る（符号 4）。次の命令は数え直し", g[-1][0] == 4 and 20000 <= g[-1][2] <= 20030 and "止まった本 s1｜始まらない本 s2" in g[-1][3] and "--hajimari" not in nxt(g[-1][3]), g)
    y = len(RN._bytes(q.rec)); g = nagasu(q, y, [(1e9 + 6000, q.kill)])
    row("A10・A4 待ちの間に台本が居なくなる：名が出て符号 4", g[-1][0] == 4 and 6000 <= g[-1][2] <= 6030 and "m1" in g[-1][3], g)
    q = H("j2"); os.killpg(q.w.p.pid, signal.SIGKILL); q.w.end(); y = len(RN._bytes(q.rec)); g = nagasu(q, y)
    row("A10 本の前の道具の走りが 6600 秒より長い（台本は居る、全部が予定）：打ち切り 4 回とも続きの命令が出て、2 倍で全部の名を出して終わる", [x[0] for x in g] == [5, 5, 5, 5, 3] and 28800 <= g[-1][2] <= 28830 and all(x in g[-1][3] for v in K.values() for x in v), g); q.kill()
    q = H("j3"); os.killpg(q.w.p.pid, signal.SIGKILL); q.w.end(); q.say(["hajime", "s1"], ["sumi", "s1"], ["hajime", "s2"], ["sumi", "s2"], ["hajime", "m1"], ["tome", ["M4"], ["m1"]])
    y = len(RN._bytes(q.rec)); g = nagasu(q, y, mikomi=1000.0)
    row("n2 残りが「始めない」の本だけで 2 倍を超える：符号 3 で、その名が出る", g[-1][0] == 3 and all(x in g[-1][3] for x in K["M4"][1:]), g); q.kill()
    u = H("u", how=lambda *x: tool(*x[:4], "--uchikiri", "1", *x[4:])); u.say(["hajime", "s1"]); code, o = u.w.end(); u.say(["sumi", "s1"], ["hajime", "s2"]); u.kill()
    c2, o2 = sh(nxt(o)).end() if nxt(o) else (None, "")
    row("A10・A5 打ち切りと掛け直しの間の済みと台本の死：どちらも出る", code == 5 and c2 == 4 and "済み（1）：s1" in o2 and "止まった（1）：s2" in o2, (code, o, c2, o2))


try:
    main()
    jikan()
finally:
    for p in PROCS:
        if p.poll() is None:
            p.kill(); p.wait(10)
    for pid, s in MINE.items():
        if RN._start(pid) == s:
            os.kill(pid, signal.SIGKILL)
    time.sleep(0.3)
    left = [p for p, s in MINE.items() if RN._start(p) == s]
    print("残った偽の走り：", len(left))
    shutil.rmtree(T)
print(f"{NO[0]} 行、見込みと違う {len(BAD)}：{BAD}")
