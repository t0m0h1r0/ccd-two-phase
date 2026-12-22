#!/usr/bin/env python3
"""形式証明の入口（ccd-two-phase#684）。非対話。標準ライブラリだけ。

    python3 -I formal/check.py                    formal/ の全ての証明を、きれいな写しで確かめ、公理の一覧を出す
    python3 -I formal/check.py run -- <命令 …>     formal/ の中で、上限つきで 1 つ流す（例：run -- lake env lean CrestFormal/X.lean）
    python3 -I formal/check.py selftest           確かめの道具の確かめ（通るべき物が通り、落とすべき物が落ちる）
    python3 -I formal/check.py setup              共有の実体を作る（環境の担当だけ。在れば作り直さない）

全体の確かめ（終了の値 0 は、次の全てが成った時だけ）：
  1. 落とす書き方が無い（SCAN。公理の一覧に出ない抜け道を塞ぐ補い。注と文字列の中は見ない）。
  2. きれいな写しで `lake build` が通り、CrestFormal/ の下の全ての .lean が CrestFormal.lean から読み込まれている。
  3. 全ての宣言が使う公理が ALLOWED の 3 つだけ（sorry は公理 sorryAx として出る）。
  4. leanchecker：コンパイルした物を、核で確かめ直して通る。

共有の実体（Mathlib）：計算機に 1 つ。<CREST_LEAN_HOME>/deps/<Mathlib の commit と Lean の版>/。読むだけの形で重ねて使い、写しを作らない。
Mathlib の一部でも作り直しが始まれば、書けずに止まる。共有の実体が無い所（CI）では、formal/.lake/packages の物を使う。
資源：同時に 1 本（錠）。使えるメモリが --min-avail-gb（既定 10）未満なら始めない。使った量の和が --max-gb（既定 4）を超えるか、
計算機の使えるメモリが 2 GB を切れば、この流しだけを番号で止める。nice 19・ionice idle・Lake の並び 1・足りない時に先に止まる印。
終了の値：0 通った／1 通らない／2 引数・環境の誤り／75 今は流せない（ほかの流し・メモリ）／124 時間／125 メモリの上限。
"""

from __future__ import annotations

import argparse
import fcntl
import hashlib
import json
import os
import re
import resource
import shutil
import signal
import subprocess
import sys
import tempfile
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
HOME = Path(os.environ.get("CREST_LEAN_HOME", "/opt/crest-lean"))
LIB = "CrestFormal"
ALLOWED = ("propext", "Classical.choice", "Quot.sound")
FIXED = ("lean-toolchain", "lakefile.toml", "lake-manifest.json")
SCAN = re.compile(r"(?<![\w.«])(sorry|admit|native_decide|axiom|unsafe|partial|opaque|initialize|builtin_initialize|run_cmd|run_meta|run_elab|"
                  r"run_tac|elab|elab_rules|macro|macro_rules|syntax|declare_syntax_cat|simproc|dsimproc|eval_expr|prelude|"
                  r"implemented_by|extern|csimp|export|reduceBool|ofReduceBool|trustCompiler)(?![\w'»])|#eval|set_option\s+(?!maxHeartbeats|"
                  r"maxRecDepth|synthInstance|linter|pp|autoImplicit|relaxedAutoImplicit)|import\s+(?:all\s+)?(?:Lean|Lake|Qq|Aesop|Batteries)\b")
MODULE = re.compile(r"\s*module\b")      # ファイルの頭の `module`：公開しない定理が、公理の一覧から見えなくなる形なので使わない（戦術の module は通す）
BUSY, TIMEOUT, MEMORY = 75, 124, 125


class Stop(Exception):
    def __init__(self, msg: str, code: int = 2):
        super().__init__(msg)
        self.code = code


# ---- 上限つきの流し

def avail_gb() -> float:
    with open("/proc/meminfo", encoding="ascii") as f:
        for ln in f:
            if ln.startswith("MemAvailable:"):
                return int(ln.split()[1]) / 2**20
    raise Stop("使えるメモリが読めない")


def session_kb(sid: int) -> int:
    """この流し（会話の番号 sid）の全ての処理の、自分だけの物のメモリの和（読み込んだファイルの写し＝Mathlib の .olean は数えない）。"""
    total = 0
    for n in os.listdir("/proc"):
        if not n.isdigit():
            continue
        try:
            with open(f"/proc/{n}/stat", encoding="utf-8", errors="replace") as f:
                if int(f.read().rsplit(")", 1)[1].split()[3]) != sid:
                    continue
            with open(f"/proc/{n}/status", encoding="utf-8", errors="replace") as f:
                total += sum(int(ln.split()[1]) for ln in f if ln.startswith(("RssAnon:", "RssShmem:")))
        except (OSError, ValueError, IndexError):
            continue
    return total


def members(sid: int) -> list[int]:
    out = []
    for n in os.listdir("/proc"):
        if n.isdigit():
            try:
                with open(f"/proc/{n}/stat", encoding="utf-8", errors="replace") as f:
                    if int(f.read().rsplit(")", 1)[1].split()[3]) == sid:
                        out.append(int(n))
            except (OSError, ValueError, IndexError):
                continue
    return out


def _low() -> None:
    os.nice(19)
    try:
        with open("/proc/self/oom_score_adj", "w", encoding="ascii") as f:
            f.write("1000")                                  # 計算機のメモリが尽きた時、研究の計算でなくこの流しが先に止まる
    except OSError:
        pass


class Runner:
    def __init__(self, max_gb: float, timeout: float, deps: Path | None):
        self.max_kb, self.deadline, self.deps = int(max_gb * 2**20), time.monotonic() + timeout, deps
        self.peak_kb = 0

    def env(self) -> dict[str, str]:
        e = {k: v for k, v in os.environ.items() if k in ("HOME", "ELAN_HOME", "LANG", "USER", "TMPDIR", "SSL_CERT_FILE", "HTTPS_PROXY", "HTTP_PROXY")}
        elan = HOME / "elan"
        if elan.is_dir():
            e["ELAN_HOME"] = str(elan)
            e["PATH"] = f"{elan}/bin:/usr/bin:/bin"
        else:
            e["PATH"] = os.environ.get("PATH", "/usr/bin:/bin")
        e["LEAN_NUM_THREADS"], e["LC_ALL"] = "1", "C.UTF-8"
        if HOME.is_dir():
            e["MATHLIB_CACHE_DIR"] = str(HOME / "cache")       # 取ったキャッシュの元の物も、同じ 1 つの場所に
        return e

    def run(self, cmd: list[str], cwd: Path, quiet: bool = False, writable_deps: bool = False) -> tuple[int, str]:
        if self.deps is not None and not writable_deps:       # 共有の実体を、この流しからだけ、読むだけの物に見せる
            cmd = ["unshare", "-m", "--propagation", "private", "sh", "-c",
                   'mount --bind "$0" "$0" && mount -o remount,bind,ro "$0" || exit 2; exec "$@"', str(self.deps), *cmd]
        if shutil.which("ionice"):
            cmd = ["ionice", "-c3", *cmd]
        with tempfile.TemporaryFile("w+", encoding="utf-8", errors="replace") as log:
            p = subprocess.Popen(cmd, cwd=cwd, env=self.env(), stdin=subprocess.DEVNULL, stdout=log if quiet else None,
                                 stderr=subprocess.STDOUT if quiet else None, start_new_session=True, preexec_fn=_low)
            why = None
            try:
                while True:
                    try:
                        p.wait(0.25)
                        break
                    except subprocess.TimeoutExpired:
                        pass
                    kb = session_kb(p.pid)
                    self.peak_kb = max(self.peak_kb, kb)
                    if kb > self.max_kb:
                        why = (MEMORY, f"メモリの上限（{self.max_kb / 2**20:.1f} GB）を超えた")
                    elif avail_gb() < 2:
                        why = (MEMORY, "計算機の使えるメモリが 2 GB を切った")
                    elif time.monotonic() > self.deadline:
                        why = (TIMEOUT, "時間の上限")
                    if why:
                        break
            finally:
                self.stop(p)
            log.seek(0)
            out = log.read() if quiet else ""
        if why:
            raise Stop(why[1] + "：この流しを止めた", why[0])
        return p.returncode, out

    @staticmethod
    def stop(p: subprocess.Popen) -> None:
        """残った処理を番号で止める（この流しの会話の番号の物だけ）。"""
        for sig, wait in ((signal.SIGTERM, 3.0), (signal.SIGKILL, 3.0)):
            end = time.monotonic() + wait
            left = [n for n in members(p.pid)]
            if not left:
                break
            for n in left:
                try:
                    os.kill(n, sig)
                except ProcessLookupError:
                    pass
            while members(p.pid) and time.monotonic() < end:
                p.poll()
                time.sleep(0.05)
        p.wait()


def take_lock(place: Path):
    f = open(place, "a+", encoding="ascii")
    try:
        fcntl.flock(f, fcntl.LOCK_EX | fcntl.LOCK_NB)
    except BlockingIOError:
        raise Stop("ほかの Lean の流しが在る（同時に 1 本だけ）。終わってから流す", BUSY) from None
    return f


# ---- 版と共有の実体

def key(formal: Path) -> tuple[str, str]:
    """(共有の実体の名, 決まった版の一覧の SHA-256)。"""
    lean = (formal / "lean-toolchain").read_text(encoding="utf-8").strip()
    m = re.fullmatch(r"leanprover/lean4:v([0-9.]+)", lean)
    if not m:
        raise Stop(f"lean-toolchain が安定版の形でない：{lean}")
    pk = {p["name"]: p for p in json.loads((formal / "lake-manifest.json").read_text(encoding="utf-8"))["packages"]}
    if "mathlib" not in pk:
        raise Stop("lake-manifest.json に mathlib が無い")
    want = json.dumps([lean, sorted((p["name"], p["url"], p["rev"]) for p in pk.values())])
    return f"mathlib-{pk['mathlib']['rev'][:12]}-lean{m[1]}", hashlib.sha256(want.encode()).hexdigest()


def find_deps(formal: Path) -> Path | None:
    if not HOME.is_dir():
        return None
    name, digest = key(formal)
    d = HOME / "deps" / name
    if not (d / "READY").is_file():
        raise Stop(f"共有の実体が無い（{d}）。環境の担当に頼む")
    if (d / "READY").read_text(encoding="ascii").split()[0] != digest:
        raise Stop(f"共有の実体の版が、この formal/ の決まった版と違う（{d}）")
    return d


def link_packages(formal: Path, deps: Path | None, source: Path) -> None:
    """formal/.lake/packages を、共有の実体（無ければ元の formal の物）へのリンクにする。写さない。"""
    lake = formal / ".lake"
    lake.mkdir(exist_ok=True)
    at, to = lake / "packages", (deps or source) / ".lake" / "packages"
    if at.is_symlink() and os.readlink(at) == str(to):
        return
    if at.is_symlink():
        at.unlink()
    elif at.exists():
        if deps is None and at.resolve() == to.resolve():
            return
        raise Stop(f"{at} に Mathlib の写しが在る。共有の実体と 2 重になるので、消してから流す")
    if not to.is_dir():
        raise Stop(f"Mathlib が無い（{to}）。CI では先に `lake exe cache get`")
    at.symlink_to(to)


# ---- 確かめ

def strip(text: str) -> str:
    """注（入れ子の /- -/ と --）と文字列の中を、行の数を保って空白にする。"""
    out, i, depth, n = [], 0, 0, len(text)
    while i < n:
        two = text[i:i + 2]
        if depth:
            if two == "/-":
                depth += 1; i += 2; out.append("  ")
            elif two == "-/":
                depth -= 1; i += 2; out.append("  ")
            else:
                out.append("\n" if text[i] == "\n" else " "); i += 1
        elif two == "/-":
            depth = 1; i += 2; out.append("  ")
        elif two == "--":
            while i < n and text[i] != "\n":
                out.append(" "); i += 1
        elif text[i] == '"':
            out.append(" "); i += 1
            while i < n and text[i] != '"':
                step = 2 if text[i] == "\\" else 1
                out.append("".join("\n" if c == "\n" else " " for c in text[i:i + step])); i += step
            out.append(" "); i += 1
        else:
            out.append(text[i]); i += 1
    return "".join(out)


def sources(formal: Path) -> list[Path]:
    fs = sorted((formal / LIB).rglob("*.lean"))
    links = [p for p in [formal / LIB, *(formal / LIB).rglob("*")] if p.is_symlink()]
    if links:
        raise Stop("リンクが在る：" + "・".join(str(p.relative_to(formal)) for p in links), 1)
    return [formal / f"{LIB}.lean", *fs]


def scan(formal: Path) -> list[str]:
    bad = []
    for p in sources(formal):
        text = strip(p.read_text(encoding="utf-8"))
        if MODULE.match(text):
            bad.append(f"{p.relative_to(formal)}：落とす書き方：ファイルの頭の module")
        for no, ln in enumerate(text.split("\n"), 1):
            for m in SCAN.finditer(ln):
                bad.append(f"{p.relative_to(formal)}:{no}：落とす書き方：{m.group(0).strip()}")
    return bad


AUDIT = """import Lean
import %(lib)s
open Lean Elab Command
set_option maxHeartbeats 0 in
run_cmd liftTermElabM do
  let env ← getEnv
  let mut i := 0
  for mod in env.header.moduleNames do
    if (`%(lib)s).isPrefixOf mod then
      IO.println s!"AUDIT {(Json.mkObj [("module", toJson mod.toString)]).compress}"
      for n in env.header.moduleData[i]!.constNames do
        let some ci := env.find? n | continue
        let ax ← collectAxioms n
        let isThm := ci matches .thmInfo _
        let hidden := n.isInternalDetail
        let mut ty := ""
        if isThm && !hidden then
          ty := toString (← PrettyPrinter.ppSignature n).fmt
        IO.println s!"AUDIT {(Json.mkObj [("name", toJson n.toString), ("of", toJson mod.toString), ("theorem", toJson isThm), ("hidden", toJson hidden),
          ("axioms", toJson (ax.toList.map (·.toString))), ("type", toJson ty)]).compress}"
    i := i + 1
"""


def audit(out: str, formal: Path) -> tuple[list[dict], list[str]]:
    rows = [json.loads(ln[6:]) for ln in out.splitlines() if ln.startswith("AUDIT ")]
    seen = {r["module"] for r in rows if "module" in r}
    want = {".".join(p.relative_to(formal).with_suffix("").parts) for p in sources(formal)}
    bad = [f"{m}：{LIB}.lean から読み込まれていない（確かめていない）" for m in sorted(want - seen)]
    decls = [r for r in rows if "name" in r]
    for r in decls:
        extra = [a for a in r["axioms"] if a not in ALLOWED]
        if extra:
            bad.append(f"{r['name']}：許さない公理：{'・'.join(extra)}")
    if not any(r["theorem"] and not r["hidden"] for r in decls):
        bad.append("定理が 1 つも無い")
    return decls, bad


def check(formal: Path, rn: Runner, show: bool = True) -> int:
    t0 = time.monotonic()
    say = print if show else (lambda *a, **k: None)
    bad = scan(formal)
    if bad:
        for b in bad:
            say(f"- 外れ：{b}")
        say("== 通らない（落とす書き方）")
        return 1
    with tempfile.TemporaryDirectory(prefix="crest-lean-", dir="/var/tmp") as td:
        w = Path(td) / "formal"
        w.mkdir()
        for n in FIXED:
            shutil.copyfile(formal / n, w / n)
        for p in sources(formal):
            q = w / p.relative_to(formal)
            q.parent.mkdir(parents=True, exist_ok=True)
            shutil.copyfile(p, q)
        link_packages(w, rn.deps, formal)
        code, out = rn.run(["lake", "build", LIB], w, quiet=True)
        t1 = time.monotonic()
        if code != 0:
            say(out[-6000:])
            say(f"== 通らない（lake build の終了の値 {code}）")
            return 1
        warn = [ln for ln in dict.fromkeys(out.splitlines()) if ln.startswith("warning:") and "designed for use with the module system" not in ln]
        (w / "Audit.lean").write_text(AUDIT % {"lib": LIB}, encoding="utf-8")
        code, out = rn.run(["lake", "env", "lean", "Audit.lean"], w, quiet=True)
        if code != 0:
            say(out[-3000:])
            say("== 通らない（公理の一覧が作れない）")
            return 1
        decls, bad = audit(out, w)
        t2 = time.monotonic()
        # leanchecker（v4.36.0）は、名の頭が合うファイルを全て並べて流し、2 つ以上だと落ちる（終了の値 139）。1 つずつ別に流す。
        # 下にファイルを持つ名のファイルは 1 つに絞れないので、読み込みだけ（宣言 0）を求める：確かめ漏れを作らない。
        mods = [".".join(p.relative_to(w).with_suffix("").parts) for p in sources(w)]
        for m in mods:
            own = [r["name"] for r in decls if r["of"] == m]
            if any(x.startswith(m + ".") for x in mods):
                if own:
                    bad.append(f"{m}：下にファイルを持つ名のファイルに宣言が在る（読み込みだけにする）：{'・'.join(own[:3])}")
                continue
            code, out = rn.run(["lake", "env", "leanchecker", m], w, quiet=True)
            if code != 0:
                bad.append(f"{m}：核での確かめ直し（leanchecker）が通らない（終了の値 {code}）：{out[-1500:]}")
        t3 = time.monotonic()
    for r in decls:
        if r["theorem"] and not r["hidden"]:
            say(f"\n{r['type']}\n  公理：{'・'.join(r['axioms']) or '無し'}")
    for ln in warn:
        say(ln)
    for b in bad:
        say(f"- 外れ：{b}")
    cpu = resource.getrusage(resource.RUSAGE_CHILDREN)
    say(f"\n== {'通らない' if bad else '通った'}：定理 {sum(r['theorem'] and not r['hidden'] for r in decls)}・宣言 {len(decls)}・"
        f"{(formal / 'lean-toolchain').read_text().strip()}・{key(formal)[0]}")
    say(f"   秒：作り {t1 - t0:.1f}・公理 {t2 - t1:.1f}・核 {t3 - t2:.1f}。CPU 秒 {cpu.ru_utime + cpu.ru_stime:.1f}。メモリの最大 {rn.peak_kb / 2**20:.2f} GB")
    return 1 if bad else 0


GOOD = "theorem ok (a b : ℕ) : a + b = b + a := Nat.add_comm a b\n"
CASES = (                                                     # (名, 本文, 通るべきか, 出力に在るべき字)
    ("正しい定理", GOOD, True, "通った"),
    ("誤った定理", "theorem bad (a : ℕ) : a + 1 = a := by omega\n", False, "lake build"),
    ("sorry", GOOD + "theorem s (a : ℕ) : a + 1 = a := by sorry\n", False, "落とす書き方：sorry"),
    ("自前の公理", GOOD + "axiom cheat : (1 : ℕ) = 2\ntheorem t : (1 : ℕ) = 2 := cheat\n", False, "落とす書き方：axiom"),
    ("native_decide", "theorem n : 2 ^ 10 = 1024 := by native_decide\n", False, "落とす書き方：native_decide"),
    ("戦術の module は落とさない", "theorem m (x y : ℤ) : x + y = y + x := by\n  module\n", True, "通った"),
    ("注と文字列の中の語は落とさない", "/-- sorry /- axiom -/ は注 -/\n" + GOOD + "def msg : String := \"admit \\\" sorry\" -- sorry\n", True, "通った"),
)
SKIP = """import Lean
open Lean Elab Command
set_option debug.skipKernelTC true in
run_cmd liftCoreM <| addDecl (.thmDecl { name := `fake, levelParams := [], type := mkConst ``False, value := mkConst ``True.intro })
""" + GOOD
HIDDEN = (                                                    # 書き方の確かめを飛ばして、公理の一覧だけで落ちるか
    ("sorry（公理の側）", CASES[2][1], "許さない公理：sorryAx"),
    ("自前の公理（公理の側）", CASES[3][1], "許さない公理：cheat"),
    ("native_decide（公理の側）", CASES[4][1], "許さない公理"),
    ("核を飛ばした False の証明（公理は 0。確かめ直しの側）", SKIP, "leanchecker）が通らない（終了の値 1）"),
)


def selftest(formal: Path, rn: Runner) -> int:
    import contextlib
    import io
    fail = 0
    global SCAN
    keep = SCAN
    jobs = [(n, b, ok, w, False, False, "") for n, b, ok, w in CASES] + [(n, b, False, w, True, False, "") for n, b, w in HIDDEN]
    jobs.append(("核を飛ばす書き方", SKIP, False, "落とす書き方：run_cmd", False, False, ""))
    jobs.append(("公開しない定理を隠す形（module）", "module\n" + GOOD, False, "ファイルの頭の module", False, False, ""))
    jobs.append(("読み込まれていないファイル", GOOD, False, "読み込まれていない", False, True, ""))
    jobs.append(("上のファイルの宣言（核の確かめ直しが漏れる形）", GOOD, False, "読み込みだけにする", False, False, "theorem top : True := trivial\n"))
    for name, body, ok, want, noscan, orphan, root in jobs:
        with tempfile.TemporaryDirectory(prefix="crest-lean-self-", dir="/var/tmp") as td:
            f = Path(td)
            for n in FIXED:
                shutil.copyfile(formal / n, f / n)
            (f / LIB).mkdir()
            (f / f"{LIB}.lean").write_text(f"import {LIB}.T\n\n{root}", encoding="utf-8")
            top, rest = ("module\n\n", body[len("module\n"):]) if body.startswith("module\n") else ("", body)
            (f / LIB / "T.lean").write_text(f"/- 注 -/\n{top}import Mathlib.Data.Nat.Notation\nimport Mathlib.Tactic.Module\n\n{rest}", encoding="utf-8")
            if orphan:
                (f / LIB / "U.lean").write_text("theorem u : True := trivial\n", encoding="utf-8")
            if rn.deps is None:
                link_packages(f, None, formal)
            o = io.StringIO()
            SCAN = re.compile(r"(?!)") if noscan else keep
            try:
                with contextlib.redirect_stdout(o):
                    code = check(f, rn)
            finally:
                SCAN = keep
        good = (code == 0) == ok and want in o.getvalue()
        fail += not good
        print(f"- {'合' if good else '外れ'}：{name}（{'通るべき' if ok else '落ちるべき'}・終了の値 {code}）")
        if not good:
            print(o.getvalue()[-1500:])
    if rn.deps is not None:
        code, out = rn.run(["sh", "-c", 'touch "$0/x" 2>&1; test ! -e "$0/x"', str(rn.deps)], formal, quiet=True)
        good = code == 0 and "Read-only" in out
        fail += not good
        print(f"- {'合' if good else '外れ'}：共有の実体に書けない")
    small = Runner(0.2, 60, None)
    try:
        small.run([sys.executable, "-I", "-c", "b=bytearray(600<<20)\nfor i in range(0,len(b),4096): b[i]=1\nimport time; time.sleep(30)"], formal, quiet=True)
        good = False
    except Stop as e:
        good = e.code == MEMORY
    fail += not good
    print(f"- {'合' if good else '外れ'}：メモリの上限で止まる")
    print(f"== {'全て合' if not fail else f'外れ {fail}'}（メモリの最大 {rn.peak_kb / 2**20:.2f} GB）")
    return 1 if fail else 0


def setup(formal: Path, rn: Runner) -> int:
    """共有の実体を、別の名で作り、できてから名を替える。在れば何もしない。"""
    name, digest = key(formal)
    d, part = HOME / "deps" / name, HOME / "deps" / (name + ".part")
    if d.exists():
        raise Stop(f"既に在る（{d}）：上書きしない")
    part.mkdir(parents=True, exist_ok=True)
    for n in FIXED:
        shutil.copyfile(formal / n, part / n)
    for cmd in (["lake", "exe", "cache", "get"], ["lake", "build", "--no-build", "Mathlib"]):
        t = time.monotonic()
        code, _ = rn.run(cmd, part, writable_deps=True)
        print(f"== {' '.join(cmd)}：終了の値 {code}・{time.monotonic() - t:.0f} 秒")
        if code != 0:
            return 1
    if key(part) != (name, digest):
        raise Stop("流しの間に、決まった版が替わった", 1)
    (part / "READY").write_text(digest + "\n", encoding="ascii")
    part.rename(d)
    print(f"== 作った：{d}")
    return 0


def main(argv: list[str]) -> int:
    ap = argparse.ArgumentParser(prog="check.py", description="形式証明の入口")
    ap.add_argument("cmd", nargs="?", default="check", choices=("check", "run", "selftest", "setup"))
    ap.add_argument("--max-gb", type=float, default=4.0)
    ap.add_argument("--min-avail-gb", type=float, default=10.0)
    ap.add_argument("--timeout", type=float, default=1800.0, help="秒")
    own, rest = (argv[:argv.index("--")], argv[argv.index("--") + 1:]) if "--" in argv else (argv, [])
    a = ap.parse_args(own)
    try:
        if (a.cmd == "run") != bool(rest):
            raise Stop("run は `run -- <命令>` の形だけ")
        deps = None if a.cmd == "setup" else find_deps(HERE)
        lock = take_lock((HOME if HOME.is_dir() else HERE) / ("lock" if HOME.is_dir() else ".lake-lock"))
        if avail_gb() < a.min_avail_gb:
            raise Stop(f"使えるメモリ {avail_gb():.1f} GB が {a.min_avail_gb:g} GB 未満：今は始めない", BUSY)
        rn = Runner(a.max_gb, a.timeout, deps)
        with lock:
            if a.cmd == "check":
                return check(HERE, rn)
            if a.cmd == "selftest":
                return selftest(HERE, rn)
            if a.cmd == "setup":
                return setup(HERE, rn)
            link_packages(HERE, deps, HERE)
            code, _ = rn.run(rest, HERE)
            print(f"== 終了の値 {code}・メモリの最大 {rn.peak_kb / 2**20:.2f} GB", file=sys.stderr)
            return code
    except Stop as e:
        print(f"== 止めた：{e}", file=sys.stderr)
        return e.code


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
