#!/usr/bin/env python3
"""走りごとの費用を機械で記録する口（研究 #757 8083697910 の 4、#842 8086936316）。計算の中身に触れない。

    python tools/ops/cost_run.py --out <費用の記録.json> [--every 0.02] -- <台本.py> 引数 …
    python tools/ops/cost_run.py --table <費用の記録.json> …          # 記録を 1 枚の表に（読むだけ）

作り：台本を、同じプロセスの中でそのまま走らせる（runpy）。別の糸が一定の間隔で、主の糸が今どの関数に居るかを読むだけで、関数の
差し替え・計算の数の読み書きは、しない。だから結果はビットまで同じ（台本の中の時刻の欄は別）。
記録する物：
  - 全体：壁の時間・CPU 時間（利用者＋系）・最大メモリ・糸の数の設定・始めと終わりの計算機の負荷・終わり方。
  - 部品ごと：壁の時間・CPU 時間・居る間に見たメモリの最大・見た回数。読んだ時に主の糸が居た、一番内側の「部品の関数」（PARTS）に、
    前に読んだ時からの時間を足す。どれにも当たらない分は「ほか」。「ほか」と各部品の中の多い関数の名を 12 個まで残す（表の直しのため）。
  - 60 秒ごとに途中の記録を書き、終わりに書き直す（途中で止まっても残る。その時は end が "running"）。
限り：割合は、読んだ回数からの見積もり（1 回 1/50 秒なら、1 分の部品で 1 % ほどの粗さ）。長い 1 つの命令が鍵（GIL）を持ったままの間は読めず、
  その時間は、次に読めた所の部品に入る。後ろで動く糸・子のプロセスは CPU 時間の全体にだけ入る（子は入らない）。
標準の部品だけ。GitHub・ネットワークは使わない。
"""

from __future__ import annotations

import argparse
import collections
import json
import os
import resource
import runpy
import sys
import threading
import time

# (部品, 関数の名, ファイルの名の終わり)。内側から見て、最初に当たった行。crest/step の台本と、その門。
PARTS = (
    ("密の診断：特異値（smin）", "svd", "numpy/linalg/_linalg.py"),
    ("密の診断：核の基底の条件（condMz）", "eigvalsh", "numpy/linalg/_linalg.py"),
    ("核の基底 Z（QR）", "qr", "numpy/linalg/_linalg.py"),
    ("密の一般固有値（継ぎ目）", "eigh", "scipy/linalg/_decomp.py"),
    ("Θ（像の曲線を重ねる）", "fit", "theta.py"),
    ("Θ（像の曲線を重ねる）", "fit_theta", "r3r_d.py"),
    ("点の運び", "flow", ""),
    ("線形の式の解き", "solve", "r3g.py"),
    ("線形の式の解き", "solve", "stop.py"),
    ("点の値と行列", "bmat", ""),
    ("点の値と行列", "gram", ""),
    ("点の値と行列", "load", ""),
    ("点作り", "points", ""),
    ("外からの力", "force", ""),
    ("測り（記録の量）", "meas", ""),
    ("空間のほか（節点・結び・拘束・K*）", "space", ""),
    ("曲線と段の連立のほか", "step", ""),
)
OTHER = "ほか"


def part_of(frame, parts=PARTS):
    """(部品, 一番内側の関数の名)。"""
    f, inner = frame, None
    while f is not None:
        c = f.f_code
        inner = inner or "%s:%s" % (os.path.basename(c.co_filename), c.co_name)
        for part, name, tail in parts:
            if c.co_name == name and c.co_filename.replace(os.sep, "/").endswith(tail):
                return part, inner
        f = f.f_back
    return OTHER, inner or "?"


def resident() -> int:
    try:
        with open("/proc/self/statm") as f:
            return int(f.read().split()[1]) * os.sysconf("SC_PAGE_SIZE")
    except (OSError, ValueError, IndexError):
        return 0


class Watch(threading.Thread):
    """主の糸の居る所を読むだけの糸。"""

    def __init__(self, main_ident: int, out: str, about: dict, every: float, parts=PARTS, flush: float = 60.0):
        super().__init__(name="cost-watch", daemon=True)
        self.main, self.out, self.about, self.every, self.parts, self.flush = main_ident, out, about, every, parts, flush
        self.quit, self.sum = threading.Event(), {}
        self.start_at, self.start_cpu = time.perf_counter(), time.process_time()
        self.last = (self.start_at, self.start_cpu)
        self.trouble = None

    def look(self) -> None:
        frame = sys._current_frames().get(self.main)
        now = (time.perf_counter(), time.process_time())
        part, inner = part_of(frame, self.parts) if frame is not None else (OTHER, "?")
        del frame
        p = self.sum.setdefault(part, dict(wall=0.0, cpu=0.0, seen=0, rss=0, inner=collections.Counter()))
        p["wall"] += now[0] - self.last[0]
        p["cpu"] += now[1] - self.last[1]
        p["seen"] += 1
        p["rss"] = max(p["rss"], resident())
        p["inner"][inner] += now[0] - self.last[0]
        self.last = now

    def run(self) -> None:
        written = time.perf_counter()
        while not self.quit.wait(self.every):
            try:
                self.look()
                if time.perf_counter() - written > self.flush:
                    self.write("running")
                    written = time.perf_counter()
            except Exception as e:                                               # 記録の失敗で、計算を止めない
                self.trouble = type(e).__name__
                return

    def record(self, end: str) -> dict:
        u = resource.getrusage(resource.RUSAGE_SELF)
        parts = {k: dict(wall_s=round(v["wall"], 3), cpu_s=round(v["cpu"], 3), seen=v["seen"], rss_GB=round(v["rss"]/2**30, 3),
                         inner={n: round(s, 3) for n, s in v["inner"].most_common(12)})
                 for k, v in sorted(self.sum.items(), key=lambda x: -x[1]["wall"])}
        return dict(self.about, end=end, wall_s=round(time.perf_counter() - self.start_at, 3), cpu_s=round(u.ru_utime + u.ru_stime, 3),
                    peak_GB=round(u.ru_maxrss/2**20, 3), load_end=load(), every_s=self.every, trouble=self.trouble, parts=parts)

    def write(self, end: str) -> None:
        tmp = self.out + ".tmp"
        with open(tmp, "w", encoding="utf-8") as f:
            json.dump(self.record(end), f, ensure_ascii=False, indent=1)
        os.replace(tmp, self.out)


def load() -> float | None:
    try:
        return round(os.getloadavg()[0], 2)
    except OSError:
        return None


def run(script: str, args: list[str], out: str, every: float) -> int:
    if os.path.exists(out):
        print("既に在る：%s。費用の記録は上書きしない" % os.path.basename(out), file=sys.stderr)
        return 2
    about = dict(script=os.path.basename(script), args=[os.path.basename(a) for a in args], load_start=load(),
                 threads={k: os.environ.get(k) for k in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS")},
                 started=time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()))
    w = Watch(threading.get_ident(), out, about, every)
    w.write("running")
    argv, path, end, code = sys.argv[:], sys.path[:], "done", 0
    sys.argv = [script, *args]
    sys.path[0] = os.path.dirname(os.path.abspath(script))                       # python <台本> と同じ
    w.start()
    try:
        runpy.run_path(script, run_name="__main__")
    except SystemExit as e:
        code = e.code if isinstance(e.code, int) else 0 if e.code is None else 1
        if not isinstance(e.code, (int, type(None))):
            print(e.code, file=sys.stderr)
        end = "exit %d" % code
    except BaseException as e:
        end = "stopped by %s" % type(e).__name__
        raise
    finally:
        w.quit.set()
        w.join(5)
        sys.argv, sys.path[:] = argv, path
        try:
            w.write(end)
        except OSError as e:
            print("費用の記録を書けない（%s）。計算の結果には関わらない" % type(e).__name__, file=sys.stderr)
    return code


def table(paths: list[str]) -> str:
    rows = [json.load(open(p, encoding="utf-8")) for p in paths]
    names = [os.path.basename(p) for p in paths]
    parts = list(collections.OrderedDict.fromkeys(k for r in rows for k in r["parts"]))
    line = lambda a: "| " + " | ".join(a) + " |"                                                                   # noqa: E731
    out = [line(["", *names]), line(["---"]*(len(rows) + 1)),
           line(["終わり方", *(r["end"] for r in rows)]),
           line(["壁の時間（分）", *("%.1f" % (r["wall_s"]/60) for r in rows)]),
           line(["CPU 時間（コア時間）", *("%.3f" % (r["cpu_s"]/3600) for r in rows)]),
           line(["最大メモリ（GB）", *("%.2f" % r["peak_GB"] for r in rows)]),
           line(["計算機の負荷（始め → 終わり）", *("%s → %s" % (r["load_start"], r["load_end"]) for r in rows)])]
    for k in parts:
        out.append(line([k, *("%.1f 分（%.0f %%）" % (r["parts"][k]["wall_s"]/60, 100*r["parts"][k]["wall_s"]/r["wall_s"]) if k in r["parts"] else "—"
                              for r in rows)]))
    return "\n".join(out)


def main(argv: list[str] | None = None) -> int:
    argv = sys.argv[1:] if argv is None else argv
    own, rest = (argv[:argv.index("--")], argv[argv.index("--") + 1:]) if "--" in argv else (argv, [])
    ap = argparse.ArgumentParser(prog="cost_run.py", description="走りの費用を記録する（計算の中身に触れない）")
    ap.add_argument("--out")
    ap.add_argument("--every", type=float, default=0.02)
    ap.add_argument("--table", nargs="+", metavar="記録")
    a = ap.parse_args(own)
    if a.table:
        print(table(a.table))
        return 0
    if not a.out or not rest or not 0.001 <= a.every <= 10:
        print("使い方：cost_run.py --out <記録.json> -- <台本.py> 引数 …", file=sys.stderr)
        return 2
    return run(rest[0], rest[1:], a.out, a.every)


if __name__ == "__main__":
    sys.exit(main())
