#!/usr/bin/env python3
"""走りの本を名で追う（#1046）。台本が記録に行を足し、show が 予定・済み・走行中・止まった・始めない を名で並べる。標準の部品だけ。

台本の側：
    n = run_names.Namae(OUT + "/namae.jsonl", {"M4": [本の名, ...], "S": [...]}, "P 統括")   # 組ごとの始まるはずの本と、止まった時の渡し先。どれも空にできない
    n.hajime(name) ／ n.sumi(name)
    n.tome(組の名の並び, tomatta=[止まった本])   # 組を止めた時。まだ始まっていないその組の本を「始めない」にし、渡す 1 行を出す
    n.hajimenai([本の名])                        # 台帳・メモリ・木の待ちで、始まらないと分かった時（後で hajime が来れば走行中に戻る）
渡す行と記録には、値も訳の字も入れない（名だけ）。渡す期限は「分かったその回のうち」。

読む側（何も書かない）：python3 -I tools/ops/run_names.py show OUT/namae.jsonl
    符号 0：止まった・始めないが無い。4：在る（渡す行も出す）。2：記録が無い・読めない。"""
import json, os, sys, threading, time

KIGEN = "分かったその回のうち"


def _start(pid):
    """プロセスの始まりの刻み（同じ PID の別のプロセスと分けるため）。居なければ None"""
    try:
        with open(f"/proc/{pid}/stat") as f:
            x = f.read().rsplit(")", 1)[1].split()
    except (OSError, IndexError):
        return None
    return None if x[0] in "ZX" else x[19]


def read(path):
    """記録を読んで (組→本の名, 本の名→状態, 渡し先, 台本の (pid, 始まり))。書きかけの行は飛ばす"""
    kumi, st, to, who = {}, {}, None, None
    with open(path, encoding="utf-8") as f:
        for line in f:
            try:
                e = json.loads(line)
            except ValueError:
                continue
            if e["e"] == "yotei":
                to, who = e["watashisaki"], (e["pid"], e["start"])
                for k, names in e["kumi"].items():
                    kumi[k] = names
                    for x in names:
                        st.setdefault(x, "予定")
            elif e["e"] in ("走行中", "済み", "止まった", "始めない"):
                for x in e["names"]:
                    st[x] = e["e"]
    if to is None:
        raise ValueError("予定の行が無い")
    return kumi, st, to, who


def okuru(kumi, st, to, only=None):
    """渡す行（組ごと）。止まった本も始めない本も無い組は出さない"""
    out = []
    for k, names in kumi.items():
        if only is not None and k not in only:
            continue
        a, b = ([x for x in names if st[x] == s] for s in ("止まった", "始めない"))
        if a or b:
            out.append(f"{to} へ 1 行（{KIGEN}）：組 {k}｜止まった本 {'・'.join(a) or '無し'}｜始まらない本 {'・'.join(b) or '無し'}")
    return out


class Namae:
    def __init__(self, path, kumi, watashisaki):
        kumi = {k: list(v) for k, v in kumi.items()}
        names = [x for v in kumi.values() for x in v]
        if not str(watashisaki).strip() or not kumi or not all(kumi.values()) or len(set(names)) != len(names):
            raise ValueError("始まるはずの本の名（組ごと、重なり無し）と、渡し先が要る")
        self.path, self.lock = path, threading.RLock()
        self._write(e="yotei", kumi=kumi, watashisaki=watashisaki, pid=os.getpid(), start=_start(os.getpid()))

    def _write(self, **e):
        line = json.dumps(dict(utc=time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()), **e), ensure_ascii=False)
        with self.lock, open(self.path, "a+b") as f:
            if f.seek(0, 2):
                f.seek(-1, 2)
                if f.read(1) != b"\n":   # 前の書きかけの行に続けて書かない
                    line = "\n" + line
            f.write((line + "\n").encode())

    def _set(self, state, names):
        with self.lock:
            st = read(self.path)[1]
            bad = [x for x in names if x not in st]
            if bad:
                raise ValueError("予定に無い名：" + "・".join(bad))
            self._write(e=state, names=list(names))

    def hajime(self, name):
        self._set("走行中", [name])

    def sumi(self, name):
        self._set("済み", [name])

    def tome(self, kumi, tomatta=()):
        """組を止めた（または 1 本が終わりの前に止まった）。渡す行を出して返す"""
        with self.lock:
            if tomatta:
                self._set("止まった", tomatta)
            all_, st, to, _ = read(self.path)
            rest = [x for k in kumi for x in all_[k] if st[x] == "予定"]
            if not rest and not tomatta:
                return []   # 前に渡した物を、くり返し出さない
            if rest:
                self._set("始めない", rest)
            all_, st, to, _ = read(self.path)
            lines = okuru(all_, st, to, set(kumi))
        for x in lines:
            print(x, flush=True)
        return lines

    def hajimenai(self, names):
        with self.lock:
            st = read(self.path)[1]
            names = [x for x in names if st.get(x) == "予定"]
            if not names:
                return []
            self._set("始めない", names)
            all_, st, to, _ = read(self.path)
            lines = okuru(all_, st, to, {k for k, v in all_.items() if set(v) & set(names)})
        for x in lines:
            print(x, flush=True)
        return lines


def show(path, out=print):
    try:
        kumi, st, to, (pid, start) = read(path)
    except (OSError, ValueError, KeyError) as e:
        out(f"記録が読めない：{type(e).__name__}")
        return 2
    for s in ("予定", "済み", "走行中", "止まった", "始めない"):
        names = [x for v in kumi.values() for x in v if st[x] == s]
        out(f"{s}（{len(names)}）：{'・'.join(names) or '無し'}")
    lines = okuru(kumi, st, to)
    nokori = [x for x, s in st.items() if s in ("予定", "走行中")]
    if nokori and (start is None or _start(pid) != start):
        lines.append(f"{to} へ 1 行（{KIGEN}）：台本のプロセスが居ないのに、終わっていない本が在る（{'・'.join(nokori)}）。止まった疑い")
    for x in lines:
        out(x)
    return 4 if lines else 0


if __name__ == "__main__":
    if len(sys.argv) != 3 or sys.argv[1] != "show":
        print("usage: run_names.py show RECORD")
        sys.exit(2)
    sys.exit(show(sys.argv[2]))
