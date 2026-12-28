#!/usr/bin/env python3
"""走りの本を名で追う（#1046）。台本が記録に行を足し、show が 予定・済み・走行中・止まった・始めない を名で並べる。標準の部品だけ。

台本の側：
    n = run_names.Namae(OUT + "/namae.jsonl", {"M4": [本の名, ...], "S": [...]}, "P 統括")   # 組ごとの始まるはずの本と、止まった時の渡し先。どれも空にできない
    n.hajime(name) ／ n.sumi(name)          # hajime の行には書いたプロセスを残す。居なくなった本は「止まった」に数える
    n.tome(組の名の並び, tomatta=[止まった本])   # 組を止めた時。まだ始まっていないその組の本を「始めない」にし、渡す 1 行を出す
    n.hajimenai([本の名], tori=[])               # 台帳・メモリ・木の待ちで、始まらないと分かった時（後で hajime が来れば走行中に戻る）。
                                                 # tori は、hajime を呼んだ後で始められなかった本（呼ぶ側の本だけ）
同時に何本も流す台本は、「組が止まったかを見る」と hajime を n.lock の中で続けて行う（組を止める側は、止めた印を置いてから tome を呼ぶ）。
渡す行と記録には、値も訳の字も入れない（名だけ）。渡す期限は「分かったその回のうち」。
段 2：`Namae` の始めに、記録の道の上に `session-<役の字>` と `.arh-team` の印の場所が在れば、その場所の `.arh-hashiri` に記録の道と役を 1 行足す
（基盤の Stop の hook が、送っていない知らせを読む）。無ければ、足せなければ、「hook は見ない」と 1 行出す。走りは止めない。

読む側（何も書かない）：python3 -I tools/ops/run_names.py show OUT/namae.jsonl
    符号 0：止まった・始めないが無い。4：在る（渡す行も出す）か、読めない行が在る。2：記録が無い・予定の行が無い。"""
import json, os, re, sys, threading, time

KIGEN = "分かったその回のうち"


def _start(pid):
    """プロセスの始まりの刻み（同じ PID の別のプロセスと分けるため）。居なければ None"""
    try:
        with open(f"/proc/{pid}/stat") as f:
            x = f.read().rsplit(")", 1)[1].split()
    except (OSError, IndexError):
        return None
    return None if x[0] in "ZX" else x[19]


def touroku(path):
    """記録の道を、基盤の hook が読む一覧（5 役の場所の .arh-hashiri）に 1 行足す。足せた時だけ真"""
    path = os.path.abspath(path)
    parts = path.split(os.sep)[:-1]
    roles = [m.group(1) for m in map(re.compile(r"session-([a-z])").fullmatch, parts) if m]
    d = os.path.dirname(path)
    while not os.path.isfile(os.path.join(d, ".arh-team")):
        if os.path.dirname(d) == d:
            return False
        d = os.path.dirname(d)
    if not roles:
        return False
    try:
        data = ("\n" + json.dumps(dict(path=path, role=roles[-1]), ensure_ascii=False) + "\n").encode()   # 前の書きかけの行に続けない
        fd = os.open(os.path.join(d, ".arh-hashiri"), os.O_WRONLY | os.O_APPEND | os.O_CREAT | os.O_NOFOLLOW | os.O_NONBLOCK, 0o600)
        try:
            return os.write(fd, data) == len(data)
        finally:
            os.close(fd)
    except (OSError, UnicodeError):
        return False


def read(path):
    """記録を読んで (組→本の名, 本の名→状態, 渡し先, 台本の (pid, 始まり), 書いた台本が居ない走行中の名, 読めない行の数)。
    読めない行（書きかけ・字の途中で切れた行・形の違う行）は飛ばして数える。予定の行を重ねた時は、名を足し合わせる（減らない）"""
    kumi, st, writer, to, who, broken = {}, {}, {}, None, None, 0
    with open(path, encoding="utf-8", errors="replace") as f:
        for line in f:
            try:
                e = json.loads(line)
                if e["e"] == "yotei":
                    add = {str(k): [str(x) for x in v] for k, v in e["kumi"].items()}
                    to, who = e["watashisaki"], (e["pid"], e["start"])
                    for k, names in add.items():
                        kumi[k] = list(dict.fromkeys(kumi.get(k, []) + names))
                        for x in names:
                            st.setdefault(x, "予定")
                elif e["e"] in ("走行中", "済み", "止まった", "始めない"):
                    for x in [str(x) for x in e["names"]]:
                        st[x] = e["e"]
                        writer[x] = (e.get("pid"), e.get("start"))
            except (ValueError, KeyError, TypeError, AttributeError):
                broken += 1
    if to is None:
        raise ValueError("予定の行が無い")
    shinda = [x for x, s in st.items() if s == "走行中" and (writer[x][1] is None or _start(writer[x][0]) != writer[x][1])]
    for x in shinda:
        st[x] = "止まった"
    return kumi, st, to, who, shinda, broken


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
        self.me = dict(pid=os.getpid(), start=_start(os.getpid()))
        self._write(e="yotei", kumi=kumi, watashisaki=watashisaki, **self.me)
        if not touroku(path):
            print("hook は見ない（5 役の場所の .arh-hashiri に足せない記録）", flush=True)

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
            self._write(e=state, names=list(names), **self.me)

    def hajime(self, name):
        self._set("走行中", [name])

    def sumi(self, name):
        self._set("済み", [name])

    def _watasu(self, only):
        all_, st, to = read(self.path)[:3]
        lines = okuru(all_, st, to, only)
        for x in lines:
            self._write(e="渡す", line=x)   # 行そのものも記録に残す
        return lines

    def tome(self, kumi, tomatta=()):
        """組を止めた（または 1 本が終わりの前に止まった）。渡す行を出して返す"""
        with self.lock:
            if tomatta:
                self._set("止まった", tomatta)
            all_, st, _, _, shinda, _ = read(self.path)
            names = [x for k in kumi for x in all_[k]]
            dead = [x for x in names if x in shinda]
            rest = [x for x in names if st[x] == "予定"]
            if not (rest or dead or tomatta):
                return []   # 前に渡した物を、くり返し出さない
            if dead:
                self._set("止まった", dead)
            if rest:
                self._set("始めない", rest)
            lines = self._watasu(set(kumi) | {k for k, v in all_.items() if set(v) & set(tomatta)})
        for x in lines:
            print(x, flush=True)
        return lines

    def hajimenai(self, names, tori=()):
        with self.lock:
            st = read(self.path)[1]
            names = [x for x in dict.fromkeys([*names, *tori]) if st.get(x) == "予定" or (x in tori and st.get(x) == "走行中")]
            if not names:
                return []
            self._set("始めない", names)
            all_ = read(self.path)[0]
            lines = self._watasu({k for k, v in all_.items() if set(v) & set(names)})
        for x in lines:
            print(x, flush=True)
        return lines


def show(path, out=print):
    try:
        kumi, st, to, (pid, start), shinda, broken = read(path)
    except (OSError, ValueError) as e:
        out(f"記録が読めない：{type(e).__name__}")
        return 2
    for s in ("予定", "済み", "走行中", "止まった", "始めない"):
        names = [x for v in kumi.values() for x in v if st[x] == s]
        out(f"{s}（{len(names)}）：{'・'.join(names) or '無し'}")
    if shinda:
        out(f"止まったのうち、走行中のまま台本のプロセスが居ない本：{'・'.join(shinda)}")
    lines = okuru(kumi, st, to)
    nokori = [x for x, s in st.items() if s == "予定"]
    if nokori and (start is None or _start(pid) != start):
        lines.append(f"{to} へ 1 行（{KIGEN}）：台本のプロセスが居ないのに、始まっていない本が在る（{'・'.join(nokori)}）。止まった疑い")
    if broken:
        lines.append(f"読めない行が {broken} 行在る（状態が欠けているかも知れない）。記録を人が見る")
    for x in lines:
        out(x)
    return 4 if lines else 0


if __name__ == "__main__":
    if len(sys.argv) != 3 or sys.argv[1] != "show":
        print("usage: run_names.py show RECORD")
        sys.exit(2)
    sys.exit(show(sys.argv[2]))
