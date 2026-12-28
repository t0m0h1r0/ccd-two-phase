#!/usr/bin/env python3
"""走りの本を名で追う（#1046）。台本が記録に行を足し、show が 予定・済み・走行中・止まった・始めない を名で並べる。標準の部品だけ。

台本の側：
    n = run_names.Namae(OUT + "/namae.jsonl", {"M4": [本の名, ...], "S": [...]}, "P 統括")   # 組ごとの始まるはずの本と、止まった時の渡し先。どれも空にできない
    n.hajime(name) ／ n.sumi(name)          # hajime の行には書いたプロセス（PID・始まりの刻み・起動の印・PID の名前空間）を残す。
                                            # 居なくなった本は「止まった」に数える。居るか確かめられない本は「分からない」と出して鳴る
    n.tome(組の名の並び, tomatta=[止まった本])   # 組を止めた時。まだ始まっていないその組の本を「始めない」にし、渡す 1 行を出す
    n.hajimenai([本の名], tori=[])               # 台帳・メモリ・木の待ちで、始まらないと分かった時（後で hajime が来れば走行中に戻る）。
                                                 # tori は、hajime を呼んだ後で始められなかった本（呼ぶ側の本だけ）
同時に何本も流す台本は、「組が止まったかを見る」と hajime を n.lock の中で続けて行う（組を止める側は、止めた印を置いてから tome を呼ぶ）。
渡す行と記録には、値も訳の字も入れない（名だけ）。渡す期限は「分かったその回のうち」。
段 2：`Namae` の始めに、記録の道の上に `session-<役の字>` と `.arh-team` の印の場所が在れば、その場所の `.arh-hashiri` に記録の道と役を 1 行足す
（基盤の Stop の hook が、送っていない知らせを読む）。無ければ、足せなければ、「hook は見ない」と 1 行出す。走りは止めない。

読む側（何も書かない）：python3 -I tools/ops/run_names.py show OUT/namae.jsonl
    符号 0：止まった・始めないが無い。4：在る（渡す行も出す）か、読めない行か「分からない」本が在る。2：記録が無い・予定の行が無い。"""
import json, os, re, sys, threading, time

KIGEN = "分かったその回のうち"


def _start(pid):
    """(居るか, 始まりの刻み)。居るかは True／False（無い・終わった）／None（/proc が読めず、分からない）"""
    try:
        with open(f"/proc/{int(pid)}/stat") as f:
            x = f.read().rsplit(")", 1)[1].split()
        return (False, None) if x[0] in "ZX" else (True, x[19])
    except (FileNotFoundError, ProcessLookupError):
        return False, None
    except (OSError, ValueError, TypeError, IndexError, OverflowError):
        return None, None


def _boot():
    try:
        with open("/proc/sys/kernel/random/boot_id") as f:
            return f.read().strip() or None
    except OSError:
        return None


def _ns():
    try:
        return os.readlink("/proc/self/ns/pid")
    except OSError:
        return None


def _init():
    """起動の印の片方：/proc/1 の始まりの刻み（入れ物の再起動で替わる。もう片方の boot_id は、機械の再起動で替わる）。読めなければ None"""
    return _start(1)[1]


def _watashi():
    """行に残す、書くプロセスの欄。boot・init（起動の印）と ns は環境の識別：手元の記録だけに置き、画面や報告に出さない"""
    return dict(pid=os.getpid(), start=_start(os.getpid())[1], boot=_boot(), init=_init(), ns=_ns())


def ikiteru(e):
    """行を書いたプロセスが、True：居る／False：居ない／None：分からない。
    まず起動の印（boot・init）を見る：どちらかが今と違えば居ない。印が行に無い・今の印が読めない時は分からない。印が同じで、ほかの欄が欠ける・
    PID の名前空間が違う・/proc が読めない（無い、以外）時も分からない。同じ PID でも刻みが違えば居ない"""
    boot, init = _boot(), _init()
    if any(e.get(k) and now and e[k] != now for k, now in (("boot", boot), ("init", init))):
        return False
    if not (e.get("boot") and e.get("init") and boot and init):
        return None
    if not (e.get("pid") and e.get("start") and e.get("ns")) or e["ns"] != _ns():
        return None
    iru, start = _start(e["pid"])
    if not iru:
        return iru
    return start == e["start"]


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
    """記録を読んで (組→本の名, 本の名→状態, 渡し先, 予定の行, 書いた台本が居ない走行中の名, 読めない行の数, 居るか分からない走行中の名)。
    読めない行（書きかけ・字の途中で切れた行・形の違う行）は飛ばして数える。予定の行を重ねた時は、名を足し合わせる（減らない）"""
    kumi, st, writer, to, who, broken = {}, {}, {}, None, None, 0
    with open(path, encoding="utf-8", errors="replace") as f:
        for line in f:
            try:
                e = json.loads(line)
                if e["e"] == "yotei":
                    add = {str(k): [str(x) for x in v] for k, v in e["kumi"].items()}
                    to, who = e["watashisaki"], e
                    for k, names in add.items():
                        kumi[k] = list(dict.fromkeys(kumi.get(k, []) + names))
                        for x in names:
                            st.setdefault(x, "予定")
                elif e["e"] in ("走行中", "済み", "止まった", "始めない"):
                    for x in [str(x) for x in e["names"]]:
                        st[x] = e["e"]
                        writer[x] = e
            except (ValueError, KeyError, TypeError, AttributeError):
                broken += 1
    if to is None:
        raise ValueError("予定の行が無い")
    iru = {x: ikiteru(writer[x]) for x, s in st.items() if s == "走行中"}
    shinda = [x for x, v in iru.items() if v is False]
    for x in shinda:
        st[x] = "止まった"
    return kumi, st, to, who, shinda, broken, [x for x, v in iru.items() if v is None]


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
        self.me = _watashi()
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
            all_, st, _, _, shinda = read(self.path)[:5]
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
        kumi, st, to, yotei, shinda, broken, fumei = read(path)
    except (OSError, ValueError) as e:
        out(f"記録が読めない：{type(e).__name__}")
        return 2
    for s in ("予定", "済み", "走行中", "止まった", "始めない"):
        names = [x for v in kumi.values() for x in v if st[x] == s]
        out(f"{s}（{len(names)}）：{'・'.join(names) or '無し'}")
    if shinda:
        out(f"止まったのうち、走行中のまま台本のプロセスが居ない本（止まった疑い）：{'・'.join(shinda)}")
    lines = okuru(kumi, st, to)
    nokori = [x for x, s in st.items() if s == "予定"]
    iru = ikiteru(yotei) if nokori else True
    if iru is False:
        lines.append(f"{to} へ 1 行（{KIGEN}）：台本のプロセスが居ないのに、始まっていない本が在る（{'・'.join(nokori)}）。止まった疑い")
    elif iru is None:
        lines.append(f"分からない：台本のプロセスが居るか確かめられず、始まっていない本が在る（{'・'.join(nokori)}）。人が見る")
    if fumei:
        lines.append(f"分からない：走行中の本の台本が居るか確かめられない（{'・'.join(fumei)}）。人が見る")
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
