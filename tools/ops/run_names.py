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
    符号 0：止まった・始めないが無い。4：在る（渡す行も出す）か、読めない行か「分からない」本が在る。2：記録が無い・予定の行が無い。

起こす側（担当の会話が、後ろの命令として流す。本ごとに 1 回起きて終わる。常駐しない）：
    符号 5 ＝ まだ走っている。画面に「失敗」と出ても、走りの失敗ではない。出た命令で待ち直す。
    台本が生きている記録には、okosu は 2 本目を起こさない。
    python3 -I tools/ops/run_names.py okosu OUT/namae.jsonl --mikomi 秒 -- 台本の命令 ...
    python3 -I tools/ops/run_names.py matsu OUT/namae.jsonl --yonda N --mikomi 秒
    okosu は台本を切り離して起こし（出力は --log、無ければ 記録.log）、予定の行を待ってから matsu と同じに待つ。
    matsu は、記録の N 字節目より後に済み・止まった・始めないが出るか、台本が居なくなると、名と次の命令を出して終わる。
    --mikomi は次の本の終わりまでの見込み。何も起きないままその 2 倍を超えたら、止まりの疑いを出して終わる（掛け直しをまたいで数える：--hajimari）。
    後ろの命令の時間の上限（最大 2 時間）で切られないよう、1 回の待ちは --uchikiri 秒（既定・最大 6600）で自分で終わる。
    符号 0：知らせが済みだけ、または新しい知らせ無しで終わった。4：止まった・始めない・台本が居ないのに残りが在る・読めない行。
    5：打ち切り（走りは続いている。掛け直す）。3：掛け直さずに見る（見込みの 2 倍を超えた、または打ち切りの時に全部の本が済みか止まった）。2：待てない。"""
import argparse, json, os, re, shlex, subprocess, sys, threading, time

KIGEN = "分かったその回のうち"


def _start(pid):
    """プロセスの始まりの刻み（同じ PID の別のプロセスと分けるため）。居ない・読めなければ None"""
    return _proc(pid)[1]


def _proc(pid):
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
    return _start(1)


def _watashi():
    """行に残す、書くプロセスの欄。boot・init（起動の印）と ns は環境の識別：手元の記録だけに置き、画面や報告に出さない"""
    return dict(pid=os.getpid(), start=_start(os.getpid()), boot=_boot(), init=_init(), ns=_ns())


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
    iru, start = _proc(e["pid"])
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
            try:   # 知らせの字が出せなくても、走りは止めない
                print("hook は見ない（5 役の場所の .arh-hashiri に足せない記録）", flush=True)
            except (OSError, ValueError):
                pass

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


def _bytes(path):
    with open(path, "rb") as f:
        b = f.read()
    return b[:b.rfind(b"\n") + 1]   # 書きかけの行は、次に読む


def _events(b):
    """(行の中身か、読めなければ None) の並び"""
    for line in b.split(b"\n")[:-1]:
        if not line:
            continue
        try:
            e = json.loads(line.decode("utf-8", errors="replace"))
            e["e"]
            if e["e"] in ("走行中", "済み", "止まった", "始めない"):
                e["names"] = [str(x) for x in e["names"]]
        except (ValueError, KeyError, TypeError):
            e = None
        yield e


def _miru(path):
    """(read の結果, 台本が居るか)。台本が居ないと見た後で読み直し、終わる直前の行を落とさない"""
    while True:
        e = read(path)[3]
        pid, start = e.get("pid"), e.get("start")
        iru = start is not None and _start(pid) == start
        r = read(path)
        if not iru:
            return r, False
        if start is not None and _start(pid) == start:
            return r, True


def _fureta(b):
    """今の台本（最後の予定の行を書いたプロセス）が行を書いた本。ほかの本の状態は、前の台本の物"""
    ev = [e for e in _events(b) if e]
    ima = [(e.get("pid"), e.get("start")) for e in ev if e["e"] == "yotei"][-1:]
    return {x for e in ev if "names" in e and [(e.get("pid"), e.get("start"))] == ima for x in e["names"]}


def _totta(path):
    """(記録の字, read の結果, 台本が居るか)。読む間に記録が伸びたら読み直し、3 つを同じ所でそろえる"""
    while True:
        b = _bytes(path)
        r, iru = _miru(path)
        if _bytes(path) == b:
            return b, r, iru


def _shirase(path, yonda):
    """yonda より後の知らせ。無ければ None。在れば (出す行, 符号, 次に読む所, 台本が居るか, 全部済んだか)"""
    b, (kumi, st, to, _, shinda, _, fumei), iru = _totta(path)
    fureta = _fureta(b)
    if yonda < 0 or yonda > len(b) or (yonda and b[yonda - 1:yonda] != b"\n"):
        raise ValueError("--yonda が記録の行の切れ目でない（記録が替わった疑い）")
    new = list(_events(b[yonda:]))
    got = {s: list(dict.fromkeys(x for e in new if e and e["e"] == s for x in e["names"])) for s in ("済み", "止まった", "始めない")}
    # 行に残らない止まり（書いた台本が居ない走行中の本）。台本が生きている時は、流し直しか走行中の行が新しい時だけ知らせる
    nagashi = any(e and e["e"] == "yotei" for e in new)
    hajime = {x for e in new if e and e["e"] == "走行中" for x in e["names"]}
    dead = [x for x in shinda if not iru or nagashi or x in hajime]
    got["止まった"] = list(dict.fromkeys(got["止まった"] + dead))
    broken = sum(e is None for e in new)
    # 流し直しでは、前の台本の「済み・止まった・始めない」は、今の台本が触れるまで残りの本
    nokori = [x for x, s in st.items() if s in ("予定", "走行中") or x not in fureta]
    owari = all(v == "済み" and x in fureta for x, v in st.items())   # 止まった本が残る間は、台本が居なくなるまで待つ
    if iru and not owari and not broken and not any(got.values()):
        return None
    out = [f"{s}（{len(v)}）：{'・'.join(v)}" for s, v in got.items() if v]
    bad = bool(got["止まった"] or got["始めない"] or broken)
    mada = [x for x, s in st.items() if s == "予定" or x not in fureta]
    if not iru:
        out.append("台本のプロセスは居ない")
        if nokori:
            bad = True
    touched = {k for k, v in kumi.items() if set(v) & set(got["止まった"] + got["始めない"] + ([] if iru else nokori))}
    out += okuru(kumi, st, to, touched)
    if not iru and fumei:   # 起動の印が無い行などで、止まったと言い切れない走行中の本。名を落とさない
        bad = True
        out.append(f"分からない：走行中の本の台本が居るか確かめられない（{'・'.join(fumei)}）。人が見る")
        out.append(f"{to} へ 1 行（{KIGEN}）：台本のプロセスが居ないのに、止まったか分からない本が在る（{'・'.join(fumei)}）。人が見る")
    if not iru and mada:
        out.append(f"{to} へ 1 行（{KIGEN}）：台本のプロセスが居ないのに、始まっていない本が在る（{'・'.join(mada)}）。止まった疑い")
    if broken:
        out.append(f"読めない行が {broken} 行在る。記録を人が見る")
    return out, 4 if bad else 0, len(b), iru, owari


KANKAKU = 10.0
UCHIKIRI = 6600.0   # 後ろの命令の時間の上限（最大 7200 秒）より十分手前
NAGASHIKATA = "次に流す命令（後ろの命令で。run_in_background: true、timeout: 7200000）："


def _tsugi(path, yonda, mikomi, kankaku, uchikiri, hajimari=None):
    cmd = ["python3", "-I", os.path.abspath(__file__), "matsu", os.path.abspath(path), "--yonda", str(yonda), "--mikomi", f"{mikomi:g}"]
    if kankaku != KANKAKU:
        cmd += ["--kankaku", f"{kankaku:g}"]
    if uchikiri != UCHIKIRI:
        cmd += ["--uchikiri", f"{uchikiri:g}"]
    if hajimari is not None:
        cmd += ["--hajimari", f"{hajimari:.3f}"]
    return " ".join(map(shlex.quote, cmd))


def _show_cmd(path):
    return "状態：python3 -I " + shlex.quote(os.path.abspath(__file__)) + " show " + shlex.quote(os.path.abspath(path))


def matsu(path, yonda, mikomi, kankaku=KANKAKU, uchikiri=UCHIKIRI, hajimari=None, t0=None):
    """hajimari：何も起きていない待ちの始まり（時刻）。知らせが出るまで、掛け直しをまたいで同じ値。t0：この命令の始まり（monotonic）"""
    hajimari = time.time() if hajimari is None else hajimari
    kiri = (time.monotonic() if t0 is None else t0) + uchikiri
    try:
        while True:
            got = _shirase(path, yonda)
            if got:
                time.sleep(kankaku)   # 続けて書かれる行（止まった → 始めない）を 1 回にまとめる
                out, code, pos, iru, owari = _shirase(path, yonda) or got
                break
            nokori_sec = hajimari + 2 * mikomi - time.time()
            if nokori_sec <= 0:
                print(f"何も起きないまま上限（見込み {mikomi:g} 秒の 2 倍）を超えた。止まりの疑い。掛け直さない。show と台本を見て、渡し先へ。")
                b, (_, st, *_), _ = _totta(path)
                fureta = _fureta(b)
                for midashi, v in (("流れている本", [x for x, s in st.items() if s == "走行中"]),
                                   ("始まっていない本", [x for x, s in st.items() if s in ("予定", "始めない") or (s != "走行中" and x not in fureta)])):
                    if v:
                        print(f"{midashi}（{len(v)}）：{'・'.join(v)}")
                print("show で流れていると分かれば、直前の matsu の命令の --mikomi を長くし、--hajimari を外して待ち直す。")
                print(_show_cmd(path), flush=True)
                return 3
            if time.monotonic() >= kiri:
                b, (_, st, *_), iru = _totta(path)
                if not iru:
                    continue   # 次の周で、台本が居ない知らせになる
                hashiru = [x for x, s in st.items() if s == "走行中"]
                fureta = _fureta(b)
                # 本の前の道具の走り・本と本の間・台帳の待ちは、流れている本が無くても走りは続く
                if not hashiru and all(s in ("済み", "止まった") and x in fureta for x, s in st.items()):
                    print("待ちを打ち切る：流れている本も、始まっていない本も無い。掛け直さない。show と台本を見る")
                    print(_show_cmd(path), flush=True)
                    return 3
                print(f"まだ走っている（{len(hashiru)}）：{'・'.join(hashiru)}" if hashiru else "まだ走っている（流れている本は無い。台本は居て、始まっていない本が在る）")
                print(NAGASHIKATA)
                print(_tsugi(path, yonda, mikomi, kankaku, uchikiri, hajimari), flush=True)
                return 5
            time.sleep(max(0.0, min(kankaku, nokori_sec, kiri - time.monotonic())))
    except (OSError, ValueError) as e:
        print(f"待てない：{type(e).__name__}：{e if isinstance(e, ValueError) else '記録が読めない'}", flush=True)
        return 2
    for x in out:
        print(x)
    if iru and not owari:
        print(NAGASHIKATA)
        print(_tsugi(path, pos, mikomi, kankaku, uchikiri))
    else:
        print("次の待ちは要らない（" + ("台本が居ない" if not iru else "全部済んだ") + "）")
    sys.stdout.flush()
    return code


def okosu(path, cmd, mikomi, log=None, yotei_machi=600.0, kankaku=KANKAKU, uchikiri=UCHIKIRI):
    """台本を切り離して起こし（2 回 fork。待ちの命令の子孫にも組にも残さない）、この起動の予定の行を待ってから matsu"""
    t0, hajimari = time.monotonic(), time.time()
    path = os.path.abspath(path)
    log = os.path.abspath(log or path + ".log")
    try:
        yonda = len(_bytes(path)) if os.path.exists(path) else 0
        try:
            e = read(path)[3]
            mae, hajime = e.get("pid"), e.get("start")
        except (FileNotFoundError, ValueError):
            mae, hajime = None, None   # 記録が無い・予定の行が無い
        if hajime is not None and _start(mae) == hajime:
            print(f"起こさない：この記録の台本（PID {mae}）が生きている。状態は show で見る。待つだけなら次の命令")
            print(_tsugi(path, 0, mikomi, kankaku, uchikiri), flush=True)   # 0 から：まだ読んでいない停止を飛ばさない
            return 2
        out = open(log, "ab")
    except OSError as e:
        print(f"起こさない：記録か出力の置き場が使えない（{type(e).__name__}）", flush=True)
        return 2
    r, w = os.pipe()
    sys.stdout.flush()
    mid = os.fork()
    if mid == 0:
        try:
            os.setsid()
            p = subprocess.Popen(cmd, stdin=subprocess.DEVNULL, stdout=out, stderr=out)
            os.write(w, f"{p.pid} {_start(p.pid)}".encode())
        except BaseException as e:
            os.write(w, f"0 {type(e).__name__}".encode())
        finally:
            os._exit(0)
    os.close(w)
    out.close()
    with os.fdopen(r) as f:
        got = f.read().split()
    os.waitpid(mid, 0)
    if len(got) != 2 or got[0] == "0":
        print(f"台本を起こせない（{got[-1] if got else '分からない'}）", flush=True)
        return 2
    pid, start = int(got[0]), got[1]
    print(f"起こした：PID {pid}。予定の行を待っている。ここで切れたら、台本は起こし直さず、今の予定の行が記録に出てから matsu --yonda 0（出力の記録：{log}）", flush=True)
    yotei_machi = min(yotei_machi, uchikiri)
    end = t0 + yotei_machi
    while True:
        iru = _start(pid) == start
        try:
            if any(e and e["e"] == "yotei" for e in _events(_bytes(path)[yonda:])):
                break
        except OSError:
            pass
        if not iru:
            print(f"台本が、予定の行を書かずに終わった。出力の記録 {log} を見る", flush=True)
            return 2
        if time.monotonic() >= end:
            print(f"予定の行が {yotei_machi:g} 秒出ない。台本（PID {pid}）は生きたまま。出力の記録 {log} を見る", flush=True)
            return 2
        time.sleep(min(kankaku, 1.0))
    # 前の走りの記録を見る命令にならないよう、今の予定の行を見た後で出す
    print("予定の行が出た。この待ちが知らせの前に切れたら流す命令（台本は起こし直さない。run_in_background: true、timeout: 7200000）：")
    print(_tsugi(path, yonda, mikomi, kankaku, uchikiri, hajimari), flush=True)
    return matsu(path, yonda, mikomi, kankaku, uchikiri, hajimari, t0)


def main(argv):
    if len(argv) == 2 and argv[0] == "show":
        return show(argv[1])
    cmd = []
    if argv[:1] == ["okosu"] and "--" in argv:
        i = argv.index("--")
        argv, cmd = argv[:i], argv[i + 1:]
    ap = argparse.ArgumentParser(prog="run_names.py", usage="run_names.py show RECORD | okosu RECORD --mikomi 秒 -- 命令 ... | matsu RECORD --yonda N --mikomi 秒")
    ap.add_argument("nani", choices=["okosu", "matsu"])
    ap.add_argument("record")
    ap.add_argument("--mikomi", type=float, required=True)
    ap.add_argument("--kankaku", type=float, default=KANKAKU)
    ap.add_argument("--yonda", type=int)
    ap.add_argument("--uchikiri", type=float, default=UCHIKIRI)
    ap.add_argument("--hajimari", type=float)
    ap.add_argument("--log")
    ap.add_argument("--yotei-machi", type=float, default=600.0)
    a = ap.parse_args(argv)
    if not (a.mikomi > 0 and a.kankaku > 0 and a.yotei_machi > 0):
        ap.error("秒は正の数")
    if not 0 < a.uchikiri <= UCHIKIRI:
        ap.error(f"--uchikiri は {UCHIKIRI:g} 秒以下（短くするだけ）")
    if a.hajimari is not None and not 0 < a.hajimari <= time.time() + 60:
        ap.error("--hajimari が今より先（出力の命令をそのまま流す）")
    if a.nani == "matsu":
        if a.yonda is None:
            ap.error("matsu には --yonda が要る（始めは 0）")
        return matsu(a.record, a.yonda, a.mikomi, a.kankaku, a.uchikiri, a.hajimari)
    if not cmd:
        ap.error("okosu には -- の後ろに台本の命令が要る")
    return okosu(a.record, cmd, a.mikomi, a.log, a.yotei_machi, a.kankaku, a.uchikiri)


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
