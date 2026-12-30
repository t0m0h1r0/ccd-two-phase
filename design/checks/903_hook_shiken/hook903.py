#!/usr/bin/env python3
"""#903 の試し用。台帳の外の python・pip・pytest と、sed -i / perl -pi を、流れる前に止める形の試作。

**どの設定にも登録していない。** 標準入力に {"tool_name":..., "tool_input":{...}} を受け、止めるなら終了 2 と理由 1 行。
命令は字として読むだけで、何も流さない。
"""

from __future__ import annotations

import json
import re
import shlex
import sys

PY = re.compile(r"^(python(\d+(\.\d+)*)?|pip3?|pytest|uv|poetry)$")
SHELLS = {"bash", "sh", "zsh", "dash"}
SHARED = "/opt/arh-tool/"
KEYWORDS = {"do", "then", "else", "elif", "if", "while", "until", "!", "{", "}", "done", "fi"}
SEPS = {";", "&&", "||", "|", "&", "(", ")", "|&", ";;"}


class Block(Exception):
    pass


def base(w: str) -> str:
    return w.rsplit("/", 1)[-1]


def heredocs(cmd: str) -> tuple[str, list[tuple[str, str]]]:
    """ヒアドキュメントの本文を抜く。返り値：残りの字と、(開いた行, 本文) の並び。"""
    out, bodies, lines, i = [], [], cmd.split("\n"), 0
    while i < len(lines):
        line = lines[i]
        out.append(line)
        i += 1
        for m in re.finditer(r"(?<!<)<<-?\s*(['\"]?)([A-Za-z_]\w*)\1", line):
            body = []
            while i < len(lines) and lines[i].strip() != m.group(2):
                body.append(lines[i])
                i += 1
            i += 1
            bodies.append((line, "\n".join(body)))
    return "\n".join(out), bodies


def lift(cmd: str) -> tuple[str, list[str]]:
    """引用の外の改行を ; にし、$( ) と逆引用符の中身を取り出す（単引用の中は字のまま）。"""
    out, inner, q, i, n = [], [], "", 0, len(cmd)
    while i < n:
        c = cmd[i]
        if c == "\\" and q != "'" and i + 1 < n:
            out.append(" " if cmd[i + 1] == "\n" else cmd[i:i + 2])
            i += 2
            continue
        if q != "'" and cmd.startswith("$(", i):
            depth, j = 1, i + 2
            while j < n and depth:
                depth += {"(": 1, ")": -1}.get(cmd[j], 0)
                j += 1
            inner.append(cmd[i + 2:j - 1])
            out.append("SUBST")
            i = j
            continue
        if q != "'" and c == "`":
            j = cmd.find("`", i + 1)
            j = n if j < 0 else j
            inner.append(cmd[i + 1:j])
            out.append("SUBST")
            i = j + 1
            continue
        if c in "'\"":
            q = "" if q == c else (q or c)
        out.append(";" if c == "\n" and not q else c)
        i += 1
    return "".join(out), inner


def tokens(text: str) -> list[str]:
    lex = shlex.shlex(text, posix=True, punctuation_chars=True)
    lex.whitespace_split = True
    return list(lex)


def check(cmd: str) -> None:
    text, bodies = heredocs(cmd)
    for opener, body in bodies:
        head = opener.split("<<", 1)[0]
        if any(base(w) in SHELLS for w in head.split()):
            check(body)
    text, inner = lift(text)
    for s in inner:
        check(s)
    try:
        toks = tokens(text)
    except ValueError:
        if re.search(r"python|pytest|\bpip\b|\bsed\b|\bperl\b", text):
            raise Block("命令の字を読めない（python・sed の字が在る）")
        return
    seg: list[str] = []
    for t in toks + [";"]:
        if t in SEPS:
            simple(seg)
            seg = []
        else:
            seg.append(t)


def simple(w: list[str]) -> None:
    while w and (w[0] in KEYWORDS or re.match(r"^[A-Za-z_]\w*=", w[0])):
        w = w[1:]
    if not w:
        return
    head, rest = base(w[0]), w[1:]

    if head == "ledger.sh" or (head in SHELLS and rest and base(rest[0]) == "ledger.sh"):
        return                                   # 台帳の入口の下は通す
    if head == "command":
        if rest and rest[0] in ("-v", "-V"):
            return
        return simple(rest)
    if head in ("env", "nohup", "exec", "time", "stdbuf", "sudo", "setsid"):
        while rest and (rest[0].startswith("-") or "=" in rest[0]):
            rest = rest[2:] if rest[0] in ("-u", "-C") else rest[1:]
        return simple(rest)
    if head in ("timeout", "nice", "ionice", "xargs"):
        while rest and rest[0].startswith("-"):
            rest = rest[2:] if rest[0] in ("-n", "-k", "-s", "-I", "-P", "-c") else rest[1:]
        if head == "timeout":
            rest = rest[1:]                      # 時間の字
        return simple(rest)
    if head == "find":
        for i, a in enumerate(rest):
            if a in ("-exec", "-execdir", "-ok"):
                simple(rest[i + 1:])
        return
    if head in SHELLS:
        for i, a in enumerate(rest):
            if a.startswith("-") and not a.startswith("--") and "c" in a and i + 1 < len(rest):
                check(rest[i + 1])
                return
        return                                   # 台本の中身は読まない（見逃しの口）
    if head == "eval":
        return check(" ".join(rest))
    if head == "sed":
        skip = False
        for a in rest:
            if skip:
                skip = False
            elif a.startswith("--in-place"):
                raise Block("sed -i（在る字の替えは編集の道具で）")
            elif a.startswith("-") and not a.startswith("--") and len(a) > 1:
                for k, ch in enumerate(a[1:], 1):
                    if ch == "i":
                        raise Block("sed -i（在る字の替えは編集の道具で）")
                    if ch in "ef":
                        skip = k == len(a) - 1
                        break
        return
    if head == "perl":
        flags = "".join(a[1:] for a in rest if re.match(r"^-[A-Za-z]", a))
        if "i" in flags and ("p" in flags or "n" in flags):
            raise Block("perl -pi（在る字の替えは編集の道具で）")
        return
    if PY.match(head):
        args = [a for a in rest if a != "-I"]
        if "-I" in rest and args and args[0].startswith(SHARED) and ".." not in args[0]:
            return                               # 共有の道具の写しを、その道のまま呼ぶ形
        raise Block(f"{head} は台帳の入口（ledger.sh run …）の下でだけ流す")
    if head.endswith(".py"):
        raise Block("python の台本の直の実行は、台帳の入口の下で")


def main() -> int:
    d = json.load(sys.stdin)
    if d.get("tool_name") != "Bash":
        return 0
    try:
        check(str(d.get("tool_input", {}).get("command", "")))
    except Block as e:
        print(f"止めた：{e}", file=sys.stderr)
        return 2
    return 0


if __name__ == "__main__":
    sys.exit(main())
