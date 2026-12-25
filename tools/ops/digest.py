#!/usr/bin/env python3
"""指した時刻の後の投稿を 1 枚にまとめる（研究 #685 8053807594）。読むだけ・流した時だけ動く。

    python3 tools/ops/digest.py --since 2026-12-25T00:00:00Z            # #842・#685・#145・#757 の、その時刻の後の投稿
    python3 tools/ops/digest.py --after 8053807594                       # その投稿の後
    python3 tools/ops/digest.py --since … --issues 842 --to F --width 200 --skip 8037618708
    python3 tools/ops/digest.py --turn F                                 # 回の始めの 1 行：前に --turn で読んだ所の後。B・F には 0 も付く
    python3 tools/ops/digest.py --turn F --after 8055283439              # 初めての回だけ、始まりを指す
    python3 tools/ops/digest.py --turn F --again                         # 前の回と同じ始まりで、もう 1 度（途中で切れた時）
    python3 tools/ops/digest.py --user                                   # 0 だけ

出る物（どれも投稿の字の写し。言い直さず、要約もしない）：
  0. ユーザーの判断待ち（--user か、--turn B・F）：#145 の本文の表の行と、B の「お願い」の投稿。後の、ユーザーの字の記録がその番号を引いた物と、引いていない物に分ける
  1. 投稿ごとの 1 行：番号・時刻・書いた担当・1 行め・人数の札・合否の語
  2. 担当ごとの最後の投稿：番号・時刻・1 行め（待ちの表の「今」の欄のため）
  3. 担当ごとの「求められた物」：誰のどの投稿の、どの行か。その投稿の番号を、求められた担当が後で引いていれば「引いた投稿」

**限り**：形で拾う（行の頭・句点の後の「X：」、太字の名で始まる表の升、「X へ」、頼みの行の「X＝」）。文の途中の頼みは拾えない。
「拾えず」は「無い」の意味ではない。C2・G2・L1・L2・R1 は表の行の名と同じ字なので、
読んだ範囲にその担当の投稿が在る時だけ、担当と読む
（読まなかった名と行の数は、終わりに出す）。合否の語は 1 行めに在る字で、判定ではない（「合格とは書かない」も拾う）。「引いた投稿」は番号が在る事だけで、
済んだ事ではない。長い所は切り、切った印「…」を付ける。--since より前の投稿でも、後で書き替えた物は「書き替え」と付けて出す。
--turn は、読み始めた時刻と読んだ Issue を、この計算機の ~/.local/state/ops-digest/ の担当ごとのファイル 1 つに書く（1 枚を出し終えた後だけ。GitHub には何も書かない）。
読む Issue が増えた時は、前の回に読んでいない Issue だけ、始めの投稿から全部出す（替わり目の投稿を落とさない）。
答えが在るか・待っているかは、判定しない：表の「状態」の字と、引いた投稿の番号だけを写す。
終了の値：0 出した／1 読めない（一部だけの 1 枚は出さない）／2 引数の誤り。
"""

from __future__ import annotations

import argparse
import json
import os
import re
import subprocess
import sys
from collections import OrderedDict
from datetime import datetime, timedelta, timezone
from pathlib import Path

REPO = "t0m0h1r0/ccd-two-phase"
OVERLAP = 120                                               # 次の回と重ねる秒。この計算機と GitHub の時計のずれの分
ISSUES = (842, 685, 145, 757)                              # #842 は #685 の続き（#685 は投稿が一杯。2026-12-25）
BEFORE_842 = (685, 145, 757)                                # 控えに Issue の欄が無い時（#842 を足す前の版が書いた控え）に、読んであった物
ALL = "1970-01-01T00:00:00Z"
BOARD = 145                                                 # 「ユーザーの判断待ち」の表と、B のお願いの在る Issue
ASK_DAYS = 3                                                # お願いの投稿を遡る日数。それより前は、表だけ
ASK = re.compile(r"お願い|伺い|判断の(?:依頼|求め)|判断待ち|上げる判断")      # B の投稿の 1 行めの字
RECORD = re.compile(r"ユーザー(?:から)?の(?:判断|指示|承認|回答|補足|レビュー)(?!の(?:お願い|依頼|求め)|待ち)")      # 1 行めの頭。ユーザーの字を写した投稿
NAME = r"(?:担当 E-2|D1[01](?!\d)|D[1-9](?!\d)|[CG]2(?!\d)|L[12](?!\d)|R1(?!\d)|[A-G](?![\w′-]))"      # 作りの句の番号（A1・B2 など）は担当でない
AMBIGUOUS = {"C2", "G2", "L1", "L2", "R1"}      # 句・表の行の名と同じ字の担当。読んだ範囲で、その担当の投稿が在る時だけ担当と読む
HEAD = re.compile(r"\s*【(%s)(?:[ 　][^】]*)?】" % NAME)
STAMP = re.compile(r"\d{4}-\d{2}-\d{2}T\d{2}:\d{2}:\d{2}Z")
NAMES = r"%s(?:[・、,/と] ?\*{0,2}%s)*" % (NAME, NAME)
END = r"(?:（[^（）]{0,24}）|\([^()]{0,24}\))?"
# 求める物の行：どれも、行（か升）の頭に担当の名が在る形だけ
BOLD = r"\*\*%s\*\*(?:(?:[・、,/]| ?→ ?)\*\*%s\*\*)*" % (NAMES, NAMES)
CELL = re.compile(r"^(%s)%s\s*(?:[：:]\s*(.*))?(.*)$" % (BOLD, END))              # 表の升は、太字の名で始まる物だけ（句の番号の列を拾わない）
NEXT = re.compile(r"(?<=。)\s*\*{0,2}(%s)\*{0,2}%s[：:]\s*" % (NAMES, END))       # 1 行の中の、次の担当
ITEM = re.compile(r"^(?:[-*+]|\d+\.|[①-⑳]|>)?\s*(?:\*{0,2}頼み\*{0,2}[：:]\s*)?[*]{0,2}(%s)[*]{0,2}%s[*]{0,2}\s*(?:へ|に)?(?:の頼み)?[*]{0,2}\s*[：:＝=][*]{0,2}\s*(.+)$" % (NAMES, END))
CALL = re.compile(r"(?:^|[。：:\s（(*])\*{0,2}(%s)\*{0,2} ?へ(?:の頼み)?\*{0,2}\s*[：:]\s*(.+)$" % NAMES)
EQUAL = re.compile(r"(?:^|[。、／\s：:；;])\*{0,2}(%s)\*{0,2}\s*＝\s*([^。]+)" % NAMES)
ASKING = re.compile(r"頼み|求める物|確かめてほしい|見てほしい")
PEOPLE = re.compile(r"(?:%s(?:・%s)*(?: の)? )?\d+ ?人(?:め|目)?(?:（[^（）]{1,40}）)?(?:の手元|だけ|とも)?|確かめ前|先置き" % (NAME, NAME))
RESULT = re.compile(r"不合格|合格|読めない|要修正|判定[：:] ?\*{0,2}(?:OK|可)|不成立|棄却|成らない|成る|合わない|合う|反例|固定|保留|止め(?:る|た)|取り下げ|訂正")


class Unreadable(Exception):
    pass


def gh_get(path: str) -> list | dict:
    """gh api の読み出し（GET）だけ。"""
    try:
        p = subprocess.run(["gh", "api", "--method", "GET", "--paginate", path], capture_output=True, text=True, timeout=120)
    except (OSError, subprocess.TimeoutExpired) as e:
        raise Unreadable(type(e).__name__) from None
    if p.returncode != 0:
        raise Unreadable("gh api の終了の値 %d" % p.returncode)
    try:
        return json.loads(p.stdout)
    except ValueError:
        raise Unreadable("返りが JSON でない") from None


def cut(text: str, width: int) -> str:
    text = re.sub(r"\s+", " ", text).strip()
    return text if len(text) <= width else text[:width] + "…"


def cell(text: str) -> str:
    return text.replace("|", "\\|")


def author(body: str) -> str:
    m = HEAD.match(body)
    return m.group(1).replace("担当 ", "") if m else "印なし"


def headline(body: str) -> str:
    return HEAD.sub("", (lines_of(body) or [""])[0], count=1).replace("**", "")


def names(text: str) -> list[str]:
    return [n.replace("担当 ", "") for n in re.findall(NAME, text)]


def lines_of(body: str) -> list[str]:
    """囲みの中と引用（> で始まる行。前の文の写し）を除いた行。"""
    out, fence = [], False
    for line in body.replace("\r\n", "\n").split("\n"):
        if line.lstrip().startswith("```"):
            fence = not fence
        elif not fence and line.strip() and not line.lstrip().startswith(">"):
            out.append(line.strip())
    return out


def requests(body: str) -> list[tuple[str, str]]:
    """(求められた担当, 行の字)。書いた本人への行は除く。"""
    me, out = author(body), []
    lines = lines_of(body)
    for i, line in enumerate(lines):
        hits = []
        if line.startswith("|"):
            cells = [c.strip() for c in re.split(r"(?<!\\)\|", line.strip("|"))]
            for k, c in enumerate(cells):
                m = CELL.match(c)
                if m:
                    own = ((m.group(2) or "") + (m.group(3) or "")).strip()
                    hits.append((m.group(1), " | ".join(x for x in [own, *cells[:k], *cells[k + 1:]] if x and x != "—")))
        else:
            text = HEAD.sub("", line, count=1) if i == 0 else line
            m = ITEM.match(text) if i else None
            if m and not (ASKING.search(text[:24]) and "＝" in text):
                hits.append(m.groups())
            elif ASKING.search(text) and EQUAL.search(text):
                hits += EQUAL.findall(text)
            else:
                hits += CALL.findall(text)
        for who, what in hits:
            parts = NEXT.split(what)
            for w, t in [(who, parts[0]), *zip(parts[1::2], parts[2::2])]:
                out += [(n, t.strip()) for n in names(w) if n != me and t.strip()]
    return list(OrderedDict.fromkeys(out))


def people(body: str) -> list[str]:
    """人数の札：〔…〕の中と、表・文に在る「n 人」。出た順、同じ字は 1 度。"""
    text = " ".join(lines_of(body))
    return list(OrderedDict.fromkeys(re.sub(r"\s+", " ", m.group(0)).strip() for m in PEOPLE.finditer(text)))


def results(body: str) -> list[str]:
    first = lines_of(body)[:1]
    return list(OrderedDict.fromkeys(m.group(0).replace("*", "") for m in RESULT.finditer(first[0]))) if first else []


def collect(issues, since: str, api, fresh=()) -> list[dict]:
    """fresh：前の回に読んでいない Issue。始めの投稿から全部読む。"""
    out = []
    for n in issues:
        start = ALL if n in fresh else since
        got = api("repos/%s/issues/%d/comments?per_page=100&since=%s" % (REPO, n, start))
        if not isinstance(got, list):
            raise Unreadable("#%d の返りの形が違う" % n)
        for c in got:
            try:
                out.append(dict(issue=n, id=int(c["id"]), at=c["created_at"], edited=c["created_at"] < start, body=c["body"] or ""))
            except (KeyError, TypeError, ValueError):
                raise Unreadable("#%d の投稿の形が違う" % n) from None
    return sorted(out, key=lambda p: (p["at"], p["id"]))


def waiting_rows(body: str) -> tuple[list[str], int] | None:
    """#145 の本文の「ユーザーの判断待ち」の表：(写した行, 「済み」で始まる行の数)。節か表が無ければ None。"""
    part = re.search(r"^## ユーザーの判断待ち.*?$(.*?)(?=^## |\Z)", body.replace("\r\n", "\n"), re.S | re.M)
    table = [x.strip() for x in part.group(1).split("\n") if x.lstrip().startswith("|")] if part else []
    if len(table) < 3:
        return None
    rows = [x for x in table[2:] if set(x) - set("|-: ")]                      # 表の途中の区切りの行は落とす
    done = [x for x in rows if any(c.strip(" *").startswith("済み") for c in re.split(r"(?<!\\)\|", x.strip("|")))]
    return table[:2] + [x for x in rows if x not in done], len(done)


def user_sheet(body: str, posts: list[dict], since: str, width: int = 160) -> str:
    got = waiting_rows(body)
    out = ["# ユーザーの判断待ち（#%d の写し。判定ではない）" % BOARD, "", "## 本文の表", ""]
    if got is None:
        out.append("**表を読めない**（節の見出しか表の形が替わった）。「無い」ではない。#%d の本文を開く" % BOARD)
    else:
        out += got[0] + ["", "ほかに、升が「済み」で始まる行：%d（出していない）" % got[1]]
    mine = [p for p in posts if author(p["body"]) == "B" and not p["edited"]]
    users = {p["id"] for p in mine if RECORD.match(headline(p["body"]))}
    asks = [p for p in mine if ASK.search(headline(p["body"])) and p["id"] not in users]
    cited = {p["id"]: [q["id"] for q in mine if q["id"] > p["id"] and str(p["id"]) in q["body"]] for p in asks}
    left = [p for p in asks if not users & set(cited[p["id"]])]
    mixed = [p for p in mine if p not in asks and any(ASK.search(x) for x in [headline(p["body"]), *(x for x in lines_of(p["body"]) if x.startswith("#"))])]      # 記録・割り当てなどに同居したお願い（E 8055416139）
    out += ["", "## B のお願いの投稿のうち、後のユーザーの字の記録が番号を引いていない物（%s の後の %d のうち %d）" % (since, len(asks), len(left)), "",
            "| 番号 | 時刻（UTC） | 1 行め | 後で引いた B のほかの投稿 | 本文の表に番号 |", "| --- | --- | --- | --- | --- |"]
    for p in left:
        out.append("| %d | %s | %s | %s | %s |" % (p["id"], p["at"][5:16].replace("T", " "), cell(cut(headline(p["body"]), width)),
                                                   "・".join(map(str, cited[p["id"]])) or "拾えず", "在る" if str(p["id"]) in body else "無い"))
    out += ["", "番号を引いた記録が在る物（お願い → 記録。全部に答えた事ではない：「保留」も在る）：" + (
        "／".join("%d → %s" % (p["id"], "・".join(str(i) for i in cited[p["id"]] if i in users)) for p in asks if p not in left) or "拾えず"),
            "上の 2 つに入れていない B の投稿で、1 行めか節の見出しにお願いの語が在る物（新しいお願いが同居するかは、開いて読む）：" + ("" if mixed else "拾えず"),
            *("- %d %s：%s" % (p["id"], p["at"][5:16].replace("T", " "), cut(headline(p["body"]), width)) for p in mixed), "",
            "上の表は「答えが無い」ではない（番号を書かずに答えた記録は拾えない）。", ""]
    return "\n".join(out)


def state_file(role: str) -> Path:
    return Path(os.path.expanduser("~")) / ".local" / "state" / "ops-digest" / (role + ".json")


def load(role: str) -> dict:
    """前の回の {"from": 始まり, "next": 次の始まり, "issues": 読んだ Issue, "fresh": うち全部を読んだ物}。無ければ空。壊れていれば読めない。"""
    try:
        got = json.loads(state_file(role).read_text(encoding="utf-8"))
        if not (STAMP.fullmatch(got["from"]) and STAMP.fullmatch(got["next"])):
            raise ValueError
        got = {"issues": list(BEFORE_842), "fresh": [], **got}
        if not all(isinstance(got[k], list) and all(type(n) is int for n in got[k]) for k in ("issues", "fresh")):
            raise ValueError
        return got
    except FileNotFoundError:
        return {}
    except (OSError, ValueError, KeyError, TypeError):
        raise Unreadable("前の回の控えが壊れている。--since か --after で始まりを指す") from None


def save(role: str, since: str, following: str, issues, fresh) -> None:
    path = state_file(role)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(".tmp")
    tmp.write_text(json.dumps({"from": since, "next": following, "issues": list(issues), "fresh": list(fresh)}), encoding="utf-8")
    os.replace(tmp, path)


def sheet(posts: list[dict], since: str, issues, following: str, to=None, width: int = 160) -> str:
    out = ["# %s の後の投稿：%d（%s）" % (since, len(posts), "・".join("#%d" % n for n in issues)), "",
           "字の写しで、判定ではない。「拾えず」は「無い」ではない。", ""]
    if not to:
        out += ["## 投稿ごと", "", "| 番号 | 所・時刻（UTC） | 書いた担当 | 1 行め | 人数の札 | 1 行めの合否の語 |", "| --- | --- | --- | --- | --- | --- |"]
        for p in posts:
            tags = people(p["body"])
            out.append("| %d | #%d %s%s | %s | %s | %s | %s |" % (
                p["id"], p["issue"], p["at"][5:16].replace("T", " "), "（書き替え）" if p["edited"] else "", author(p["body"]), cell(cut(headline(p["body"]), width)),
                cell("・".join(tags[:4]) + ("・ほか %d" % (len(tags) - 4) if len(tags) > 4 else "")) or "拾えず", "・".join(results(p["body"])) or "拾えず"))
        out.append("")
        last = {author(p["body"]): p for p in posts if not p["edited"]}
        out += ["## 担当ごとの最後の投稿", "", "| 担当 | 番号 | 所・時刻（UTC） | 1 行め |", "| --- | --- | --- | --- |"]
        out += ["| %s | %d | #%d %s | %s |" % (who, p["id"], p["issue"], p["at"][5:16].replace("T", " "), cell(cut(headline(p["body"]), width))) for who, p in sorted(last.items())]
        out.append("")
    wrote = {author(p["body"]) for p in posts}
    asked, unread = OrderedDict(), {}
    for p in posts:
        for who, what in requests(p["body"]):
            if who in AMBIGUOUS and who not in wrote:
                unread[who] = unread.get(who, 0) + 1
                continue
            asked.setdefault(who, []).append((p, what))
    out += ["## 求められた物（担当ごと）", ""]
    for who in sorted(asked):
        if to and who not in to:
            continue
        out += ["### %s：%d" % (who, len(asked[who])), "", "| 元の投稿 | 書いた担当 | 行の字 | その番号を %s が後で引いた投稿 |" % who, "| --- | --- | --- | --- |"]
        for p, what in asked[who]:
            back = [str(q["id"]) for q in posts if q["id"] != p["id"] and q["at"] >= p["at"] and author(q["body"]) == who and str(p["id"]) in q["body"]]
            out.append("| %d | %s | %s | %s |" % (p["id"], author(p["body"]), cell(cut(what.replace("**", ""), width)), "・".join(back[:3]) or "拾えず"))
        out.append("")
    if to:
        out += ["### %s：拾えず" % n for n in to if n not in asked]
    if unread:
        out.append("担当と読まなかった名（表の行の名と同じ字。読んだ範囲にその担当の投稿が無い）：" + "・".join("%s %d 行" % x for x in sorted(unread.items())))
    odd = [str(p["id"]) for p in posts if author(p["body"]) == "印なし"]
    if odd:
        out.append("担当の印の無い投稿：" + "・".join(odd))
    out.append("次に流す時：`--since %s`（読み始める %d 秒前。境の投稿は 2 度出る事が在る。落とすよりよい）" % (following, OVERLAP))
    return "\n".join(out)


def next_since(since: str, start: datetime) -> str:
    """次の回の始まり。最後の投稿の時刻では駄目：Issue は順に読むので、先に読んだ Issue に、読んだ後・最後の投稿の前に来た物が落ちる。
    読み始めた時刻から、時計のずれの分を引く。指した時刻より前へは戻さない。"""
    return max(since, (start - timedelta(seconds=OVERLAP)).strftime("%Y-%m-%dT%H:%M:%SZ"))


def main(argv=None, api=gh_get, clock=lambda: datetime.now(timezone.utc)) -> int:
    ap = argparse.ArgumentParser(description="指した時刻の後の投稿を 1 枚に（読むだけ）")
    when = ap.add_mutually_exclusive_group()
    when.add_argument("--since", help="例 2026-12-25T00:00:00Z（UTC）")
    when.add_argument("--after", type=int, metavar="投稿の番号")
    when.add_argument("--again", action="store_true", help="--turn の前の回と同じ始まりで、もう 1 度")
    ap.add_argument("--turn", metavar="担当", help="回の始め：前に --turn で読んだ所の後を出し、読み始めた時刻を控える")
    ap.add_argument("--user", action="store_true", help="「ユーザーの判断待ち」を出す（--turn B・F には付く）")
    ap.add_argument("--issues", type=int, nargs="+", help="既定は %s" % "・".join(map(str, ISSUES)))
    ap.add_argument("--to", nargs="+", metavar="担当", help="この担当に求められた物だけ")
    ap.add_argument("--skip", type=int, nargs="+", default=[], metavar="投稿の番号", help="除く投稿（待ちの表など、自分が書き替える物）")
    ap.add_argument("--width", type=int, default=160)
    args = ap.parse_args(argv)
    timed = bool(args.since or args.after)
    if args.turn and (args.issues or args.to or not re.fullmatch(NAME, args.turn)):
        print("--turn は担当の名 1 つ。--issues・--to とは一緒に使えない（読まなかった分が、次の回に落ちる）", file=sys.stderr)
        return 2
    if (args.again and not args.turn) or not (timed or args.turn or args.user):
        print("--since・--after・--turn・--user のどれかが要る（--again は --turn と）", file=sys.stderr)
        return 2
    start = clock()                                         # 読み始める前の時刻
    issues, out, posts, since, fresh = args.issues or list(ISSUES), [], [], args.since, []
    try:
        if args.after:
            since = str(api("repos/%s/issues/comments/%d" % (REPO, args.after))["created_at"])
        elif args.turn and not since:
            last = load(args.turn)
            since = last.get("from" if args.again else "next")
            if not since:
                print("%s の前の回の控えが無い。初めての回は --after か --since で始まりを指す" % args.turn, file=sys.stderr)
                return 2
            fresh = last["fresh"] if args.again else []
            fresh = [n for n in issues if n in fresh or n not in last["issues"]]
        if since:
            if not STAMP.fullmatch(since):
                print("時刻の形が違う（例 2026-12-25T00:00:00Z）", file=sys.stderr)
                return 2
            datetime.strptime(since, "%Y-%m-%dT%H:%M:%SZ")
        if args.user or args.turn in ("B", "F"):
            back = (start - timedelta(days=ASK_DAYS)).strftime("%Y-%m-%dT%H:%M:%SZ")
            out.append(user_sheet(str(api("repos/%s/issues/%d" % (REPO, BOARD))["body"]), collect([BOARD], back, api), back, args.width))
        if since:
            posts = collect(issues, since, api, fresh)
    except ValueError:
        print("時刻が正しくない", file=sys.stderr)
        return 2
    except (Unreadable, KeyError, TypeError) as e:
        print("読めない：%s。1 枚は出さない" % e, file=sys.stderr)
        return 1
    if since:
        own = {p["id"] for p in posts if args.turn and p["edited"] and author(p["body"]) == args.turn}      # 自分で書き替えた前の投稿
        posts = [p for p in posts if p["id"] not in {args.after, *args.skip, *own}]
        out.append(sheet(posts, since, issues, next_since(since, start), args.to, args.width))
        if fresh:
            out.append("前の回に読んでいない Issue。始めの投稿から全部出した：" + "・".join("#%d" % n for n in fresh))
        if own:
            out.append("自分で書き替えた前の投稿（出していない）：" + "・".join(map(str, sorted(own))))
    print("\n".join(out), flush=True)
    if args.turn:
        try:
            save(args.turn, since, next_since(since, start), issues, fresh)
        except OSError as e:
            print("控えを書けない（%s）。次の回は、上の --since で始まりを指す" % type(e).__name__, file=sys.stderr)
            return 1
        print("控えた：次の回は `--turn %s` だけでよい" % args.turn)
    return 0


if __name__ == "__main__":
    sys.exit(main())
