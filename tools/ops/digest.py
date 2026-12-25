#!/usr/bin/env python3
"""指した時刻の後の投稿を 1 枚にまとめる（研究 #685 8053807594）。読むだけ・流した時だけ動く。

    python3 tools/ops/digest.py --since 2026-12-25T00:00:00Z            # #685・#145・#757 の、その時刻の後の投稿
    python3 tools/ops/digest.py --after 8053807594                       # その投稿の後
    python3 tools/ops/digest.py --since … --issues 685 --to F --width 200 --skip 8037618708

出る物（どれも投稿の字の写し。言い直さず、要約もしない）：
  1. 投稿ごとの 1 行：番号・時刻・書いた担当・1 行め・人数の札・合否の語
  2. 担当ごとの最後の投稿：番号・時刻・1 行め（待ちの表の「今」の欄のため）
  3. 担当ごとの「求められた物」：誰のどの投稿の、どの行か。その投稿の番号を、求められた担当が後で引いていれば「引いた投稿」

**限り**：形で拾う（行の頭・句点の後の「X：」、太字の名で始まる表の升、「X へ」、頼みの行の「X＝」）。文の途中の頼みは拾えない。
「拾えず」は「無い」の意味ではない。C2・G2・L1・L2・R1 は表の行の名と同じ字なので、
読んだ範囲にその担当の投稿が在る時だけ、担当と読む
（読まなかった名と行の数は、終わりに出す）。合否の語は 1 行めに在る字で、判定ではない（「合格とは書かない」も拾う）。「引いた投稿」は番号が在る事だけで、
済んだ事ではない。長い所は切り、切った印「…」を付ける。--since より前の投稿でも、後で書き替えた物は「書き替え」と付けて出す。
終了の値：0 出した／1 読めない（一部だけの 1 枚は出さない）／2 引数の誤り。
"""

from __future__ import annotations

import argparse
import json
import re
import subprocess
import sys
from collections import OrderedDict
from datetime import datetime, timedelta, timezone

REPO = "t0m0h1r0/ccd-two-phase"
OVERLAP = 120                                               # 次の回と重ねる秒。この計算機と GitHub の時計のずれの分
ISSUES = (685, 145, 757)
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


def collect(issues, since: str, api) -> list[dict]:
    out = []
    for n in issues:
        got = api("repos/%s/issues/%d/comments?per_page=100&since=%s" % (REPO, n, since))
        if not isinstance(got, list):
            raise Unreadable("#%d の返りの形が違う" % n)
        for c in got:
            try:
                out.append(dict(issue=n, id=int(c["id"]), at=c["created_at"], edited=c["created_at"] < since, body=c["body"] or ""))
            except (KeyError, TypeError, ValueError):
                raise Unreadable("#%d の投稿の形が違う" % n) from None
    return sorted(out, key=lambda p: (p["at"], p["id"]))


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
    when = ap.add_mutually_exclusive_group(required=True)
    when.add_argument("--since", help="例 2026-12-25T00:00:00Z（UTC）")
    when.add_argument("--after", type=int, metavar="投稿の番号")
    ap.add_argument("--issues", type=int, nargs="+", default=list(ISSUES))
    ap.add_argument("--to", nargs="+", metavar="担当", help="この担当に求められた物だけ")
    ap.add_argument("--skip", type=int, nargs="+", default=[], metavar="投稿の番号", help="除く投稿（待ちの表など、自分が書き替える物）")
    ap.add_argument("--width", type=int, default=160)
    args = ap.parse_args(argv)
    start = clock()                                         # 読み始める前の時刻
    try:
        since = args.since
        if args.after:
            since = str(api("repos/%s/issues/comments/%d" % (REPO, args.after))["created_at"])
        if not STAMP.fullmatch(since):
            print("時刻の形が違う（例 2026-12-25T00:00:00Z）", file=sys.stderr)
            return 2
        datetime.strptime(since, "%Y-%m-%dT%H:%M:%SZ").replace(tzinfo=timezone.utc)
        posts = collect(args.issues, since, api)
    except ValueError:
        print("時刻が正しくない", file=sys.stderr)
        return 2
    except (Unreadable, KeyError, TypeError) as e:
        print("読めない：%s。1 枚は出さない" % e, file=sys.stderr)
        return 1
    posts = [p for p in posts if p["id"] not in {args.after, *args.skip}]
    print(sheet(posts, since, args.issues, next_since(since, start), args.to, args.width))
    return 0


if __name__ == "__main__":
    sys.exit(main())
