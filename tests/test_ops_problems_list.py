"""docs/checks/problems.md（小さい問題の回数の表。ai-research-harness #303 の 2 節）：型ごとに 1 行、30 行まで、2 回目で票の番号が要る。"""
import os
import re

import pytest

PATH = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "docs", "checks", "problems.md")
ROW = re.compile(r"^\|\s*([^|]+?)\s*\|\s*(\d+)\s*\|\s*(\d{4}-\d{2}-\d{2})\s*\|\s*([^|]*?)\s*\|$")


def faults(text):
    rows = [ln for ln in text.splitlines() if ln.startswith("|")][2:]
    got = [ROW.match(ln) for ln in rows]
    out = ["読めない行：" + ln for ln, m in zip(rows, got) if not m]
    names = [m[1] for m in got if m]
    out += ["同じ型が 2 行：" + n for n in sorted(set(names)) if names.count(n) > 1]
    out += ["2 回以上なのに票の番号が無い：" + m[1] for m in got if m and int(m[2]) >= 2 and not re.search(r"#\d+", m[4])]
    return out + (["30 行を超えた：%d" % len(rows)] if len(rows) > 30 else [])


HEAD = "# 小さい問題\n\n| 型 | 回数 | 最後の日 | 票 |\n| --- | --- | --- | --- |\n"


def test_the_rule_itself():
    row = "| 型%d | 1 | 2026-12-27 | 無し |\n"
    assert faults(HEAD + "".join(row % i for i in range(30))) == []
    assert faults(HEAD + "".join(row % i for i in range(31))) == ["30 行を超えた：31"]
    assert faults(HEAD + row % 1 + row % 1) == ["同じ型が 2 行：型1"]
    assert faults(HEAD + "| a | 2 | 2026-12-27 | 無し |\n") == ["2 回以上なのに票の番号が無い：a"]
    assert faults(HEAD + "| a | 2 | 2026-12-27 | #893 |\n") == [] and len(faults(HEAD + "| a | たまに | 昨日 | |\n")) == 1


def test_the_list():
    if not os.path.exists(PATH):
        pytest.skip("docs/checks/problems.md がまだ無い")
    with open(PATH, encoding="utf-8") as f:
        assert faults(f.read()) == []
