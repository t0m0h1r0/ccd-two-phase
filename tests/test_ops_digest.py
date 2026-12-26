"""tools/ops/digest.py の試験。GitHub には触れない（読み出しは偽物。本物の gh を呼べば落ちる）。"""

import importlib.util
import json
import subprocess
from datetime import datetime, timezone
from pathlib import Path

import pytest

_spec = importlib.util.spec_from_file_location("digest", Path(__file__).resolve().parents[1] / "tools" / "ops" / "digest.py")
dg = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(dg)

SINCE = "2026-12-25T00:00:00Z"
B = """【B 総監督】**#1（E 100）への答え：判定は「読めない」のまま。(M3) は「未判定」**
- **E**：表を固定し直す（線はそのまま）。A：新しい commit を名指して、値を開く。
- **B**：自分への行は出さない
| 担当 | する事 | 上限 |
| --- | --- | --- |
| **C** | 読みの確かめ〔D1 1 人〕 | 1 時間 |
| 2 | 句の両向きの表 | **F** → **C** |
| A2 | 作りの句（担当ではない） | D3 |
```
- **G**：囲みの中は拾わない
```
> - **G**：引用（前の文の写し）は拾わない
"""
E1 = "【E 品質保証】#1（B 200）：**固定。**\n確かめてほしい所：D1＝2 節の数え。C＝4 節。\n"
D1 = "【D1】紙の答え〔D1 1 人、確かめ前〕\n**C へ**：1 節の 2 人目。\n"


def post(ident, at, body, updated=None):
    return dict(id=ident, created_at=at, updated_at=updated or at, body=body)


POSTS = {842: [], 685: [post(200, "2026-12-25T01:00:00Z", B), post(300, "2026-12-25T02:00:00Z", E1)], 145: [post(250, "2026-12-25T01:30:00Z", D1)],
         757: [post(90, "2026-12-24T10:00:00Z", "【F 研究執行】待ちの表\n- **G**：道具", "2026-12-25T01:10:00Z")]}


def fake(calls=None):
    def api(path):
        if calls is not None:
            calls.append(path)
        if "/issues/comments/" in path:
            ident = int(path.rsplit("/", 1)[1])
            return next(c for posts in POSTS.values() for c in posts if c["id"] == ident)
        return POSTS[int(path.split("/issues/")[1].split("/")[0])]
    return api


@pytest.fixture(autouse=True)
def no_real_gh(monkeypatch, tmp_path):
    monkeypatch.setenv("HOME", str(tmp_path))                                   # 控えも、本物の所に書かない
    def stop(*a, **k):
        raise AssertionError("本物の命令を呼んだ")
    monkeypatch.setattr(subprocess, "run", stop)


def test_requests_come_from_the_shapes_and_only_from_them():
    got = dg.requests(B)
    assert ("E", "表を固定し直す（線はそのまま）。") in got
    assert ("A", "新しい commit を名指して、値を開く。") in got                 # 1 行の中の 2 人め
    assert ("C", "読みの確かめ〔D1 1 人〕 | 1 時間") in got                     # 表の始めの升
    assert ("F", "2 | 句の両向きの表") in got and ("C", "2 | 句の両向きの表") in got       # 表の後ろの升、2 人
    assert {n for n, _ in got} == {"A", "C", "E", "F"}                          # 本人・句の番号・囲み・引用は出ない


def test_equal_and_call_forms():
    assert dg.requests(E1) == [("D1", "2 節の数え"), ("C", "4 節")]
    assert dg.requests(D1) == [("C", "1 節の 2 人目。")]


def test_tags_and_results_are_copied_not_interpreted():
    assert dg.people(D1) == ["D1 1 人", "確かめ前", "2 人目"]
    assert dg.results(B) == ["読めない"] and dg.results(E1) == ["固定"]
    assert dg.author("【D2 設計】x") == "D2" and dg.author("【担当 E-2】x") == "E-2" and dg.author("印の無い文") == "印なし"


def test_sheet_links_back_and_marks_edits(capsys):
    calls = []
    assert dg.main(["--since", SINCE], fake(calls)) == 0
    text = capsys.readouterr().out
    assert calls == ["repos/%s/issues/%d/comments?per_page=100&since=%s" % (dg.REPO, n, SINCE) for n in dg.ISSUES]
    e = text.split("### E：1")[1].split("###")[0]
    assert "| 200 | B |" in e and "| 300 |" in e                                  # E は後で 200 を引いた
    assert "| 拾えず |" in text.split("### F：1")[1].split("###")[0]
    assert "| 90 | #757 12-24 10:00（書き替え） | F |" in text


def test_last_post_of_each_role_ignores_later_edits(capsys):
    assert dg.main(["--since", SINCE], fake()) == 0
    part = capsys.readouterr().out.split("## 担当ごとの最後の投稿")[1].split("## 求められた物")[0]
    assert "| E | 300 | #685 12-25 02:00 | #1（B 200）：固定。 |" in part and "| D1 | 250 |" in part and "| B | 200 |" in part
    assert "| F |" not in part                                                  # 書き替えただけの前の投稿は、新しい投稿ではない


def test_row_names_that_look_like_roles_need_a_post_of_that_role():
    ask = dict(issue=1, id=1, at="2026-12-25T01:00:00Z", edited=False, body="【C 監修】表\n- **L2**：行の名\n- **E**：頼み")
    other = dict(issue=1, id=2, at="2026-12-25T02:00:00Z", edited=False, body="【L2】投稿")
    assert "読んだ範囲にその担当の投稿が無い）：L2 1 行" in dg.sheet([ask], SINCE, [1], SINCE)
    assert "### L2" not in dg.sheet([ask], SINCE, [1], SINCE) and "### E：1" in dg.sheet([ask], SINCE, [1], SINCE)
    text = dg.sheet([ask, other], SINCE, [1], SINCE)
    assert "### L2：1" in text and "担当と読まなかった名" not in text


def at(text):
    return datetime.strptime(text, "%Y-%m-%dT%H:%M:%SZ").replace(tzinfo=timezone.utc)


def test_the_next_start_loses_nothing_that_arrived_while_reading(capsys):
    """#685 を読んだ後に #685 へ 1 つ、その後 #757 へ 1 つ来る。次の回で #685 の物が出る事（E の要修正）。"""
    world = {842: [], 685: [post(1, "2026-12-25T01:00:00Z", D1)], 145: [], 757: []}

    def api(path):
        n, since = int(path.split("/issues/")[1].split("/")[0]), path.split("since=")[1]
        got = [c for c in world[n] if c["updated_at"] >= since]
        if n == 685 and len(world[685]) == 1:
            world[685].append(post(2, "2026-12-25T03:00:01Z", E1))
            world[757].append(post(3, "2026-12-25T03:00:02Z", D1))
        return got

    assert dg.main(["--since", SINCE], api, lambda: at("2026-12-25T03:00:00Z")) == 0
    first = capsys.readouterr().out
    assert "| 3 |" in first and "| 2 |" not in first
    following = first.split("次に流す時：`--since ")[1][:20]
    assert following == "2026-12-25T02:58:00Z"
    assert dg.main(["--since", following], api, lambda: at("2026-12-25T04:00:00Z")) == 0
    assert "| 2 |" in capsys.readouterr().out


def test_the_next_start_never_goes_back_and_the_boundary_post_is_new(capsys):
    assert dg.next_since("2026-12-25T03:00:00Z", at("2026-12-25T03:00:30Z")) == "2026-12-25T03:00:00Z"
    got = dg.collect([685], "2026-12-25T01:00:00Z", fake())
    assert [p["edited"] for p in got] == [False, False]                         # ちょうど境の時刻の投稿は、書き替えではない


def test_after_skip_and_to(capsys):
    assert dg.main(["--after", "200", "--skip", "90", "--to", "C", "G"], fake()) == 0
    text = capsys.readouterr().out
    assert "### C：2" in text and "### G：拾えず" in text and "| 200 |" not in text and "| 90 |" not in text


def test_long_lines_are_cut_with_a_mark_and_cells_are_escaped():
    p = [dict(issue=1, id=1, at="2026-12-25T01:00:00Z", edited=False, body="【C 監修】" + "あ" * 50 + "\n- **E**：a | b")]
    text = dg.sheet(p, SINCE, [1], SINCE, width=20)
    assert "あ" * 20 + "…" in text and "あ" * 21 not in text and "a \\| b" in text


@pytest.mark.parametrize("bad", [{"message": "Not Found"}, [{"id": 1}], None])
def test_a_partial_read_gives_no_sheet(bad, capsys):
    good = fake()
    assert dg.main(["--since", SINCE], lambda path: bad if "/757/" in path else good(path)) == 1
    out = capsys.readouterr()
    assert out.out == "" and "1 枚は出さない" in out.err


def test_wrong_time_is_refused_before_reading(capsys):
    for t in ("2026-12-25", "2026-13-40T00:00:00Z", "2026-12-25T00:00:00Z&x=1"):
        calls = []
        assert dg.main(["--since", t], fake(calls)) == 2
        assert calls == [] and capsys.readouterr().out == ""


def test_only_reads(monkeypatch):
    seen = []

    class Done:
        returncode, stdout, stderr = 0, "[]", ""

    monkeypatch.setattr(subprocess, "run", lambda cmd, **k: seen.append(cmd) or Done)
    assert dg.gh_get("repos/x/issues/1/comments") == []
    assert seen == [["gh", "api", "--method", "GET", "--paginate", "repos/x/issues/1/comments"]]
    Done.returncode = 1
    with pytest.raises(dg.Unreadable):
        dg.gh_get("x")
    Done.returncode, Done.stdout = 0, "not json"
    with pytest.raises(dg.Unreadable):
        dg.gh_get("x")
    assert json.loads("[]") == []


BODY = """## 正本
| a | b |
| --- | --- |
| 前の節の表 | 出さない |

## ユーザーの判断待ち（B が一元で保つ）
| | 事項 | 状態 |
| --- | --- | --- |
| いま | 経路の読み（8001） | 答え待ち |
| --- | --- | --- |
| — | 済み（12-24）：古い物 | — |
| U-1 | 貼る文 | **済み**（12-15） |

## 次の節
| 後の節の表 | 出さない |
"""
ASKS = [post(8001, "2026-12-25T01:00:00Z", "【B 総監督】**ユーザーの判断のお願い：経路**"),
        post(8002, "2026-12-25T01:10:00Z", "【B 総監督】**#757 の伺い直し（ユーザーの指示 #145 7000 の分）：全歩の記録に当てて全部内**"),
        post(8003, "2026-12-25T01:20:00Z", "【B 総監督】**判断のお願い：答えの来た物**"),
        post(8004, "2026-12-25T01:30:00Z", "【F 研究執行】判断のお願いの写し（B の投稿ではない）"),
        post(8005, "2026-12-25T01:40:00Z", "【B 総監督】割り当て。8002 は待つ"),
        post(8006, "2026-12-25T02:00:00Z", "【B 総監督】**ユーザーの判断の記録と、前のお願いの今の状態**\n8003 への答え")]


def board(body=BODY, asks=ASKS):
    good = fake()

    def api(path):
        if path == "repos/%s/issues/145" % dg.REPO:
            return {"body": body}
        return asks if "/issues/145/" in path else good(path)
    return api


NOW = "2026-12-25T03:00:00Z"


def test_user_sheet_copies_the_table_and_splits_the_asks(capsys):
    assert dg.main(["--user"], board(), lambda: at(NOW)) == 0
    text = capsys.readouterr().out
    assert "| いま | 経路の読み（8001） | 答え待ち |" in text and "升が「済み」で始まる行：2" in text
    assert "出さない |" not in text and "貼る文" not in text and text.count("\n| --- | --- | --- |\n") == 1
    left = text.split("番号を引いていない物")[1].split("番号を引いた記録が在る物")[0]
    assert "のうち 2）" in left and "| 拾えず | 在る |" in left and "| 8005 | 無い |" in left
    assert "| 8001 |" in left and "| 8002 |" in left                            # 1 行めに「記録」の字が在っても、お願いはお願い
    assert "| 8003 |" not in left and "| 8004 |" not in left and "| 8006 |" not in left
    assert "8003 → 8006" in text and "後の投稿" not in text                      # --user だけなら、投稿の表は出ない


def test_an_ask_inside_a_record_is_not_dropped(capsys):
    more = [post(8007, "2026-12-25T02:10:00Z", "【B 総監督】**ユーザーの指示の記録と、B のお願い：どちらかを選んでください**"),
            post(8008, "2026-12-25T02:20:00Z", "【B 総監督】**ユーザーの指示の記録**\n# 3. 判断のお願い\n形を選ぶ"),
            post(8009, "2026-12-25T02:30:00Z", "【B 総監督】**ユーザーの指示の記録**\nお願いの語は、文の中だけ")]
    assert dg.main(["--user"], board(asks=ASKS + more), lambda: at(NOW)) == 0
    last = capsys.readouterr().out.split("開いて読む）：")[1]
    assert "- 8006 " in last and "- 8007 12-25 02:10：ユーザーの指示の記録と、B のお願い" in last and "- 8008 " in last
    assert "- 8009 " not in last and "- 8001 " not in last and "- 8005 " not in last


@pytest.mark.parametrize("body", ["## 正本\n", BODY.replace("## ユーザーの判断待ち", "## 判断"), "## ユーザーの判断待ち\n表は移した\n## 次\n| a |\n| - |\n| b |\n"])
def test_a_changed_table_is_said_and_not_read_as_nothing(body, capsys):
    assert dg.main(["--user"], board(body), lambda: at(NOW)) == 0
    text = capsys.readouterr().out
    assert "表を読めない" in text and "「無い」ではない" in text and "| 8001 |" in text


def test_turn_goes_on_from_the_last_reading(capsys):
    assert dg.main(["--turn", "F"], board(), lambda: at(NOW)) == 2                # 始まりを知らないのに、始めない
    assert not dg.state_file("F").exists() and "控えが無い" in capsys.readouterr().err
    assert dg.main(["--turn", "F", "--since", SINCE], board(), lambda: at(NOW)) == 0
    text = capsys.readouterr().out
    assert text.index("# ユーザーの判断待ち") < text.index("の後の投稿") and "| 90 |" not in text and "出していない）：90" in text      # 自分の待ちの表の書き替え
    calls = []

    def api(path):
        calls.append(path)
        return board()(path)
    assert dg.main(["--turn", "F"], api, lambda: at("2026-12-25T05:00:00Z")) == 0
    assert "repos/%s/issues/685/comments?per_page=100&since=2026-12-25T02:58:00Z" % dg.REPO in calls
    assert dg.main(["--turn", "F", "--again"], api, lambda: at("2026-12-25T06:00:00Z")) == 0
    assert capsys.readouterr().out.count("# 2026-12-25T02:58:00Z の後の投稿") == 2
    assert json.loads(dg.state_file("F").read_text()) == {"from": "2026-12-25T02:58:00Z", "next": "2026-12-25T05:58:00Z", "issues": list(dg.ISSUES), "fresh": []}


def test_turn_of_other_roles_has_no_user_sheet_and_its_own_state(capsys):
    assert dg.main(["--turn", "E", "--since", SINCE], board(), lambda: at(NOW)) == 0
    assert "# ユーザーの判断待ち" not in capsys.readouterr().out
    assert dg.state_file("E").exists() and not dg.state_file("F").exists()


def test_a_failed_turn_does_not_move_the_start(capsys):
    dg.save("B", SINCE, SINCE, dg.ISSUES, ())
    before = dg.state_file("B").read_text()
    good = board()
    assert dg.main(["--turn", "B"], lambda path: {} if "/757/" in path else good(path), lambda: at(NOW)) == 1
    assert dg.state_file("B").read_text() == before and capsys.readouterr().out == ""
    dg.state_file("B").write_text("{")
    assert dg.main(["--turn", "B"], good, lambda: at(NOW)) == 1 and "壊れている" in capsys.readouterr().err


@pytest.mark.parametrize("args", [[], ["--again"], ["--turn", "../x"], ["--turn", "F", "--issues", "685", "--since", SINCE], ["--turn", "F", "--to", "C", "--since", SINCE], ["--again", "--user"]])
def test_wrong_combinations_are_refused_before_reading(args, capsys):
    calls = []
    assert dg.main(args, fake(calls)) == 2
    assert calls == [] and capsys.readouterr().out == ""


def test_an_issue_added_later_is_read_from_its_first_post_once(capsys):
    """替わり目：#842 を足す前の版が控えを書いた時、その前に #842 へ来た投稿も出る。次の回からは普通に読む。"""
    dg.save("C", SINCE, "2026-12-25T05:00:00Z", (), ())
    dg.state_file("C").write_text(json.dumps({"from": SINCE, "next": "2026-12-25T05:00:00Z"}))      # 前の版の形
    world = {842: [post(900, "2026-12-25T04:00:00Z", B)], 685: [], 145: [], 757: []}
    calls = []

    def api(path):
        calls.append(path)
        n, since = int(path.split("/issues/")[1].split("/")[0]), path.rsplit("since=", 1)[1]
        return [c for c in world[n] if c["updated_at"] >= since]
    assert dg.main(["--turn", "C"], api, lambda: at("2026-12-25T06:00:00Z")) == 0
    out = capsys.readouterr().out
    assert "| 900 | #842 12-25 04:00 | B |" in out and "（書き替え）" not in out and "始めの投稿から全部出した：#842" in out
    assert [c.rsplit("since=", 1)[1] for c in calls] == [dg.ALL] + ["2026-12-25T05:00:00Z"]*3
    assert dg.main(["--turn", "C", "--again"], api, lambda: at("2026-12-25T06:01:00Z")) == 0
    assert "| 900 | #842" in capsys.readouterr().out                                    # もう 1 度でも落ちない
    assert dg.main(["--turn", "C"], api, lambda: at("2026-12-25T07:00:00Z")) == 0
    out = capsys.readouterr().out
    assert "| 900 |" not in out and "全部出した" not in out


@pytest.mark.parametrize("bad", ["842", ["842"], [True], None])
def test_a_broken_issue_list_in_the_state_is_unreadable(bad, capsys):
    dg.save("C", SINCE, SINCE, dg.ISSUES, ())
    got = json.loads(dg.state_file("C").read_text())
    dg.state_file("C").write_text(json.dumps({**got, "issues": bad}))
    assert dg.main(["--turn", "C"], fake(), lambda: at(NOW)) == 1 and "壊れている" in capsys.readouterr().err
