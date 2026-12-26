"""tools/ops/check_ids.py（ID の対応表と台帳・ノートの点検）の試験。"""

import importlib.util
from pathlib import Path

import pytest

pytest.importorskip("yaml")
TOOL = Path(__file__).resolve().parents[1] / "tools" / "ops" / "check_ids.py"
_spec = importlib.util.spec_from_file_location("check_ids", TOOL)
ci = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(ci)

HEAD = "下の `…/` は `Thm.LocalBalance/`。\n\n| # | 今の記号（台帳） | 新しい ID（案） | 日本語の短い名 | 所 |\n| --- | --- | --- | --- | --- |\n"
GOOD = [("定理 L（`T.L842`）", "`Thm.LocalBalance`", "局所の運動量の収支の整合"), ("(R3)", "`…/Lem.RemapBand`", "写しの帯の中の誤差の上界"),
        ("(E2)（`H.E2`）", "`Asm.CornerPass`", "界面が角を通る回数の限り")]


def table(rows):
    return HEAD + "".join("| %d | %s | %s | %s | 192 |\n" % ((i,) + r) for i, r in enumerate(rows, 1))


def run(tmp_path, capsys, rows, ledger=None, notes=(), done=False):
    m = tmp_path / "map.md"
    m.write_text(table(rows), encoding="utf-8")
    argv = [str(m)]
    if ledger is not None:
        y = tmp_path / "deps.yaml"
        y.write_text("items:\n" + "".join("  - {id: \"%s\", name: \"%s\"}\n" % x for x in ledger), encoding="utf-8")
        argv += ["--ledger", str(y)]
    for i, t in enumerate(notes):
        n = tmp_path / ("n%d.md" % i)
        n.write_text(t, encoding="utf-8")
        argv.append(str(n))
    code = ci.main(argv + (["--done"] if done else []))
    return code, capsys.readouterr().out


def test_good_map_passes_and_parent_is_expanded(tmp_path, capsys):
    code, out = run(tmp_path, capsys, GOOD)
    assert code == 0 and "対応表 3 行、誤り 0、一覧（落とさない）0" in out
    assert [r["id"] for r in ci.read_map(table(GOOD))][1] == "Thm.LocalBalance/Lem.RemapBand"


@pytest.mark.parametrize("row, words", [
    (("x", "`Test.LocalBalance`", "局所の収支を測りで読む行"), "語が同じで種類だけ違う：`Thm.LocalBalance`・`Test.LocalBalance`"),
    (("x", "`Asm.RemapBand`", "写しの帯についての仮定の行"), "語が同じで種類だけ違う：`Thm.LocalBalance/Lem.RemapBand`・`Asm.RemapBand`"),
    (("x", "`Thm.LocalBalance`", "別の物に同じ ID を付けた行"), "同じ ID が 2 行以上：Thm.LocalBalance"),
    (("x", "`Lem.OtherWord`", "写しの帯の中の誤差の上界"), "同じ名前が 2 行以上"),
    (("x", "`Lem.OtherWord`", "—"), "名前が無い"),
    (("x", "`Lem.OtherWord`", ""), "名前が無い"),
    (("x", "`Lem.R3`", "番号だけの ID を付けた行"), "形："),
    (("x", "`Lem.OneTwoThreeFour`", "語が 4 つ在る ID の行"), "形："),
    (("x", "`T.R4Rate`", "旧い形のままの ID の行"), "形："),
    (("x", "`…/Lem.OneWord/Lem.TwoWord`", "親の下が 2 段の ID の行"), "形："),
    (("x", "`Thm.NoParent/Lem.OneWord`", "親が表に無い ID の行"), "親が表に無い"),
    (("別（`H.E2`）", "`Asm.OtherWord`", "旧い ID を 2 度使った行"), "旧い ID `H.E2` が 2 つ以上の行"),
])
def test_each_fault_fails(tmp_path, capsys, row, words):
    code, out = run(tmp_path, capsys, GOOD + [row])
    assert code == 1 and words in out and "誤り 1、" in out


def test_same_word_and_kind_under_two_parents_is_not_a_fault(tmp_path, capsys):
    rows = GOOD + [("a", "`…/Cor.Fallback`", "局所の収支：角の条件なし"), ("b", "`Thm.General`", "収束：2 相の物性が違う時"),
                   ("c", "`Thm.General/Cor.Fallback`", "収束：物性が違い角の条件なし")]
    assert run(tmp_path, capsys, rows)[0] == 0


def test_near_words_and_short_names_are_listed_only(tmp_path, capsys):
    code, out = run(tmp_path, capsys, GOOD + [("x", "`Test.BalanceDefect`", "収支の測り")])
    assert code == 0 and "`Thm.LocalBalance`・`Test.BalanceDefect`" in out and "10 字より短い名前 1：収支の測り" in out


def test_text_without_a_table_fails(tmp_path, capsys):
    p = tmp_path / "m.md"
    p.write_text("| 記号 | 名 |\n| --- | --- |\n| a | b |\n", encoding="utf-8")
    assert ci.main([str(p)]) == 1


OLD = [("T.L842", "収支"), ("H.E2", "角"), ("T.P", "残差")]
NEW = [("Thm.LocalBalance", "収支"), ("Thm.LocalBalance/Lem.RemapBand", "帯"), ("Asm.CornerPass", "角")]


def test_before_the_change_open_items_are_listed(tmp_path, capsys):
    code, out = run(tmp_path, capsys, GOOD, OLD)
    assert code == 0 and "対応表にまだ無い台帳の項：`T.P`" in out and "T.L842" not in out


def test_after_the_change(tmp_path, capsys):
    notes = ["局所の収支（`Thm.LocalBalance`）と帯（Thm.LocalBalance/Lem.RemapBand）。文の末の Asm.CornerPass."]
    assert run(tmp_path, capsys, GOOD, NEW, notes, done=True)[0] == 0


@pytest.mark.parametrize("ledger, note, words", [
    (NEW + [("T.P", "残差")], "", "旧い ID が台帳に残っている：`T.P`"),
    (NEW + [("Thm.Other", "別")], "", "台帳の ID が対応表に無い：`Thm.Other`"),
    (NEW[:2], "", "対応表の ID が台帳に無い：`Asm.CornerPass`"),
    (NEW[:2] + [("Asm.CornerPass", "")], "", "台帳の項に名前が無い：`Asm.CornerPass`"),
    (NEW + NEW[:1], "", "台帳に同じ ID が 2 つ：`Thm.LocalBalance`"),
    (NEW, "字\n(`Thm.LocalBalanc`)", "台帳に無い ID：n0.md の 2 行め `Thm.LocalBalanc`"),
    (NEW, "Thm.LocalBalance/Lem.Remap", "`Thm.LocalBalance/Lem.Remap`"),
    (NEW, "Lem.R3", "`Lem.R3`"),
    (NEW, "`Thm.LocalBalance/R3`", "`Thm.LocalBalance/R3`"),
    (NEW, "字\n台帳 `T.L842` の行", "旧い ID がノートに残っている：n0.md の 2 行め `T.L842`"),
    (NEW, "対応表に無い旧い ID（C.lemmaA）", "旧い ID がノートに残っている：n0.md の 1 行め `C.lemmaA`"),
    (NEW, "`…/Lem.RemapBand`", "親を省いた ID（照らせない）：n0.md の 1 行め"),
])
def test_after_the_change_each_fault_fails(tmp_path, capsys, ledger, note, words):
    code, out = run(tmp_path, capsys, GOOD, ledger, [note], done=True)
    assert code == 1 and words in out and "誤り 1、" in out


def test_old_ids_and_lean_names_in_a_note(tmp_path, capsys):
    note = ["`T.L842`、Lean の `Projection.balance_of_mem`・`Complex.cycle_exact`"]
    assert run(tmp_path, capsys, GOOD, OLD, note)[0] == 0                   # 置き換えの前は落とさない
    code, out = run(tmp_path, capsys, GOOD, NEW, note, done=True)
    assert code == 1 and "誤り 1、" in out                                    # Lean の宣言の名は旧い ID と読まない


def test_notes_need_the_ledger(tmp_path):
    with pytest.raises(SystemExit):
        ci.main(["map.md", "note.md"])
