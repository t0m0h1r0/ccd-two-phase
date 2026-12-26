"""定理の依存の台帳の検査（tools/theory/check_deps.py）の試験。

過去の 4 件は、**台帳の欠けを手で作った物**。示せるのは「欠けが台帳の形に現れれば道具が落ちる」事と、
「台帳が拾い落としていれば通ってしまう」事の両方で、過去の 4 件を道具が自分で見つけられた、という事ではない。
"""

import copy
import importlib.util
from pathlib import Path

import pytest
import yaml

ROOT = Path(__file__).resolve().parents[1]
_spec = importlib.util.spec_from_file_location("check_deps", ROOT / "tools" / "theory" / "check_deps.py")
cd = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(cd)


def item(ident, kind="theorem", level="paper2", **kw):
    return dict(id=ident, name=ident, kind=kind, level=level, state="active", post=1, **kw)


def base():
    """4 件の形だけを写した小さい台帳（誤り 0）。"""
    return {"notes": {}, "items": [
        item("H.Reach", "hypothesis", "assumed"),
        item("H.V", "hypothesis", "assumed"),
        # Θ の存在：帯の幅は H2
        item("T.Theta", hyps={"H1": "滑らか", "H2": "帯の幅＜到達距離"}),
        # (R) の元の証明：傾き 1/2・2 だけ別の解き方
        item("T.Rorig", exceptions={"x1": "傾き 1/2・2 の 2 本組"}),
        # 粘性が同じ時だけの定理
        item("P.E", scope={"viscosity": "equal"}),
        item("X.betaK", "hypothesis", "assumed"),
        item("T.187A", scope={"viscosity": "equal"}, needs=["H.V"], uses=[
            {"id": "T.Theta", "meets": {"H1": "construction", "H2": "H.Reach"}},
            {"id": "T.Rorig", "meets": {"x1": "187 §3 の②"}},
            {"id": "P.E"},
        ]),
    ]}


def codes(registry, **kw):
    return sorted({c for c, _, _ in cd.check(registry, hashes=False, **kw)})


def get(registry, ident):
    return next(r for r in registry["items"] if r["id"] == ident)


def use(registry, parent, dep):
    return next(u for u in get(registry, parent)["uses"] if u["id"] == dep)


def test_base_is_clean():
    assert cd.check(base(), hashes=False) == []


# ---- 過去の 4 件（落ちる形と、拾い落とせば通る形） ----

def test_case1_band_width_missing_target_fails():
    r = base()
    del use(r, "T.187A", "T.Theta")["meets"]["H2"]
    assert codes(r) == ["E3"]


def test_case1_passes_if_registry_itself_dropped_the_hypothesis():
    r = base()
    del use(r, "T.187A", "T.Theta")["meets"]["H2"]
    del get(r, "T.Theta")["hyps"]["H2"]
    assert codes(r) == []          # 機械では言えない：元の「仮定」の文と人が突き合わせる


def test_case2_exception_missing_target_fails():
    r = base()
    use(r, "T.187A", "T.Rorig")["meets"] = {}
    assert codes(r) == ["E4"]


def test_case2_passes_if_exception_was_never_registered():
    r = base()
    use(r, "T.187A", "T.Rorig")["meets"] = {}
    del get(r, "T.Rorig")["exceptions"]
    assert codes(r) == []


def test_case3_withdrawn_dependency_fails_even_indirectly():
    r = base()
    get(r, "P.E")["needs"] = ["X.betaK"]
    get(r, "X.betaK")["state"] = "withdrawn"
    assert codes(r) == ["E5"]
    assert {i for c, i, _ in cd.check(r, hashes=False)} == {"P.E", "T.187A"}


def test_case3_passes_if_withdrawal_was_not_recorded():
    r = base()
    get(r, "P.E")["needs"] = ["X.betaK"]
    assert codes(r) == []


def test_case4_equal_viscosity_theorem_used_without_condition_fails():
    r = base()
    del get(r, "T.187A")["scope"]
    assert codes(r) == ["SC"]
    use(r, "T.187A", "P.E")["meets"] = {"scope.viscosity": "H.V"}
    assert codes(r) == []


def test_case4_passes_if_scope_tag_is_missing():
    r = base()
    del get(r, "T.187A")["scope"]
    del get(r, "P.E")["scope"]
    assert codes(r) == []


# ---- 残差の札（present＝残差が在っても成る） ----

def test_residual_theorem_needs_tag_or_target_on_cited_items():
    r = base()
    get(r, "T.187A")["scope"]["residual"] = "present"
    for dep in ("T.Theta", "T.Rorig", "P.E"):
        get(r, dep).setdefault("scope", {})["residual"] = "present"
    assert codes(r) == []
    del get(r, "T.Theta")["scope"]["residual"]
    assert codes(r) == ["SC"]
    use(r, "T.187A", "T.Theta")["meets"]["scope.residual"] = "残差を含まない"
    assert codes(r) == []


def test_residual_present_does_not_narrow_the_caller_but_zero_does():
    r = base()
    get(r, "T.Theta")["scope"] = {"residual": "present"}
    assert codes(r) == []
    get(r, "T.Theta")["scope"] = {"residual": "zero"}
    assert codes(r) == ["SC"]
    get(r, "T.187A")["scope"]["residual"] = "present"
    for dep in ("T.Rorig", "P.E"):
        get(r, dep).setdefault("scope", {})["residual"] = "present"
    assert [i for _, i, _ in cd.check(r, hashes=False)] == ["T.187A"]


# ---- ほかの検査 ----

def test_missing_reference_and_cycle():
    r = base()
    get(r, "P.E")["needs"] = ["H.Nothing"]
    assert codes(r) == ["E1"]
    r = base()
    get(r, "T.Theta")["uses"] = [{"id": "T.187A", "meets": {}}]
    assert "E2" in codes(r)


def test_level_rule_looks_at_uses_not_at_hypotheses():
    r = base()
    assert get(r, "H.V")["level"] == "assumed" and codes(r) == []
    get(r, "T.Theta")["level"] = "paper1"
    assert codes(r) == ["E8"]
    r = base()
    get(r, "T.Theta")["level"] = "lean"
    get(r, "T.Theta")["uses"] = [{"id": "P.E", "meets": {"scope.viscosity": "H.V"}}]
    assert codes(r) == ["E8"]


def test_changed_block_asks_to_recheck_dependents(tmp_path):
    (tmp_path / "n.md").write_text("前\n> **定理** x\n> 続き\n\n後\n", encoding="utf-8")
    r = base()
    r["notes"] = {"n": "n.md"}
    theta = get(r, "T.Theta")
    theta["at"] = [{"note": "n", "start": "> **定理**", "sha": cd.fingerprint(cd.block(tmp_path, "n.md", "> **定理**"))}]
    assert cd.check(r, tmp_path) == []
    (tmp_path / "n.md").write_text("前\n> **定理** y\n> 続き\n\n後\n", encoding="utf-8")
    errors = cd.check(r, tmp_path)
    assert [c for c, _, _ in errors] == ["E6", "E6"] and "T.187A" in errors[1][2]
    (tmp_path / "n.md").write_text("前\n\n後\n", encoding="utf-8")
    with pytest.raises(LookupError):
        cd.block(tmp_path, "n.md", "> **定理**")


def test_stamp_rewrites_only_named_fingerprints(tmp_path):
    (tmp_path / "docs" / "theory").mkdir(parents=True)
    (tmp_path / "n.md").write_text("> **A** 文\n\n> **B** 文\n", encoding="utf-8")
    body = ('notes: {n: n.md}\nitems:\n'
            '- id: T.a\n  at:\n  - {note: n, start: "> **A**", sha: ""}\n'
            '- id: T.b\n  at:\n  - {note: n, start: "> **B**", sha: ""}\n')
    (tmp_path / "docs" / "theory" / "deps.yaml").write_text(body, encoding="utf-8")
    cd.stamp(tmp_path, ["T.a"])
    rows = yaml.safe_load((tmp_path / "docs" / "theory" / "deps.yaml").read_text(encoding="utf-8"))["items"]
    assert rows[0]["at"][0]["sha"] == cd.fingerprint("> **A** 文") and rows[1]["at"][0]["sha"] == ""


def test_render_lists_hypotheses_and_unregistered_fields():
    r = base()
    r["roots"] = {"physics": ["H.Reach"], "ccd": ["T.Rorig"], "final": ["T.187A"]}
    text = cd.render(copy.deepcopy(r))
    assert text.count("```mermaid") == 4
    assert "| T.187A | T.187A | paper2 | H.Reach、H.V | 未登録 | 未登録 |" in text


def test_render_lists_theorems_reaching_a_one_person_row_through_hypotheses():
    r = base()
    r["items"].append(item("C.Count", level="paper1"))
    get(r, "H.V")["needs"] = ["C.Count"]
    assert codes(r) == []                       # 水準の検査は uses だけ：落とさない
    assert "| C.Count C.Count | paper1 | T.187A |" in cd.render(r)


# ---- 道具が「いつも通る」形に壊れた時に落ちる事（E 8021166354） ----

def _tree(tmp_path, registry):
    """命令の入口を通すための、小さい木（台帳・ノート・図）。"""
    (tmp_path / "docs" / "theory").mkdir(parents=True, exist_ok=True)
    (tmp_path / "docs" / "theory" / "deps.yaml").write_text(
        yaml.safe_dump(registry, allow_unicode=True, sort_keys=False), encoding="utf-8")
    (tmp_path / "docs" / "theory" / "deps.md").write_text(cd.render(registry), encoding="utf-8")


def _with_note(tmp_path):
    (tmp_path / "n.md").write_text("> **定理** x\n", encoding="utf-8")
    r = base()
    r["notes"] = {"n": "n.md"}
    get(r, "T.Theta")["at"] = [{"note": "n", "start": "> **定理**", "sha": cd.fingerprint("> **定理** x")}]
    return r


def test_main_exit_value(tmp_path, capsys):
    r = _with_note(tmp_path)
    _tree(tmp_path, r)
    assert cd.main(["--root", str(tmp_path)]) == 0
    del use(r, "T.187A", "T.Theta")["meets"]["H2"]
    _tree(tmp_path, r)
    assert cd.main(["--root", str(tmp_path)]) == 1
    assert "E3 T.187A" in capsys.readouterr().out


def test_main_fails_when_the_note_block_changed(tmp_path, capsys):
    _tree(tmp_path, _with_note(tmp_path))
    (tmp_path / "n.md").write_text("> **定理** y\n", encoding="utf-8")
    assert cd.main(["--root", str(tmp_path)]) == 1
    assert "E6 T.Theta" in capsys.readouterr().out


def test_main_fails_when_the_graph_is_stale(tmp_path, capsys):
    _tree(tmp_path, _with_note(tmp_path))
    with open(tmp_path / "docs" / "theory" / "deps.md", "a", encoding="utf-8") as f:
        f.write("手で足した行\n")
    assert cd.main(["--root", str(tmp_path)]) == 1
    assert "GR " in capsys.readouterr().out


@pytest.mark.parametrize("change", [
    lambda r: r["items"].append(dict(get(r, "H.V"))),                    # 同じ ID が 2 つ
    lambda r: get(r, "P.E").update(level="paper3"),                       # 水準の語
    lambda r: get(r, "P.E").update(scope={"viscosity": "both"}),          # 範囲の語
    lambda r: get(r, "P.E").pop("post"),                                  # 原文の場所が無い
    lambda r: use(r, "T.187A", "T.Theta")["meets"].update(H9="H.V"),      # meets の知らない鍵
])
def test_shape_errors(change):
    r = base()
    change(r)
    assert "SH" in codes(r)


def test_blank_target_does_not_count():
    r = base()
    use(r, "T.187A", "T.Theta")["meets"]["H2"] = "  "
    assert codes(r) == ["E3"]
    r = base()
    use(r, "T.187A", "T.Rorig")["meets"]["x1"] = ""
    assert codes(r) == ["E4"]


# ---- 本物の台帳：形の辻褄だけ（塊の指紋は、ノートを直す PR が --check で見る） ----

def test_real_registry_is_consistent():
    registry = cd.load(ROOT)
    assert cd.check(registry, ROOT, hashes=False) == []
    assert copy.deepcopy(registry)["items"]


# ---- 落とさない一覧 2 つ（--lists） ----

def rooted():
    """根 3 種と、届く定理・届かない定理を 1 つずつ。"""
    reg = {"notes": {}, "roots": {"physics": ["D.Phys"], "ccd": ["D.Ccd"], "final": ["T.All"]}, "items": [
        item("D.Phys", "definition", "def"), item("D.Ccd", "definition", "def"), item("D.Weak", "definition", "def"),
        item("H.E", "hypothesis", "assumed", needs=["D.Phys"]),
        item("T.Ccd", needs=["D.Ccd"]),
        item("T.All", hyps={"a": "滑らか"}, needs=["H.E", "D.Weak"], uses=[{"id": "T.Ccd"}]),
        item("T.Alone"),
        item("T.General"),
    ]}
    get(reg, "T.General")["name"] = "行列の不等式（一般の文）"
    return reg


def test_root_reach_follows_uses_needs_and_meets():
    reg = rooted()
    assert dict(cd.root_reach(reg)) == {"T.Ccd": ["ccd"], "T.All": ["physics", "ccd", "definition"], "T.Alone": [], "T.General": []}
    use_all = {"id": "T.All", "meets": {"a": "H.E"}}
    reg["items"].append(item("T.Top", uses=[use_all]))
    assert dict(cd.root_reach(reg))["T.Top"] == ["physics", "ccd", "definition"]
    get(reg, "T.All")["needs"] = []          # 仮定への辺を消すと、物理に届かなくなる
    assert dict(cd.root_reach(reg))["T.All"] == ["ccd"]


def test_lists_separate_general_statements_and_never_fail():
    text = "\n".join(cd.lists(rooted()))
    look, general = text.split("（届かないのが普通）")
    assert "T.Alone" in look and "T.General" not in look and "T.General" in general


def test_weak_support_shows_direct_indirect_and_what_e8_misses():
    reg = rooted()
    assert cd.weak_support(reg) == []
    get(reg, "T.Ccd")["level"] = "paper1"
    reg["items"].append(item("T.Top", uses=[{"id": "T.All", "meets": {"a": "construction"}}]))
    assert cd.weak_support(reg) == [("T.All", "paper2", ["T.Ccd"], [], []), ("T.Top", "paper2", [], ["T.Ccd"], [])]
    assert "E8" in codes(reg)
    # 仮定（needs）だけを通る 1 人の物は、E8 では落ちない。一覧には出る
    reg = rooted()
    reg["items"].append(item("T.One", level="paper1"))
    get(reg, "H.E")["needs"].append("T.One")
    assert "E8" not in codes(reg)
    assert cd.weak_support(reg) == [("T.All", "paper2", [], ["T.One"], ["T.One"])]


def test_lists_on_a_cycle_says_so_instead_of_guessing():
    reg = rooted()
    get(reg, "D.Phys")["needs"] = ["T.All"]
    assert cd.lists(reg) == ["循環が在るので、たどれない。先に検査の誤り E2 を直す"]


def test_lists_run_on_the_real_registry_and_exit_zero(capsys):
    assert cd.main(["--lists"]) == 0
    assert "## 2. 1 人・未証明の項に依る定理" in capsys.readouterr().out


# ---- 公開用の全体図（--public） ----

def pub_registry():
    return {"notes": {}, "items": [
        item("D.A", "definition", "def"),
        item("H.A", "hypothesis", "assumed"),
        item("T.1", needs=["D.A"]),
        item("T.2", uses=[{"id": "T.1"}]),
        item("T.3", level="paper1", uses=[{"id": "T.2"}]),
        item("T.4", uses=[{"id": "T.3"}, {"id": "T.1"}]),     # T.1 への依りは推移の余り
        item("T.Open", level="open"),
        item("T.OnOpen", uses=[{"id": "T.Open"}]),
        item("T.Loose"),                                       # どの箱にも入れない定理
    ]}


def pub_map():
    return {"boxes": [
        {"key": "a", "name": "基", "ids": ["D.A", "H.A"], "row": 1},
        {"key": "b", "name": "部品", "ids": ["T.1", "T.2"], "row": 3},
        {"key": "c", "name": "1 人の物", "ids": ["T.3"], "row": 4},
        {"key": "d", "name": "言える事", "ids": ["T.4"], "row": 5},
        {"key": "s", "name": "横の物", "ids": ["T.OnOpen"], "row": 2, "side": True},
    ]}


def pub_errors(registry=None, pmap=None):
    return cd.check_public(registry or pub_registry(), pmap or pub_map())


def test_public_state_is_the_weakest_of_the_bundle():
    items = {r["id"]: r for r in pub_registry()["items"]}
    assert cd.item_state(items, "D.A") == "def"
    assert cd.item_state(items, "T.1") == "two"
    assert cd.item_state(items, "T.3") == "one"
    assert cd.item_state(items, "T.Open") == "working"
    assert cd.item_state(items, "T.OnOpen") == "base"
    assert cd.box_state(items, ["D.A", "T.1"]) == "two"
    assert cd.box_state(items, ["T.1", "T.3"]) == "one"
    assert cd.box_state(items, ["T.1", "T.OnOpen"]) == "base"
    assert cd.box_state(items, ["T.OnOpen", "T.Open"]) == "working"
    assert cd.box_state(items, ["D.A", "H.A"]) == "def"


def test_public_clean_and_theorem_outside_boxes_is_only_a_note():
    errors, notes = pub_errors()
    assert errors == []
    assert len(notes) == 1 and "T.Loose" in notes[0] and "T.Open" in notes[0]


def test_public_26_boxes_fail():
    pmap = pub_map()
    reg = pub_registry()
    for n in range(26 - len(pmap["boxes"])):
        reg["items"].append(item("T.x%d" % n))
        pmap["boxes"].append({"key": "x%d" % n, "name": "x", "ids": ["T.x%d" % n], "row": 3})
    assert len(pmap["boxes"]) == 26
    errors, _ = pub_errors(reg, pmap)
    assert any("26 個" in msg for _, _, msg in errors)
    pmap["boxes"].pop()
    assert pub_errors(reg, pmap)[0] == []


def test_public_unknown_id_duplicate_id_withdrawn_and_bad_row_fail():
    pmap = pub_map()
    pmap["boxes"][0]["ids"].append("T.Nowhere")
    assert any("台帳に無い" in m for _, _, m in pub_errors(pmap=pmap)[0])
    pmap = pub_map()
    pmap["boxes"][1]["ids"].append("D.A")
    assert any("2 つの箱" in m for _, _, m in pub_errors(pmap=pmap)[0])
    reg = pub_registry()
    get(reg, "T.Loose")["state"] = "withdrawn"
    pmap = pub_map()
    pmap["boxes"][1]["ids"].append("T.Loose")
    assert any("取り下げ" in m for _, _, m in pub_errors(reg, pmap)[0])
    pmap = pub_map()
    pmap["boxes"][0]["row"] = 6
    assert any("row" in m for _, _, m in pub_errors(pmap=pmap)[0])


def test_public_arrows_fold_drop_inner_and_transitive_ones():
    items = {r["id"]: r for r in pub_registry()["items"]}
    deps = cd._fold(items, pub_map()["boxes"])
    assert deps["b"] == ["a"]                 # 箱の中の T.2→T.1 は消える
    assert deps["c"] == ["b"]
    assert deps["d"] == ["c"]                 # d→b は d→c→b の余りなので落ちる
    text = cd.render_public(pub_registry(), pub_map())
    assert text.count(" --> ") == 2 and "b_b --> b_d" not in text
    assert "b_a --> b_b" not in text and "| 部品 | <sub>T.1、T.2</sub> | 2 人が確認 | 基 |" in text   # 定義・仮定の箱からの矢印は表の列へ
    assert "表の「依る定義・仮定」の列" in text


def test_public_box_cycle_fails():
    reg = pub_registry()
    get(reg, "T.1")["uses"] = [{"id": "T.3"}]       # b→c と c→b（T.3 は T.2 に依る）
    errors, _ = pub_errors(reg)
    assert any("循環" in m for _, _, m in errors)


def test_public_render_shows_color_class_and_word_and_ids():
    text = cd.render_public(pub_registry(), pub_map())
    assert ":::one" in text and "〔1 人が確認〕" in text and ":::base" in text and "〔土台が直している途中〕" in text
    assert "| 部品 | <sub>T.1、T.2</sub> | 2 人が確認 | 基 |" in text
    assert text.startswith("```mermaid\nflowchart TB")


def pub_root(tmp_path, with_doc=True):
    (tmp_path / "docs" / "theory").mkdir(parents=True)
    (tmp_path / cd.REGISTRY).write_text(yaml.safe_dump(pub_registry(), allow_unicode=True), encoding="utf-8")
    (tmp_path / cd.PUBLIC_MAP).write_text(yaml.safe_dump(pub_map(), allow_unicode=True), encoding="utf-8")
    if with_doc:
        (tmp_path / cd.PUBLIC_DOC).write_text("前\n%s\n%s\n後\n" % (cd.PUBLIC_BEGIN, cd.PUBLIC_END), encoding="utf-8")
    return tmp_path


def test_public_write_then_check_then_ledger_change_fails(tmp_path, capsys):
    root = pub_root(tmp_path)
    assert cd.main(["--root", str(root), "--public", "--check"]) == 1      # 空の印の間は合わない
    assert cd.main(["--root", str(root), "--public"]) == 0
    doc = (root / cd.PUBLIC_DOC).read_text(encoding="utf-8")
    assert doc.startswith("前\n") and doc.endswith("後\n") and "flowchart TB" in doc
    assert cd.main(["--root", str(root), "--public", "--check"]) == 0
    reg = pub_registry()
    get(reg, "T.3")["level"] = "paper2"                                     # 台帳の状態を 1 つ替える
    (root / cd.REGISTRY).write_text(yaml.safe_dump(reg, allow_unicode=True), encoding="utf-8")
    assert cd.main(["--root", str(root), "--public", "--check"]) == 1
    assert "合わない" in capsys.readouterr().out


def test_public_without_doc_checks_the_map_only(tmp_path):
    root = pub_root(tmp_path, with_doc=False)
    assert cd.main(["--root", str(root), "--public", "--check"]) == 0
    pmap = pub_map()
    pmap["boxes"][0]["ids"].append("T.Nowhere")
    (root / cd.PUBLIC_MAP).write_text(yaml.safe_dump(pmap, allow_unicode=True), encoding="utf-8")
    assert cd.main(["--root", str(root), "--public", "--check"]) == 1


def test_public_real_document_matches_real_ledger_when_present():
    doc, pmap = ROOT / cd.PUBLIC_DOC, ROOT / cd.PUBLIC_MAP
    if not (doc.exists() and pmap.exists()) or cd.public_block(doc.read_text(encoding="utf-8")) is None:
        pytest.skip("文書か箱の表が無い")
    assert cd.public(ROOT, True) == 0


# ---- repair（札が直している途中）と公開の状態 ----

def test_repair_makes_working_and_dependents_base():
    reg = pub_registry()
    get(reg, "T.2")["repair"] = "訳と番号"
    items = {r["id"]: r for r in reg["items"]}
    assert cd.item_state(items, "T.2") == "working"
    assert cd.item_state(items, "T.3") == "base"       # uses で届く
    assert cd.item_state(items, "T.1") == "two"
    assert cd.item_state(items, "D.A") == "def"
    get(reg, "T.1")["needs"] = ["H.A"]
    get(reg, "T.1")["state"] = "narrowed"              # active でない repair は数えない
    get(reg, "T.1")["repair"] = "x"
    items = {r["id"]: r for r in reg["items"]}
    assert cd.item_state(items, "T.1") == "two"


def test_repair_reaches_through_needs_and_meets():
    reg = pub_registry()
    get(reg, "T.Loose")["repair"] = "x"
    get(reg, "T.1")["needs"] = ["T.Loose"]
    get(reg, "T.2")["uses"] = [{"id": "T.1"}]
    items = {r["id"]: r for r in reg["items"]}
    assert cd.item_state(items, "T.1") == "base" and cd.item_state(items, "T.2") == "base"


def test_impl_says_repairing_iff_repair_field():
    reg = base()
    get(reg, "T.Theta")["impl"] = "札は直している途中（理由）。"
    assert codes(reg) == ["RP"]
    get(reg, "T.Theta")["repair"] = "札は直している途中"
    assert codes(reg) == []
    get(reg, "T.Rorig")["repair"] = "impl に無いのに在る"
    assert codes(reg) == ["RP"]
    get(reg, "T.Rorig")["repair"] = ""
    assert codes(reg) == ["SH"]


def test_real_ledger_repair_rules_and_public_states():
    registry = cd.load(ROOT)
    assert cd.check(registry, ROOT, hashes=False) == []
    items = {r["id"]: r for r in registry["items"]}
    for i in ("T.187A", "T.187Ap", "T.187Ap35", "T.P", "T.L842"):
        assert cd.item_state(items, i) == "working", i
    for i in ("T.S842", "P.E", "P.W"):
        assert cd.item_state(items, i) == "base", i
    assert cd.item_state(items, "T.D") == "two"


def test_num_level_does_not_weaken_a_box_with_a_two_person_item():
    reg = pub_registry()
    reg["items"].append(item("C.n", level="num"))
    items = {r["id"]: r for r in reg["items"]}
    assert cd.box_state(items, ["C.n"]) == "one"
    assert cd.box_state(items, ["T.1", "C.n"]) == "two"
    assert cd.box_state(items, ["T.3", "C.n"]) == "one"


def test_public_map_accepts_id_and_stage_form():
    pmap = {"stages": [{"id": "s1", "name": "上"}, {"id": "s2", "name": "下"}, {"id": "sd", "name": "横", "side": True}],
            "boxes": [{"id": "a", "stage": "s1", "name": "基", "ids": ["D.A"]},
                      {"id": "b", "stage": "s2", "name": "部品", "ids": ["T.1"]},
                      {"id": "c", "stage": "sd", "name": "横の物", "ids": ["T.2"]}]}
    errors, _ = cd.check_public(pub_registry(), pmap)
    assert errors == []
    text = cd.render_public(pub_registry(), pmap)
    assert 'subgraph R1["上"]' in text and 'subgraph R2["下"]' in text and 'subgraph SIDE' in text
    pmap["boxes"][0]["stage"] = "nowhere"
    assert cd.check_public(pub_registry(), pmap)[0]


def test_public_mermaid_text_is_safe():
    pmap = pub_map()
    pmap["boxes"][0]["name"] = 'a "引用" <b> & #c\n(d)'
    text = cd.render_public(pub_registry(), pmap)
    body = text.split("```")[1]
    for line in body.splitlines():
        if '["' in line:
            label = line.split('["', 1)[1].rsplit('"]', 1)[0]
            assert not any(c in label.replace("<br/>", "") for c in '"<>&#\n'), line
    assert body.count("[") == body.count("]") and body.count('"') % 2 == 0
    for line in body.splitlines():
        if "-->" in line:
            left, right = line.split("-->")
            assert left.strip().startswith("b_") and right.strip().startswith("b_")
    assert body.count(" subgraph ") == body.count(" end\n")


def test_public_definition_arrows_stay_only_between_first_two_stages():
    pmap = {"stages": [{"id": "s1", "name": "上"}, {"id": "s2", "name": "中"}, {"id": "s3", "name": "下"}],
            "boxes": [{"id": "a", "stage": "s1", "name": "基", "ids": ["D.A"]},
                      {"id": "m", "stage": "s2", "name": "中の物", "ids": ["T.1"]},
                      {"id": "z", "stage": "s3", "name": "下の物", "ids": ["T.2"]}]}
    reg = pub_registry()
    get(reg, "T.2")["needs"] = ["D.A"]
    get(reg, "T.2")["uses"] = []
    text = cd.render_public(reg, pmap)
    assert "b_a --> b_m" in text and "b_a --> b_z" not in text
    assert "| 下の物 | <sub>T.2</sub> | 2 人が確認 | 基 |" in text
    assert "| 中の物 | <sub>T.1</sub> | 2 人が確認 | 基 |" in text


def test_public_definition_column_reaches_through_parts():
    pmap = {"stages": [{"id": "s1", "name": "上"}, {"id": "s2", "name": "中"}, {"id": "s3", "name": "下"}],
            "boxes": [{"id": "a", "stage": "s1", "name": "基", "ids": ["D.A"]},
                      {"id": "h", "stage": "s1", "name": "仮定", "ids": ["H.A"]},
                      {"id": "m", "stage": "s2", "name": "部品", "ids": ["T.1"]},
                      {"id": "z", "stage": "s3", "name": "収束", "ids": ["T.2"]}]}
    reg = pub_registry()
    get(reg, "T.1")["needs"] = ["D.A", "H.A"]
    get(reg, "T.2")["uses"] = [{"id": "T.1"}]            # 収束は、部品を通してだけ基・仮定に依る
    text = cd.render_public(reg, pmap)
    assert "| 収束 | <sub>T.2</sub> | 2 人が確認 | 基、仮定 |" in text
    assert "| 部品 | <sub>T.1</sub> | 2 人が確認 | 基、仮定 |" in text


def test_real_document_convergence_boxes_list_definitions_and_ledger_edge_removal_fails(tmp_path):
    registry = cd.load(ROOT)
    pmap = yaml.safe_load((ROOT / cd.PUBLIC_MAP).read_text(encoding="utf-8"))
    text = cd.render_public(registry, pmap)
    rows = [l for l in text.splitlines() if l.startswith("| 収束")]
    assert len(rows) == 3 and all(not l.endswith("| — |") for l in rows), rows
    # 台帳の矢印を 1 本消すと、文書の図が合わなくなって check が落ちる
    (tmp_path / "docs" / "theory").mkdir(parents=True)
    (tmp_path / cd.PUBLIC_MAP).write_text(yaml.safe_dump(pmap, allow_unicode=True), encoding="utf-8")
    (tmp_path / cd.PUBLIC_DOC).write_text("%s\n%s%s\n" % (cd.PUBLIC_BEGIN, text, cd.PUBLIC_END), encoding="utf-8")
    (tmp_path / cd.REGISTRY).write_text(yaml.safe_dump(registry, allow_unicode=True), encoding="utf-8")
    assert cd.public(tmp_path, True) == 0
    cut = copy.deepcopy(registry)
    row = next(r for r in cut["items"] if r["id"] == "T.187Ap")
    row["needs"] = [h for h in row["needs"] if h != "H.E2"]     # 収束（物性が違う）だけが引く仮定の矢印
    (tmp_path / cd.REGISTRY).write_text(yaml.safe_dump(cut, allow_unicode=True), encoding="utf-8")
    assert cd.render_public(cut, pmap) != text
    assert cd.public(tmp_path, True) == 1
