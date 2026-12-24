"""tools/theory/list_negations.py の試験（標準の道具だけ）。"""

import importlib.util
import io
import tempfile
import unittest
from contextlib import redirect_stdout
from pathlib import Path

SPEC = importlib.util.spec_from_file_location(
    "list_negations", Path(__file__).resolve().parents[1] / "tools" / "theory" / "list_negations.py")
ln = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(ln)

NOTE = """# 5.1 定理 P
証明の途中。接線の残差は 𝓔 に入らず、節点の間隔（(N)・(K-t)）に積もるので、別の条件で抑える。次の文は肯定で、`ξ_t` を読む。
| 面積 `α_n` | 丸めなので効かない |

```
接線の残差は使わない（囲みの中なので拾わない）。
```
`Foo_x` は要らない。
"""
LEMMA = NOTE + "\n補題：`|T| ≤ C‖∂_sξ_t‖`。\n"


class ListNegations(unittest.TestCase):
    def setUp(self):
        self.dir = tempfile.TemporaryDirectory()
        self.old, self.new = Path(self.dir.name) / "old.md", Path(self.dir.name) / "new.md"
        self.old.write_text(NOTE, encoding="utf-8")
        self.new.write_text(LEMMA, encoding="utf-8")

    def tearDown(self):
        self.dir.cleanup()

    def run_main(self, *argv):
        out = io.StringIO()
        with redirect_stdout(out):
            code = ln.main(list(argv))
        return code, out.getvalue()

    def test_the_sentence_of_the_incident_is_found_from_the_symbol_the_lemma_reads(self):
        # 文は「接線の残差」、補題は ξ_t。綴りは重ならないので、別名の表が要る
        rows = ln.pick(list(ln.negations(self.old)), ["‖∂_sξ_t‖"])
        self.assertEqual([r["line"] for r in rows], [2])
        self.assertIn("𝓔 に入らず", rows[0]["text"])

    def test_without_the_alias_table_it_is_missed(self):
        keep, ln.GROUPS = ln.GROUPS, type(ln.GROUPS)()
        try:
            self.assertEqual(ln.pick(list(ln.negations(self.old)), ["‖∂_sξ_t‖"]), [])
        finally:
            ln.GROUPS = keep

    def test_changed_lists_old_negations_of_what_the_new_text_reads(self):
        code, text = self.run_main("--changed", str(self.old), str(self.new))
        self.assertEqual(code, 0)
        self.assertIn("接線の残差は 𝓔 に入らず", text)
        self.assertNotIn("丸めなので効かない", text)

    def test_unknown_symbol_is_still_listed_and_fences_are_skipped(self):
        code, text = self.run_main("--notes", str(self.old))
        self.assertEqual(code, 0)
        self.assertIn("（組に入らない）", text)
        self.assertNotIn("囲みの中", text)
        self.assertEqual(len(list(ln.negations(self.old))), 3)

    def test_a_table_row_is_read_as_a_whole(self):
        # 量は左の升、否定は右の升（C 8029375678 の漏れ）
        rows = ln.pick(list(ln.negations(self.old)), ["α_n"])
        self.assertEqual([r["line"] for r in rows], [3])
        self.assertIn("効かない", rows[0]["text"])

    def test_a_sentence_outside_a_table_is_not_widened(self):
        self.new.write_text("`ξ_t` を読む。ほかの物は使わない。\n", encoding="utf-8")
        self.assertEqual(ln.pick(list(ln.negations(self.new)), ["ξ_t"]), [])

    def test_symbol_query_outside_the_table(self):
        self.assertEqual(len(ln.pick(list(ln.negations(self.old)), ["Foo_x"])), 1)


if __name__ == "__main__":
    unittest.main()
