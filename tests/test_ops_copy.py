"""A copy of tools/ops beside a stand-in for the harness's problems.py (no open problem ticket), for the tests that run
merge_check.py as a program: the real one beside this clone, if any, and the tickets on GitHub do not enter them."""
import os
import shutil

OPS = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "tools", "ops")
STUB = "def bosses():\n    return 'P'\n\n\ndef stops(repo, number, body, branch, files, get, heads):\n    return %r\n"


def copied(tmp, stops=()):
    """The path of merge_check.py in the copy under tmp; stops: what the stand-in answers."""
    base = os.path.join(str(tmp), "ops_copy")
    ops, stub = os.path.join(base, "research", "tools", "ops"), os.path.join(base, "ai-research-harness", "tools", "ops")
    if not os.path.isdir(ops):
        shutil.copytree(OPS, ops, ignore=shutil.ignore_patterns("__pycache__"))
        os.makedirs(stub)
    with open(os.path.join(stub, "problems.py"), "w", encoding="utf-8") as f:
        f.write(STUB % list(stops))
    return os.path.join(ops, "merge_check.py")


def test_the_copy_answers_for_the_harness(tmp_path):
    import importlib.util
    spec = importlib.util.spec_from_file_location("mc_copy", copied(tmp_path, ["止まる"]))
    mc = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mc)
    assert mc.problem_reasons("1", "", None, []) == ["止まる"]
