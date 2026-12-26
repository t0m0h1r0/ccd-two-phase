"""tools/ops/cost_run.py（走りの費用の記録）の試験。numpy も GitHub も使わない。"""

import importlib.util
import json
import subprocess
import sys
import textwrap
from pathlib import Path

import pytest

TOOL = Path(__file__).resolve().parents[1] / "tools" / "ops" / "cost_run.py"
_spec = importlib.util.spec_from_file_location("cost_run", TOOL)
cr = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(cr)

WORK = """
import sys, json, time, os, threading
import helper
def flow(s):
    t = time.process_time()
    while time.process_time() - t < s: sum(range(200))
def step():
    flow(.6); helper.spin(.3)
if __name__ == "__main__":
    step(); keep = bytearray(60*2**20); time.sleep(.2)
    json.dump(dict(argv=sys.argv, here=sys.path[0], name=__name__, value=sum(x*x for x in range(1000))), open(sys.argv[1], "w"))
    if len(sys.argv) > 2: {end}
"""
HELPER = "import time\ndef spin(s):\n    t = time.process_time()\n    while time.process_time() - t < s: sum(range(200))\n"


def prepare(tmp_path, end="sys.exit(3)"):
    d = tmp_path / "scripts"
    d.mkdir()
    (d / "helper.py").write_text(HELPER)
    (d / "work.py").write_text(textwrap.dedent(WORK.replace("{end}", end)))
    return d / "work.py"


def call(tmp_path, script, *args, out="c.json"):
    p = subprocess.run([sys.executable, str(TOOL), "--out", str(tmp_path / out), "--every", "0.005", "--", str(script), *map(str, args)],
                       capture_output=True, text=True, timeout=120)
    f = tmp_path / out
    return p, json.loads(f.read_text(encoding="utf-8")) if f.exists() else None


def test_the_script_runs_as_it_does_alone_and_its_parts_are_seen(tmp_path):
    s = prepare(tmp_path)
    alone = subprocess.run([sys.executable, str(s), str(tmp_path / "a.json")], timeout=120)
    p, c = call(tmp_path, s, tmp_path / "b.json")
    assert alone.returncode == p.returncode == 0, p.stderr
    a, b = (json.loads((tmp_path / n).read_text()) for n in ("a.json", "b.json"))
    assert a.pop("argv")[0] == b.pop("argv")[0] and a == b                                     # 引数・道・名・値が同じ
    parts = c["parts"]
    assert .4 < parts["点の運び"]["cpu_s"] < .9 and .15 < parts["曲線と段の連立のほか"]["cpu_s"] < .6      # flow は step の内側、spin は step の分
    assert "helper.py:spin" in parts["曲線と段の連立のほか"]["inner"]
    assert c["end"] == "done" and c["trouble"] is None and 1.0 < c["wall_s"] < 30 and c["cpu_s"] >= .9
    assert abs(sum(v["wall_s"] for v in parts.values()) - c["wall_s"]) < .3
    assert c["peak_GB"] > .06 and parts["ほか"]["rss_GB"] > .05


def test_the_exit_code_and_the_way_it_ended_are_kept(tmp_path):
    p, c = call(tmp_path, prepare(tmp_path), tmp_path / "b.json", "x")
    assert p.returncode == 3 and c["end"] == "exit 3"


def test_an_error_of_the_script_is_an_error_here_too(tmp_path):
    p, c = call(tmp_path, prepare(tmp_path, "raise ValueError('字')"), tmp_path / "b.json", "x")
    assert p.returncode == 1 and "ValueError" in p.stderr and c["end"] == "stopped by ValueError"


def test_the_record_does_not_hold_places(tmp_path):
    c = call(tmp_path, prepare(tmp_path), tmp_path / "b.json")[1]
    assert str(tmp_path) not in json.dumps(c, ensure_ascii=False) and c["args"] == ["b.json"]


def test_an_old_record_is_not_overwritten(tmp_path):
    s = prepare(tmp_path)
    (tmp_path / "c.json").write_text("{}")
    p, _ = call(tmp_path, s, tmp_path / "b.json")
    assert p.returncode == 2 and (tmp_path / "c.json").read_text() == "{}" and not (tmp_path / "b.json").exists()      # 計算も始めない


def test_a_failure_of_the_watch_does_not_stop_the_script(tmp_path):
    w = cr.Watch(0, str(tmp_path / "w.json"), {}, .001)
    w.look = lambda: 1/0
    w.start()
    w.join(5)
    assert not w.is_alive() and w.trouble == "ZeroDivisionError"
    w.write("done")
    assert json.loads((tmp_path / "w.json").read_text())["trouble"] == "ZeroDivisionError"


def test_the_innermost_part_wins():
    def flow():
        return cr.part_of(sys._getframe())[0]

    def step():
        return flow(), cr.part_of(sys._getframe())[0]
    assert step() == ("点の運び", "曲線と段の連立のほか")
    assert cr.part_of(sys._getframe(), ()) [0] == cr.OTHER


def test_the_table(tmp_path, capsys):
    c = call(tmp_path, prepare(tmp_path), tmp_path / "b.json")[1]
    (tmp_path / "d.json").write_text(json.dumps({**c, "parts": {"ほか": c["parts"]["ほか"]}}))
    assert cr.main(["--table", str(tmp_path / "c.json"), str(tmp_path / "d.json")]) == 0
    out = capsys.readouterr().out
    assert "| 終わり方 | done | done |" in out and "| 点の運び | " in out and out.count("| — |") >= 1


@pytest.mark.parametrize("a", [[], ["--out", "x"], ["--out", "x", "--"], ["--out", "x", "--every", "0", "--", "y"], ["--", "y"]])
def test_bad_words(a):
    assert cr.main(a) == 2
