"""envgate.py: every variable read by crest/step is in its table; a wrong, missing or extra value stops before the script starts; the script runs unchanged otherwise. No step is made."""
import json, os, subprocess, sys
import pytest
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); sys.path.insert(0, ROOT)
import envgate as G
BASE = dict(N="24", NC="16", M="24", NTH="1024", RHO="1e2", RV="1", CASE="tgs", WT="mass", PAD="1", NGQ="12", NGCT="24", XCROSS="1", R2DROPN="1", FINALPROJ="ne", R2ETA="0")

def test_table_is_complete():
    got, other = G.names(ROOT); assert set(got) <= G.KNOWN, sorted(set(got) - G.KNOWN); assert not other, other      # a new switch in the scripts needs a row in the table

def test_search_sees_a_new_switch(tmp_path):
    (tmp_path/"a.py").write_text("import os\nx = os.environ.get('NEWONE', 1); y = os.environ['TWO']\nz = os.getenv(\"THREE\")\n"); (tmp_path/"b.py").write_text("import os\nE = os.environ\n"); got, other = G.names(tmp_path); assert set(got) == {"NEWONE", "TWO", "THREE"} and other == ["b.py:2"]

def test_look():
    assert G.look(BASE, {})[1] == [] and G.look({**BASE, "SHIFT": "0."}, {})[1] == []
    for k in G.REQ:
        if k != "SHIFT": assert len(G.look({q: v for q, v in BASE.items() if q != k}, {})[1]) == 1, k      # missing (NGQ and RHO have another default in the scripts)
    for k, v in dict(NGQ="8", WT="half", RHO="1e3", SHIFT=".3", M="48", NC="24", NTH="512", R2ETA="1e-3", FINALPROJ="x").items(): assert len(G.look({**BASE, k: v}, {})[1]) == 1, k
    for k in G.UNSET: assert G.look({**BASE, k: "1"}, {})[1] == [f"{k}: required unset, found 1"]
    assert G.look({**BASE, "RHO": "1000", "M": "48", "CQ": ".001"}, dict(RHO="1e3", M="48", CQ=".001"))[1] == [] and len(G.look(BASE, dict(RHO="1e3"))[1]) == 1 and len(G.look(BASE, dict(CQ=".001"))[1]) == 1 and G.look(BASE, dict(NOPE="1"))[1]

@pytest.mark.parametrize("extra,code", [({}, 0), (dict(TH="0"), 3), (dict(TH="1"), 3), (dict(NGQ="8"), 3)])
def test_start(tmp_path, extra, code):
    (tmp_path/"s.py").write_text("import sys, os; print('RAN', sys.argv[1:], os.path.basename(sys.argv[0]), __name__)\n")
    p = subprocess.run([sys.executable, f"{ROOT}/envgate.py", "s.py", "runs/a", "3"], cwd=tmp_path, env=dict(PATH=os.environ["PATH"], **{**BASE, **extra}), capture_output=True, text=True); assert p.returncode == code, p.stderr
    if code: assert p.stdout == "" and "NOT STARTED" in p.stderr and not (tmp_path/"runs").exists()
    else: assert p.stdout == "RAN ['runs/a', '3'] s.py __main__\n"; r = json.load(open(tmp_path/"runs"/"a.s.env.json")); assert set(r["values"]) == G.KNOWN and r["values"]["TH"] == "unset" and r["values"]["NGQ"] == "12"
