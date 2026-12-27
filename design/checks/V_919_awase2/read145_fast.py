"""read145.py (not changed) after fastA and r3t are loaded, as in run145.py, so that the start shape of S1 is made with the same round-off. Mouth without values only: any further argument is refused.
source crest/step/env.sh theoremA 24 1; TREE=<tree> python -B read145_fast.py ROOT"""
import os, sys
if len(sys.argv) != 2: sys.exit("only the mouth without values")
sys.path.insert(0, os.environ["TREE"] + "/design/checks/145_teki_run"); import fastA, r3t, read145; sys.exit(read145.main([sys.argv[1]]))
