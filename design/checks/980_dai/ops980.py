"""試しだけで使う：#1046 の道具（tools/ops/run_names.py）が木にまだ無い時、K 整備の枝の版を、字を替えずに、置き場 T/ops へ出して読めるようにする。本物の走りの台本は、木の tools/ops の物だけを読む（無ければ始まらない）。"""
import os, sys, subprocess; ROOT = os.path.abspath(os.path.dirname(os.path.abspath(__file__)) + "/../../.."); HAN, FILE = "e99204d88fd5269911691640b97952873c255f9d", "tools/ops/run_names.py"
def oku(T):
    if os.path.exists(f"{ROOT}/{FILE}"): return
    b = subprocess.run(["git", "-C", ROOT, "show", f"{HAN}:{FILE}"], capture_output=True, check=True).stdout; os.makedirs(T + "/ops"); open(T + "/ops/run_names.py", "wb").write(b); os.environ["PYTHONPATH"] = T + "/ops"; sys.path.append(T + "/ops")
