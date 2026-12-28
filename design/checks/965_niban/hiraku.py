"""#965 の値を開く前の門。niban.py（順 2）と b1_yomi.py（B1 の読み）が、保存した状態・keiki.jsonl を開く前に呼ぶ（P 統括の決め #965 8137439548）。
  permit(表の版, 組)：tools/ops/open_gate.py の require_open（main の now.md の許しの行）。行が無ければ SystemExit。
  mine(道の列)：全部が、この置き場の _out/（試しが自分で作る所）の中の実体か。そうでない物は、許しなしに開かない。
  check_b1(置き場, real)：段 A と mon.py が 3 格子とも通ったか。1 つでも通らなければ、3 格子とも開かない（順 2 も）。
この台本には、許しを差し替える引数も環境の変数も無い。numpy は読まない。"""
import importlib.util, os, re, subprocess, sys
HERE = os.path.dirname(os.path.abspath(__file__)); TOP = os.path.normpath(os.path.join(HERE, "..", "..", ".."))
GRIDS = {24: 24, 36: 54, 48: 96}      # 格子 → 歩の数
COMMIT = "499157c408c09299a1b79b223bd28df4e1316647"      # B1 の台本の版
TOOLS = ["design/checks/943_keiki/" + f for f in ("mon.py", "kurabe.py", "terashi.py", "hitotsu.py")] + ["crest/step/envgate.py", "crest/step/curve.py"]
ROWS = ["a24", "b24", "kurabe", "mon24", "b36", "mon36", "b48", "mon48"]      # b1.sh の exit.tsv の名
def permit(table, group):
    if not re.fullmatch(r"[0-9a-f]{40}", table or ""): raise SystemExit("hiraku: the table version must be a commit of 40 characters")
    for k in list(os.environ):      # git の向き先や設定を環境から差し替えられないように（読めなければ、開かない側に倒れる）
        if k in ("GIT_DIR", "GIT_WORK_TREE", "GIT_COMMON_DIR", "GIT_NAMESPACE", "GIT_OBJECT_DIRECTORY", "GIT_ALTERNATE_OBJECT_DIRECTORIES") or k.startswith("GIT_CONFIG"): del os.environ[k]
    spec = importlib.util.spec_from_file_location("open_gate", os.path.join(TOP, "tools", "ops", "open_gate.py")); m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m)
    return m.require_open(table, group)
def mine(paths):
    own = os.path.realpath(os.path.join(HERE, "_out")) + os.sep
    return all(os.path.realpath(p).startswith(own) for p in paths)
def stop(why): raise SystemExit("hiraku: B1 is not to be opened on any grid (and step 2 stops): " + why)
def recorded(okiba):
    """b1.sh の exit.tsv の出口の番号。8 本がそろい、走りと kurabe は 0、mon は 0 か 3"""
    f = os.path.join(okiba, "exit.tsv")
    if not os.path.isfile(f): stop("no exit.tsv")
    got = {}
    for l in open(f):
        q = l.rstrip("\n").split("\t")
        if q[0] in ROWS:
            if q[0] in got or len(q) != 3: stop("exit.tsv: a row is doubled or broken: " + q[0])
            got[q[0]] = (q[1], q[2])
    miss = [n for n in ROWS if n not in got]
    if miss: stop("exit.tsv: rows missing: " + " ".join(miss))
    bad = [f"{n} exit {c}" for n, (s, c) in got.items() if s != "yes" or c not in (("0", "3") if n.startswith("mon") else ("0",))]
    if bad: stop(", ".join(bad))
    return {N: int(got[f"mon{N}"][1]) for N in GRIDS}
def rerun(okiba):
    """置いた版の kurabe.py と mon.py を、もう 1 度流して出口を見る（出るのは外れの名だけ。画面に出さない）"""
    tree = os.path.join(okiba, "tree")
    for f in TOOLS:
        want = subprocess.run(["git", "-C", TOP, "show", f"{COMMIT}:{f}"], capture_output=True, check=True).stdout
        if not os.path.isfile(os.path.join(tree, f)) or open(os.path.join(tree, f), "rb").read() != want: stop("the tool in the tree is not that of the version: " + f)
    K = os.path.join(tree, "design", "checks", "943_keiki"); out = lambda n: os.path.join(okiba, "out", n)
    run = lambda *a: subprocess.run([sys.executable, "-B", "-I", *a], cwd=okiba, capture_output=True).returncode
    if run(os.path.join(K, "kurabe.py"), "--N", "24", out("a24"), out("b24")) != 0: stop("kurabe.py (stage A) does not pass")
    codes = {N: run(os.path.join(K, "mon.py"), "--N", str(N), out(f"b{N}")) for N in GRIDS}
    bad = [f"mon.py N = {N} exit {c}" for N, c in codes.items() if c not in (0, 3)]
    if bad: stop(", ".join(bad))
    return codes
def check_b1(okiba, real):
    """格子 → mon.py の出口（0 か 3）。real でない時（自作の置き場）は、exit.tsv の記録だけを見る"""
    codes = recorded(okiba)
    return rerun(okiba) if real else codes
