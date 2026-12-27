"""機械の照らし（#943 の 3 節の 4）：写しと元の字の差が「足した行だけ」か。
足した行は末尾に #943+ の印を持つ。印の行を除いた写しは、元と 1 字も違わない（消えた行・替えた行・印の無い足しは、どれも外れ）。
印の行には、さらに次を求める：その行だけで文として閉じる／流れを変える文（return・break・continue・raise・del・global・nonlocal・代入式）を持たない／元に在る名に代入しない（元の辞書に、元の字に無い鍵を足すのはよい）。
見えない物：足した行が呼ぶ関数の中の働き（人が読む）。
  terashi.py                        この置き場の写しの全部（one・offset・near・門）
  terashi.py ORIG COPY              ファイルの組 1 つ
  terashi.py --kaeta 6,8 ORIG COPY  別の決まり（B3-τ）：行の数が同じで、違う行が挙げた番号の全部で、それだけ
外れなら出口 1。"""
import ast, difflib, hashlib, os, sys
TAG = "#943+"; HERE = os.path.dirname(os.path.abspath(__file__)); STEP = os.path.normpath(os.path.join(HERE, "..", "..", "..", "crest", "step")); STOP = os.path.join(STEP, "setups", "stop_tau_h4")
def read(p):
    with open(p, encoding="utf-8") as f: return f.read()
sha = lambda p: hashlib.sha256(open(p, "rb").read()).hexdigest()
def function(src, name):
    """src の中の一番上の段の関数 name の字（1 つだけ在る事を求める）"""
    q = [n for n in ast.parse(src).body if isinstance(n, ast.FunctionDef) and n.name == name]
    if len(q) != 1: raise ValueError(f"{name}: {len(q)} definitions")
    return "".join(src.splitlines(True)[q[0].lineno - 1:q[0].end_lineno])
def _root(t):
    while isinstance(t, (ast.Attribute, ast.Subscript, ast.Starred)): t = t.value
    return t.id if isinstance(t, ast.Name) else None
def _line(text, names, orig):
    """印の行 1 つの外れの一覧"""
    try: tree = ast.parse(text.strip())
    except SyntaxError: return ["the added line is not a complete statement"]
    bad = []
    def target(t):
        if isinstance(t, (ast.Tuple, ast.List)): [target(q) for q in t.elts]; return
        n = _root(t)
        if n is None: bad.append("assignment with an unreadable target")
        elif n in names:
            key = t.slice.value if isinstance(t, ast.Subscript) and isinstance(t.value, ast.Name) and isinstance(t.slice, ast.Constant) and isinstance(t.slice.value, str) else None
            if key is None or f'"{key}"' in orig or f"'{key}'" in orig: bad.append(f"assigns to a name of the original: {n}")
    def go(n):
        if isinstance(n, (ast.Return, ast.Break, ast.Continue, ast.Raise, ast.Delete, ast.Global, ast.Nonlocal, ast.NamedExpr)): bad.append(type(n).__name__)
        if isinstance(n, ast.Assign): [target(t) for t in n.targets]
        elif isinstance(n, (ast.AugAssign, ast.AnnAssign, ast.For)): target(n.target)
        elif isinstance(n, ast.With): [target(i.optional_vars) for i in n.items if i.optional_vars]
        elif isinstance(n, (ast.Import, ast.ImportFrom)): bad.extend(f"import over a name of the original: {a.asname or a.name}" for a in n.names if (a.asname or a.name).split(".")[0] in names)
        elif isinstance(n, (ast.FunctionDef, ast.ClassDef)):
            if n.name in names: bad.append(f"definition over a name of the original: {n.name}")
            return
        for c in ast.iter_child_nodes(n): go(c)
    go(tree); return bad
def check(orig, copy):
    """(足した行の一覧, 外れの一覧)。外れが空なら「足した行だけ」"""
    a, b = orig.splitlines(), copy.splitlines(); mark = [l.rstrip().endswith(TAG) for l in b]; add = [l for l, m in zip(b, mark) if m]; rest = [l for l, m in zip(b, mark) if not m]; bad = []
    if TAG in orig: bad.append("the original holds the mark already")
    if rest != a: bad += [f"{t}: original lines {i1 + 1}-{i2}, copy (without added lines) {j1 + 1}-{j2}" for t, i1, i2, j1, j2 in difflib.SequenceMatcher(None, a, rest, autojunk=False).get_opcodes() if t != "equal"] or ["line ends differ"]
    tree = ast.parse(orig); names = {n.id for n in ast.walk(tree) if isinstance(n, ast.Name)} | {n.name for n in ast.walk(tree) if isinstance(n, (ast.FunctionDef, ast.ClassDef))} | {n.arg for n in ast.walk(tree) if isinstance(n, ast.arg)} | {(n.asname or n.name).split(".")[0] for n in ast.walk(tree) if isinstance(n, ast.alias)}
    for l in add: bad += [f"added line `{l.strip()[:50]}...`: {q}" for q in _line(l, names, orig)]
    if not add: bad.append("no added line")
    return add, bad
def changed(orig, copy, allowed):
    a, b = orig.splitlines(), copy.splitlines()
    if len(a) != len(b): return [f"number of lines {len(a)} / {len(b)}"]
    d = [i + 1 for i, (p, q) in enumerate(zip(a, b)) if p != q]; return [] if d == sorted(allowed) else [f"changed lines {d}, allowed {sorted(allowed)}"]
PAIRS = (("one", "theta.py"), ("offset", "theta.py"), ("near", "fastA.py"))
def all_pairs():
    """[(名, 足した行の数, 外れ)]：この置き場の写しの全部"""
    u = read(os.path.join(HERE, "utsushi.py")); o = []
    for f, p in PAIRS: add, bad = check(function(read(os.path.join(STEP, p)), f), function(u, f)); o.append((f"{f} ({p})", len(add), bad))
    add, bad = check(read(os.path.join(STOP, "ts_gate.py")), read(os.path.join(HERE, "ts_gate_a.py"))); o.append(("ts_gate.py", len(add), bad)); return o
def main(a):
    if a and a[0] == "--kaeta": r = [(os.path.basename(a[2]), 0, changed(read(a[2]), read(a[3]), [int(v) for v in a[1].split(",")]))]
    elif a: add, bad = check(read(a[0]), read(a[1])); r = [(os.path.basename(a[0]), len(add), bad)]
    else: r = all_pairs()
    for n, k, bad in r: print(n, "NG" if bad else "ok", f"added {k}", *bad, sep=" | ")
    return int(any(q[2] for q in r))
if __name__ == "__main__": sys.exit(main(sys.argv[1:]))
