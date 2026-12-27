"""機械の照らし（#943 の 3 節の 4）：写しと元の字の差が「足した行だけ」か。
足した行は末尾に #943+ の印を持つ。印の行を除いた写しは、元と 1 字も違わない（消えた行・替えた行・印の無い足しは、どれも外れ）。
印の行には、さらに次を求める：その行だけで閉じる、代入・式・hat からの import だけ（複合文は外れ）／元に在る名に代入しない（門の o に、元の字に無い鍵を足すのはよい）／呼ぶ関数は CALLS に挙げた物だけ（`X.fill`・`out=` などの、その場で書く形は載せていない）。足した文を除いた写しは、文の木としても元と同じ。
見えない物：CALLS に挙げた関数の中の働き（人が読んだ）。
  terashi.py                        この置き場の写しの全部（one・offset・near・門）
  terashi.py ORIG COPY              ファイルの組 1 つ
  terashi.py --kaeta 6,8 ORIG COPY  別の決まり（B3-τ）：行の数が同じで、違う行が挙げた番号の全部で、それだけ
外れなら出口 1。"""
import ast, difflib, hashlib, os, re, sys
TAG = "#943+"; HERE = os.path.dirname(os.path.abspath(__file__)); STEP = os.path.normpath(os.path.join(HERE, "..", "..", "..", "crest", "step")); STOP = os.path.join(STEP, "setups", "stop_tau_h4")
def read(p):
    with open(p, encoding="utf-8") as f: return f.read()
sha = lambda p: hashlib.sha256(open(p, "rb").read()).hexdigest()
def function(src, name):
    """src の中の一番上の段の関数 name の字（1 つだけ在る事を求める）"""
    q = [n for n in ast.parse(src).body if isinstance(n, ast.FunctionDef) and n.name == name]
    if len(q) != 1: raise ValueError(f"{name}: {len(q)} definitions")
    return "".join(src.splitlines(True)[q[0].lineno - 1:q[0].end_lineno])
# 足した行に許す物（ここに無い物は外れ）。どれも、渡した配列を書き替えない事を人が読んだ
CALLS = {"KI.one", "KI.offset", "KI.near", "float", "bool", "max", "evalz", "u", "np.abs", "np.sqrt", "np.linalg.solve", "sl.solve", "hat_a", "trial_a", "kap", "q.load", "q.gram", "G.bmat", "D.force"}; ENDS = {"max", "sum", "toarray"}; KEYS = {"assume_a"}; MODULES = {"hat"}
def _line(text, names, orig):
    """印の行 1 つの外れの一覧。許す文は、代入・式・hat からの import だけ（if・for・with などの複合文は、後ろの else を奪い得るので外れ）"""
    try: tree = ast.parse(text.strip())
    except SyntaxError: return ["the added line is not a complete statement"]
    bad = []
    def target(t):
        if isinstance(t, (ast.Tuple, ast.List)): [target(q) for q in t.elts]
        elif isinstance(t, ast.Name): bad.extend([f"assigns to a name of the original: {t.id}"] if t.id in names else [])
        elif isinstance(t, ast.Subscript) and isinstance(t.value, ast.Name) and t.value.id == "o" and isinstance(t.slice, ast.Constant) and isinstance(t.slice.value, str): bad.extend(["writes over a key of the original: " + t.slice.value] if f'"{t.slice.value}"' in orig or f"'{t.slice.value}'" in orig else [])
        elif ast.unparse(t) != "KI.quiet": bad.append("writes into " + ast.unparse(t))
    for n in tree.body:
        if isinstance(n, ast.Assign): [target(t) for t in n.targets]
        elif isinstance(n, ast.ImportFrom):
            if n.module not in MODULES: bad.append(f"import from {n.module}")
            bad.extend(f"import over a name of the original: {a.asname or a.name}" for a in n.names if (a.asname or a.name) in names)
        elif not isinstance(n, ast.Expr): bad.append("statement not allowed: " + type(n).__name__)
    for n in ast.walk(tree):
        if isinstance(n, (ast.NamedExpr, ast.Await, ast.Yield, ast.YieldFrom)): bad.append(type(n).__name__)
        if isinstance(n, ast.Call):
            c = ast.unparse(n.func); tail = isinstance(n.func, ast.Attribute) and isinstance(n.func.value, ast.Call) and n.func.attr in ENDS
            if c not in CALLS and not tail: bad.append("call not allowed: " + c)
            bad.extend(f"keyword not allowed: {k.arg}" for k in n.keywords if k.arg not in KEYS)
    return bad
class _Drop(ast.NodeTransformer):
    """印の行から始まる文を除く"""
    def __init__(s, at): s.at = at
    def visit(s, n): return None if isinstance(n, ast.stmt) and n.lineno in s.at else s.generic_visit(n)
def check(orig, copy):
    """(足した行の一覧, 外れの一覧)。外れが空なら「足した行だけ」"""
    a, b = orig.splitlines(), copy.splitlines(); mark = [l.rstrip().endswith(TAG) for l in b]; add = [l for l, m in zip(b, mark) if m]; rest = [l for l, m in zip(b, mark) if not m]; bad = []
    if TAG in orig: bad.append("the original holds the mark already")
    if rest != a: bad += [f"{t}: original lines {i1 + 1}-{i2}, copy (without added lines) {j1 + 1}-{j2}" for t, i1, i2, j1, j2 in difflib.SequenceMatcher(None, a, rest, autojunk=False).get_opcodes() if t != "equal"] or ["line ends differ"]
    tree = ast.parse(orig); names = {n.id for n in ast.walk(tree) if isinstance(n, ast.Name)} | {n.name for n in ast.walk(tree) if isinstance(n, (ast.FunctionDef, ast.ClassDef))} | {n.arg for n in ast.walk(tree) if isinstance(n, ast.arg)} | {(n.asname or n.name).split(".")[0] for n in ast.walk(tree) if isinstance(n, ast.alias)}
    try: same = ast.dump(_Drop({i + 1 for i, m in enumerate(mark) if m}).visit(ast.parse(copy))) == ast.dump(tree)
    except SyntaxError: same = False
    if not same: bad.append("without the added statements the copy is not the same program")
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
TAU_LINES = {6: r"M = \{[0-9:, ]+\}\[N\]", 8: r"abs\(TAU\*N\*N - [0-9.]+\) < 1e-12"}
def btau(orig, copy):
    """B3-τ の ts.py の写し：替えた行が 6・8 行の 2 つだけで、その行の中でも、歩の数の表と τN² の数だけ"""
    bad = changed(orig, copy, list(TAU_LINES)); a, b = orig.splitlines(), copy.splitlines()
    for i, p in TAU_LINES.items():
        if not bad and (len(re.findall(p, a[i - 1])) != 1 or re.sub(p, "#", a[i - 1]) != re.sub(p, "#", b[i - 1])): bad.append(f"line {i}: more than the number is changed")
    return bad
def launch(ts, trial):
    """走りの台本 ts を流してよいか（走りと門の起動の時に呼ぶ）。元の ts.py そのもの、B3-τ の写し、または試し（trial。格子が 24 より小さい時だけ）。外れの一覧と種類を返す"""
    a, b = read(os.path.join(STOP, "ts.py")), read(ts)
    if a == b: return "original", []
    if trial: n = os.environ.get("N", ""); return "trial", [] if n.isdigit() and int(n) < 24 else [f"--tameshi is for grids below 24 only (N = {n or 'unset'})"]
    return "tau", btau(a, b)
def options(a, words):
    """(選びの字を除いた残り, {選び: 値})。words は 選び → 値を取るか"""
    rest, o, a = [], {}, list(a)
    while a:
        q = a.pop(0)
        if not q.startswith("--"): rest.append(q)
        elif q not in words or (words[q] and not a): raise SystemExit("unknown option " + q)
        else: o[q] = a.pop(0) if words[q] else True
    return rest, o
def main(a):
    if a and a[0] == "--kaeta": r = [(os.path.basename(a[2]), 0, changed(read(a[2]), read(a[3]), [int(v) for v in a[1].split(",")]))]
    elif a: add, bad = check(read(a[0]), read(a[1])); r = [(os.path.basename(a[0]), len(add), bad)]
    else: r = all_pairs()
    for n, k, bad in r: print(n, "NG" if bad else "ok", f"added {k}", *bad, sep=" | ")
    return int(any(q[2] for q in r))
if __name__ == "__main__": sys.exit(main(sys.argv[1:]))
