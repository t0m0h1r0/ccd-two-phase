"""tools145.py (not changed) with every statement of tables() on its own: a statement that fails is named and the rest goes on. TREE=<tree> tools_all.py TMP"""
import ast, os, sys
D = os.environ["TREE"] + "/design/checks/145_teki_run"; p = D + "/tools145.py"; src = open(p).read(); t = ast.parse(src); n = [0, 0]
def fell(line, text, e): n[1] += 1; print(f"FELL line {line}: {type(e).__name__}: {str(e)[:60]} | {text}")
for f in t.body:
    if isinstance(f, ast.FunctionDef) and f.name == "tables":
        o = []
        for s in f.body:
            if isinstance(s, (ast.FunctionDef, ast.Import)): o.append(s); continue
            n[0] += 1; seg = " ".join(ast.get_source_segment(src, s).split())[:110]; q = ast.parse(f"try: pass\nexcept Exception as e_: FELL_({s.lineno}, {seg!r}, e_)").body[0]; q.body = [s]; o.append(q)
        f.body = o
ast.fix_missing_locations(t); g = dict(__name__="tools145_all", __file__=p, FELL_=fell); exec(compile(t, p, "exec"), g); g["tables"](sys.argv[1]); print(f"{g['N_'][0]} rows, {len(g['BAD'])} bad, {n[1]} of {n[0]} statements fell"); [print("  BAD", b) for b in g["BAD"]]
