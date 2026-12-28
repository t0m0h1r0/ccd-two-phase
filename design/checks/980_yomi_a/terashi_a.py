"""線 8 の 3 量の式を、定義の元の字と照らす。terashi_a.py <read145.py の写し> <crest/step>
定義の元（1d9f1128 の read145.py）から Op・area・shape・pressure の字だけを取り出して実行し、yomi_a.py の式と、作った曲線で比べる。走りは読まない。"""
import os, sys
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"): os.environ[_v] = "1"
sys.dont_write_bytecode = True
import ast, math, importlib.util
import numpy as np

src, step = sys.argv[1], os.path.abspath(sys.argv[2])
sys.path.insert(0, step)
import t4
from curve import evalz

tree = ast.parse(open(src, encoding="utf-8").read())
want = {"Op", "area", "shape", "pressure"}
body = [n for n in tree.body if isinstance(n, (ast.FunctionDef, ast.ClassDef)) and n.name in want]
assert {n.name for n in body} == want, "定義の元に 4 つが無い"
old = dict(np=np, math=math, t4=t4, evalz=evalz, R=0.26, TAB={})
exec(compile(ast.Module(body=body, type_ignores=[]), src, "exec"), old)

spec = importlib.util.spec_from_file_location("yomi", os.path.join(os.path.dirname(os.path.abspath(__file__)), "yomi_a.py"))
Y = importlib.util.module_from_spec(spec); spec.loader.exec_module(Y)

rng = np.random.default_rng(980)
base = 0.5 + 0.5j + 0.27 * np.exp(2j * np.pi * np.arange(16) / 16)
worst = dict(area=0.0, shape=0.0, p=0.0)
for _ in range(20):
    c0, cm, c1 = (base + 2e-3 * (rng.standard_normal(16) + 1j * rng.standard_normal(16)) for _ in range(3))
    o, m, a, e = Y.Curve(c0), Y.Curve(cm), Y.Curve(c1), Y.Curve((c0 + c1) / 2)
    worst["area"] = max(worst["area"], abs(o.A / old["area"](c0) - 1))
    worst["shape"] = max(worst["shape"], abs(Y.shape(o, 0.26) - old["shape"](c0)))
    worst["p"] = max(worst["p"], abs((Y.pressure_q(o, m, a, e) * math.sqrt(o.A / math.pi) - 1) - old["pressure"](c0, cm, c1)))
ok = max(worst.values()) < 1e-11
print("OK" if ok else "NG", "定義の元との差の最大（曲線 20 組）：" + "、".join(f"{k} {v:.1e}" for k, v in worst.items()))
sys.exit(0 if ok else 1)
