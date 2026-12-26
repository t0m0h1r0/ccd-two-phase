"""parts of one step of the residual gate (tg_gate.py, unchanged text; every statement of one(k) is timed and its peak memory read). gp.py RUNDIR K OUT.json ; then the same step once more under cProfile for the inside of the parts. No gate value is printed."""
import ast, json, os, sys, time, cProfile, pstats, io, numpy as np
d, K, out = sys.argv[1], int(sys.argv[2]), sys.argv[3]; C = "@A@/cstop"; f = C + "/tg_gate.py"; s = open(f).read(); s = s[:s.index("with open(D_ +")]; T = []
def hwm(): return int(next(l for l in open("/proc/self/status") if l.startswith("VmHWM")).split()[1])/2**20
def rss(): return int(next(l for l in open("/proc/self/status") if l.startswith("VmRSS")).split()[1])/2**20
def tick(i, begin):
    if begin: open("/proc/self/clear_refs", "w").write("5"); T.append([i, time.process_time(), time.perf_counter(), rss()])
    else: t = T[-1]; T[-1] = [t[0], time.process_time() - t[1], time.perf_counter() - t[2], t[3], hwm(), rss()]
LAB = []
class W(ast.NodeTransformer):
    def body(self, b):
        o = []
        for x in b:
            if isinstance(x, ast.For): x.body = self.body(x.body); o.append(x)
            elif isinstance(x, ast.Return): o.append(x)
            else: i = len(LAB); LAB.append(ast.unparse(x)[:150]); o += [ast.parse(f"__tick({i}, True)").body[0], x, ast.parse(f"__tick({i}, False)").body[0]]
        return o
    def visit_FunctionDef(self, n):
        if n.name == "one": n.body = self.body(n.body)
        return n
t = ast.fix_missing_locations(W().visit(ast.parse(s))); g = dict(__name__="gp", __file__=f, __tick=tick); sys.argv = ["tg_gate.py", d]; t0 = time.process_time(); exec(compile(t, "tg_gate_timed", "exec"), g); setup = time.process_time() - t0
one = g["one"]; a = one(K); parts = {}
for r in T: q = parts.setdefault(r[0], [0, 0., 0., 0., 0.]); q[0] += 1; q[1] += r[1]; q[2] += r[2]; q[3] = max(q[3], r[4]); q[4] = r[5]
T.clear(); p = cProfile.Profile(); p.enable(); one(K + 1); p.disable(); st = pstats.Stats(p, stream=io.StringIO()); fn = sorted(([f"{os.path.basename(k[0])}:{k[1]}:{k[2]}", v[1], round(v[2], 3), round(v[3], 3)] for k, v in st.stats.items()), key=lambda v: -v[2])[:45]; cu = sorted(([f"{os.path.basename(k[0])}:{k[1]}:{k[2]}", v[1], round(v[2], 3), round(v[3], 3)] for k, v in st.stats.items() if k[0].startswith("@A@")), key=lambda v: -v[3])[:40]
json.dump(dict(run=d, k=K, setup_cpu=setup, cpu=sum(v[1] for v in parts.values()), wall=sum(v[2] for v in parts.values()), parts=[dict(text=LAB[i], calls=v[0], cpu=round(v[1], 3), wall=round(v[2], 3), peak_GB=round(v[3], 2), after_GB=round(v[4], 2)) for i, v in parts.items()], own_time=fn, cumulative=cu, load=os.getloadavg()), open(out, "w"), indent=1); r = json.loads(open(d + "/gate.jsonl").readlines()[K - 1]); print("k", K, "same as the record:", json.dumps(a) == json.dumps(r) or {k: "differs" for k in a if json.dumps(a[k]) != json.dumps(r[k])})
