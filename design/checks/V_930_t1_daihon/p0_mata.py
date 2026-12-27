"""P0 を、許した場所の外を開けない形で流し直し、置いてある出力と 1 字ずつ照らす。使い方：p0_mata.py TREE RUN"""
import sys, os, importlib.util
TREE, RUN = map(os.path.abspath, sys.argv[1:3]); os.makedirs(RUN)
import numpy as np, sympy, scipy.sparse, scipy.linalg
OKP = [TREE, RUN, os.path.realpath(sys.prefix), "/usr/lib", "/usr/local/lib", "/dev/null"]; OPENS = []; GIT = set()
def hook(ev, a):
    if ev in ("open", "os.listdir", "os.scandir") and (a[0] is None or isinstance(a[0], (str, bytes))):
        p = os.path.realpath(os.fsdecode(a[0] or "."))
        if not any(p == q or p.startswith(q + os.sep) for q in OKP): raise PermissionError("許した場所の外：" + p)
        OPENS.append(p)
    elif ev == "subprocess.Popen":
        GIT.add(" ".join(a[1][3:]))
        if a[1][0] != "git": raise PermissionError("git のほかの命令")
sys.addaudithook(hook)
try: open(os.path.join(os.path.dirname(RUN), "otori.txt")); print("外 止まらない"); sys.exit(1)
except PermissionError: print("合 許した場所の外の open が止まる")
sp = importlib.util.spec_from_file_location("t1", os.path.join(TREE, "design/checks/930/t1.py")); t1 = importlib.util.module_from_spec(sp); sp.loader.exec_module(t1)
out = os.path.join(RUN, "p0_out.txt"); so = sys.stdout; sys.stdout = open(os.path.join(RUN, "so.txt"), "w"); rc = t1.p0(48, os.path.join(RUN, "D"), out); sys.stdout.close(); sys.stdout = so
a = open(out).read().splitlines(); b = open(os.path.join(TREE, "design/checks/930/t1_p0_out.txt")).read().splitlines()
print("返り", rc, "行の数", len(a), len(b)); print("違う行："); [print(" 今 ", x[:200], "\n 前 ", y[:200]) for x, y in zip(a, b) if x != y]
print("木の中で開いた物：", sorted({os.path.relpath(p, TREE) for p in OPENS if p.startswith(TREE) and "__pycache__" not in p}))
print("作業の場所で開いた物の数：", len({p for p in OPENS if p.startswith(RUN)})); print("git：", sorted(GIT))
