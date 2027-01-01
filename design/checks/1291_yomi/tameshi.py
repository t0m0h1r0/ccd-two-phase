"""yomi.py の試し（作った入力だけ）。本物の open_gate は呼ばない（偽の物を差し込み、呼ばれた事を確かめる）。外へ聞かない。
使い方：python -I tameshi.py   （TMPDIR の下に偽の置き場を作り、終わったら消す）"""
import sys, os, json, math, types, tempfile, shutil, importlib.util, subprocess
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
import numpy as np
CALLS = []; DENY = [False]
def fake_require(v, g, repo=None):
    CALLS.append((v, g))
    if DENY[0]: raise SystemExit("開かない（偽）")
    return "0"*40
fake = types.ModuleType("tools.ops.open_gate"); fake.require_open = fake_require
for n in ("tools", "tools.ops"): sys.modules[n] = types.ModuleType(n); sys.modules[n].__path__ = []
sys.modules["tools.ops.open_gate"] = fake
def load():
    s = importlib.util.spec_from_file_location("yomi", HERE + "/yomi.py"); m = importlib.util.module_from_spec(s); s.loader.exec_module(m); return m
Y = load(); assert CALLS == [(Y.TABLE, Y.GROUP)], "偽の門が呼ばれていない"
tmp = tempfile.mkdtemp(); code = tempfile.mkdtemp()
t4, curve = Y.load_curve_tools(code)
M, NC = 4, 32
def circle(pert=0.0):
    z = 0.5 + 0.5j + 0.26*np.exp(2j*np.pi*np.arange(NC)/NC)*(1 + pert*np.cos(2*2*np.pi*np.arange(NC)/NC))
    N = np.stack([t4.pphi(np.arange(NC)*1.0 - m, NC) for m in range(NC)], 1)
    return np.linalg.solve(N, z)
def make(case, drop="l"):
    d = os.path.join(tmp, case, "S0_%s_48_1" % drop); os.makedirs(d)
    rL, rH = (1e-3, 1.0) if drop == "l" else (1.0, 1e-3)
    head = dict(name=os.path.basename(d), kind="S0", drop=drop, pos="1", N=48, Nc=32, M=M, ten=64, NTH=2048, kn=True, U=[0.0, 0.0], rL=rL, rH=rH, muL=0.01, muH=0.01, SGM=0.1, R=0.26, center=[0.5, 0.5], T=1.0, theta=0.08, WT="mass", force=False, load=False, hyou="H", tau=1.0/M)
    lines = [dict(head=head)]
    for k in range(M + 1):
        r = dict(k=k, u_rho=1e-14, umax_L=1e-13, umax_H=1e-13, area=0.2)
        if k: r.update(bad_w=0, kn=dict(dual_s=1e-15, dual_e=1e-15), stop=dict(theta=1e-15, map=1e-15), E_step=dict(visc=1e-30))
        if case in ("u_out_small_F", "u_out_big_F") and k == 2: r["u_rho"] = 5e-11
        if case == "u_out_big_F" and k: r["kn"] = dict(dual_s=1e-11, dual_e=0.0)
        if case == "vmax_out" and k == 3: r["umax_H"] = 2e-9
        if case == "area_out" and k == 1: r["area"] = 0.2*(1 + 5e-12)
        if case == "missing" and k == 2: del r["kn"]["dual_s"]
        if case == "nan" and k == 2: r["u_rho"] = float("nan")
        if case == "neg_visc" and k == 2: r["E_step"] = dict(visc=-1e-30)
        lines.append(dict(rec=r))
        c = circle(1e-4 if case == "shape_out" and k == 2 else 0.0)
        if not (case == "lost_state" and k == 3): np.savez(d + "/s_%03d.npz" % k, c1=c, y1=np.zeros(1), cells=np.zeros(2, int))
        if k: np.savez(d + "/st_%03d.npz" % k, cm=circle(1e-4 if case == "shape_out" and k == 3 else 0.0), ym=np.zeros(1))
    if case == "died": lines = lines[:4] + [dict(died=3, why="x")]
    elif case == "unfinished": lines = lines[:4]
    else: lines.append(dict(done=True))
    open(d + "/log", "w").writelines(json.dumps(q) + "\n" for q in lines)
    return os.path.join(tmp, case)
CASES = ["inside", "u_out_small_F", "u_out_big_F", "vmax_out", "area_out", "shape_out", "missing", "nan", "neg_visc", "lost_state", "died", "unfinished"]
try:
    for case in CASES:
        root = make(case)
        o = Y.run(root, M=M, names=("S0_l_48_1",), hyou="H")[0]
        print(case, "|", " ".join("%s=%s" % kv for kv in o["lines"].items()), "|", o["word_row"], "| stopped=%s" % o.get("stopped"), "|", "; ".join(o["problems"])[:150], "| shape %.1e press %.1e" % (o.get("shape_max", math.nan), o.get("pressure_max", math.nan)))
    root = make("inside_h", "h"); o = Y.run(root, M=M, names=("S0_h_48_1",), hyou="H")[0]; print("inside_h |", o["word_row"], o["problems"])
    o = Y.run(root, M=M, names=("S0_h_48_1",), hyou="other")[0]; print("wrong_hyou |", o["word_row"], o["problems"])
    o = Y.run(tmp, M=M, names=("S0_l_48_1",), hyou="H")[0]; print("absent |", o["word_row"], o["problems"])
    DENY[0] = True; n = len(CALLS)
    try: load(); print("denied | 誤り：門を越えた")
    except SystemExit as e: print("denied |", e, "| 門の呼び出し", len(CALLS) - n)
finally:
    shutil.rmtree(tmp); shutil.rmtree(code)
