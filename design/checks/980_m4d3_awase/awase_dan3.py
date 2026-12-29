"""#980 M4 の段 3（格子 48）の読みの台本 a と b に、同じ作った入力を読ませ、語が割れる場合を数える。
python -I -B awase_dan3.py <一時の場所（無いこと）> <kekka.json の書き先>
a：cf97e0f1 の design/checks/980_yomi_a/yomi_a_dan3.py、b：ae88f26a の design/checks/980_yomi_b/yomi_b_dan3_256.py、表：cda16166。git show で一時の木へ取り出す。
門は一時の木の偽物だけ（本物の open_gate.py は木に置かない）。台本は PATH=/nai・空の HOME で流す。実の走りの物は読まない。
場合の出どころ：A＝tameshi_a_dan3.py の場合、B＝tameshi_b_dan3_256.py の場合（どちらも共通の形に作り直した物）、T＝台本の字を読んで足した場合、S＝線の際。
終わりの符号：0＝数え終えた（割れの有無に依らない）、2＝自分の照らしが外れた（数は使わない）。"""
import os, sys
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
sys.dont_write_bytecode = True
import copy, hashlib, importlib.util, json, math, shutil, subprocess
import numpy as np

VA, VB, VT = "cf97e0f198a7b47d02311325eeb0d8660d4b3f86", "ae88f26ab5ffc0ee52448a3726afe9fdc725baac", "cda161667c80a5208f7cf85c57c653155624541b"
PA, PB, PT = "design/checks/980_yomi_a/yomi_a_dan3.py", "design/checks/980_yomi_b/yomi_b_dan3_256.py", "design/checks/980_LINES_M4_256.md"
HYOU = "5079d2778f08b3798aebed0543a518ef2d6b65ffd4033310509ee12358ad7270"
REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
GROUP = "980-M4abc-256-dan3"
D, E = NAMES = ["MA_l_48_1", "MA_h_48_1"]
N, G, R, NC, E0, V = 48, 0.1, 0.26, 32, 0.002, 0.003      # V：始めの V（= E0 + .001）
TAU = 1.8 / N**2
NAN, INF = float("nan"), float("inf")
FAKE = '''"""偽の門（試し専用）。git も gh も呼ばない"""
import json, os
NISE = True
D = os.path.dirname(os.path.abspath(__file__))
def require_open(table_version, group, repo=None):
    with open(D + "/calls.txt", "a") as f: f.write("FAKE %s %s\\n" % (table_version, group))
    if [table_version, group] not in json.load(open(D + "/allow.json")): raise SystemExit("FAKE-GATE: not permitted " + group)
    return "0" * 40
'''
AREA = LEN = CURVE = None      # main で決める


def sha(f):
    with open(f, "rb") as h:
        return hashlib.sha256(h.read()).hexdigest()


class Run:
    """走り 1 本の作り。d_n = -2 ws - we - drop + gamma mu dA + yoh"""
    def __init__(s, name, M, T, kotei_sha):
        drop = name.split("_")[1]
        s.name, s.M = name, M
        s.head = dict(name=name, hyou=HYOU, ten=256, kn=True, N=N, M=M, T=T, tau=T / M, SGM=G, R=R, rL=.001 if drop == "l" else 1., rH=1. if drop == "l" else .001,
                      muL=.01, muH=.01, start_sha256=hashlib.sha256(CURVE.tobytes()).hexdigest(), sha256={"kotei980.json": kotei_sha})
        z = lambda: [0.] * M
        s.Phi, s.yoh, s.s, s.P, s.ws, s.we, s.drop, s.dA = [.001 / M] * M, z(), z(), z(), z(), z(), z(), z()
        s.mu, s.npts, s.cells = [1 / R] * M, 1000, [[0, 0] for _ in range(M + 1)]
        s.gate = [1, *range(10, M + 1, 10)]
        s.rows_, s.dg_, s.files_, s.absent = [], [], [], False

    def d(s, n):
        return -2 * s.ws[n] - s.we[n] - s.drop[n] + G * s.mu[n] * s.dA[n] + s.yoh[n]

    def E(s):
        Ep, Em = [E0], []
        for n in range(s.M):
            Em.append(Ep[n] + s.d(n) - s.Phi[n] + s.P[n])
            Ep.append(Em[n] + s.s[n])
        return Ep, Em

    def K(s, n):
        Ep, Em = s.E()
        return (abs(Ep[n]) + abs(Em[n]) + G * 2 * LEN + abs(s.P[n]) + s.Phi[n]) * (s.npts + 1600) * 2.**-53 + 2 * abs(s.ws[n]) + abs(s.we[n]) + abs(G * s.mu[n] * s.dA[n])

    def write(s, hon):
        if s.absent:
            return
        d = os.path.join(hon, s.name)
        os.makedirs(d)
        for k in range(s.M + 1):
            sh = complex(*s.cells[k]) / N
            np.savez(f"{d}/s_{k:03d}.npz", c1=CURVE - sh, y1=np.zeros(1), cells=np.array(s.cells[k]))
            if k:
                np.savez(f"{d}/st_{k:03d}.npz", cm=CURVE - sh, ym=np.zeros(1))
        Ep, Em = s.E()
        rec = lambda k: dict(k=k, cells=list(s.cells[k]), u_rho=.3, umax_L=.4, umax_H=.4, area=AREA, e_L=0., sat=0.)
        rows = [dict(head=copy.deepcopy(s.head)), dict(lines=dict(curve=1., solve=1., theta=1., map=1.), CQ=.01), dict(rec=rec(0))]
        for n in range(s.M):
            q = rec(n + 1)
            q.update(E_step=dict(before=Ep[n], after=Em[n], visc=s.Phi[n]), work=s.P[n], dsurf=0., stop=dict(curve=1e-18, solve=1e-18, theta=1e-18, map=1e-18),
                     kn=dict(L0=LEN, L1=LEN, work_s=s.ws[n], work_e=s.we[n], drop=s.drop[n], mu=s.mu[n], dA=s.dA[n], dual_s=1e-18, dual_e=1e-18, n_pts=s.npts, n_curve=800, sg=G))
            rows.append(dict(rec=q))
        rows.append(dict(done=True, secs=1.0, cpu=1.0, peak_GB=.5, E_next=[Ep[-1], 0.]))
        for f in s.rows_:
            rows = f(rows) or rows
        with open(d + "/log", "w") as f:
            f.writelines(json.dumps(q) + "\n" for q in rows)
        with open(d + "/gate.jsonl", "w") as f:
            f.writelines(json.dumps(dict(k=k)) + "\n" for k in s.gate)
        dg = dict(name=s.name, steps=s.M, log_sha256=sha(d + "/log"), gate_sha256=sha(d + "/gate.jsonl"))
        for f in s.dg_:
            f(dg)
        with open(d + "/deguchi.json", "w") as f:
            json.dump(dg, f)
        for f in s.files_:
            f(d)


# ---------------- 場合 ----------------
CASES = []      # (出どころ, 名, {走り: [関数]}, env)


def case(src, name, d=(), e=(), **env):
    f = lambda x: list(x) if isinstance(x, (list, tuple)) else [x]
    CASES.append((src, name, {D: f(d), E: f(e)}, env))


def put(a, i, v):
    def g(q):
        getattr(q, a)[i] = v(q) if callable(v) else v
    return g


def fill(a, v):
    def g(q):
        setattr(q, a, [v(q) if callable(v) else v] * q.M)
    return g


def attr(**k):
    return lambda q: [setattr(q, a, v) for a, v in k.items()] and None


def head(**k):
    return lambda q: q.head.update(k)


def nohead(k):
    return lambda q: q.head.pop(k) and None


def rows(f):
    return lambda q: q.rows_.append(f)


def files(f):
    return lambda q: q.files_.append(f)


def dg(f):
    return lambda q: q.dg_.append(f)


def rec(k, f):
    def g(J):
        f(next(x["rec"] for x in J if x.get("rec", {}).get("k") == k))
    return rows(g)


died = rows(lambda J: J[:4] + [dict(died=2, why="RuntimeError: stop line not reached")])
absent = attr(absent=True)


def rm(n):
    return files(lambda d: os.remove(d + "/" + n))


def resha(d):
    q = json.load(open(d + "/deguchi.json"))
    q.update(log_sha256=sha(d + "/log"), gate_sha256=sha(d + "/gate.jsonl"))
    json.dump(q, open(d + "/deguchi.json", "w"))


def log_bytes(f, again=False):
    def g(d):
        b = open(d + "/log", "rb").read()
        open(d + "/log", "wb").write(f(b))
        if again:
            resha(d)
    return files(g)


def gate_bad(d):
    open(d + "/gate.jsonl", "a").write("x\n")
    resha(d)


f4 = lambda q: 4 / q.M
s4 = lambda k: [put("s", 1, -k * V), put("s", 2, k * V)]
line1 = [put("Phi", 1, 0.), put("s", 1, 1e-9)]
low_phi = fill("Phi", lambda q: V / 100 / q.M)

# A：tameshi_a_dan3.py の場合
case("A", "a_mada", absent, absent)
case("A", "a_uchi")
case("A", "a_sen1", line1)
case("A", "a_sen1a", [put("yoh", 1, lambda q: q.Phi[1] / 2), put("s", 1, lambda q: -q.Phi[1] / 2)])
case("A", "a_sen2_4", [put("Phi", 1, 5e-6), put("s", 1, 5e-6)])
case("A", "a_sen3", [put("Phi", 1, 0.), put("s", 1, -5e-5)])
case("A", "a_sen4", [put("Phi", 1, 0.), put("s", 1, -5e-6), put("Phi", 3, 5e-6), put("s", 3, 5e-6)])
case("A", "a_gyou3", low_phi)
case("A", "a_gyou4", attr(npts=10**10))
case("A", "a_gyou3_to_miti", low_phi, line1)
case("A", "a_ten64", head(ten=64))
case("A", "a_hyou", head(hyou="0" * 64))
case("A", "a_ten_died", [head(ten=64), died])
case("A", "a_kotei_sha", head(sha256={"kotei980.json": "0" * 64}))
case("A", "a_M720", head(M=720))
case("A", "a_N36", head(N=36))
case("A", "a_muL", head(muL=.02))
case("A", "a_ho_tarinai", rows(lambda J: J[:-2] + J[-1:]))
case("A", "a_died", died)
case("A", "a_visc_inf", rec(3, lambda r: r["E_step"].update(visc=INF)))
case("A", "a_u_rho_nan", rec(3, lambda r: r.update(u_rho=NAN)))
case("A", "a_deguchi_nai", (), rm("deguchi.json"))
case("A", "a_hyou_1ji", table="kae")
case("A", "a_kotei_hyou", khyou="0" * 64)
case("A", "a_yurushi_nashi", allow=[])
case("A", "a_yurushi_hoka", allow=[[VT, "980-M4abc-256-dan1"], [VT, "980-M4abc-256-dan2"], [VT, "980-M4abc-dan3"]])
case("A", "a_yomanai", other=True)

# B：tameshi_b_dan3_256.py の場合
case("B", "zenbu", other=True)
case("B", "sen1", (), [put("s", 1, 5e-4 * V), put("Phi", 1, 0.)])
case("B", "sen1a", [put("yoh", 1, 5e-4 * V), put("Phi", 1, 1e-3 * V)])
case("B", "sen2", [fill("ws", lambda q: -1.18e-5 * f4(q) * V), fill("s", lambda q: 2.375e-4 * f4(q) * V)])
case("B", "sen3", (), put("drop", 2, .02 * V))
case("B", "sen4", s4(1.5e-3))
case("B", "gyou3_phi", [low_phi, put("s", 1, .11 * V)])
case("B", "gyou3_E", (), [fill("Phi", lambda q: .4 * V / q.M), fill("P", lambda q: .39 * V / q.M)])
case("B", "gyou4", (), fill("we", 6e-5 * V))
case("B", "kikime_2V", [put("s", 1, 2e-3 * V), put("yoh", 2, -2e-3 * V)])
case("B", "kikime_1a", (), put("yoh", 1, lambda q: q.Phi[1] / 2))
case("B", "kikime_K2", put("s", 1, lambda q: q.K(1) / 2))
case("B", "sen1_uchi", (), [put("Phi", 1, 0.), put("s", 1, lambda q: q.K(1) / 2)])
case("B", "sen1a_uchi", put("yoh", 1, lambda q: q.K(1) / 2))
case("B", "sen2_uchi", [fill("ws", lambda q: -1.18e-5 * f4(q) * V), fill("s", lambda q: 2.2e-4 * f4(q) * V)])
case("B", "sen3_uchi", (), put("drop", 2, .0099 * V))
case("B", "sen4_uchi", s4(.99e-3))
case("B", "gyou4_uchi", (), fill("we", lambda q: 2.4e-5 * f4(q) * V))
case("B", "tsuzuki", rows(lambda J: J.insert(5, dict(paused=2))), rows(lambda J: J.insert(5, dict(resumed=2))))
case("B", "nan_hoka", (), rec(0, lambda r: r.update(e_L=NAN, sat=INF)))
case("B", "hajime_chigau", head(start_sha256="0" * 64))
case("B", "cells", lambda q: q.cells.__setitem__(slice(3, None), [[3, 0] for _ in q.cells[3:]]))
case("B", "ho_kake", (), rows(lambda J: [x for x in J if x.get("rec", {}).get("k") != 2]))
case("B", "ho_tarinai", rows(lambda J: J[:-2] + J[-1:]))
case("B", "ran_kake", (), rec(3, lambda r: r["kn"].pop("dual_s")))
case("B", "nan_M", rec(1, lambda r: r["kn"].update(work_s=NAN)))
case("B", "owari_nai", (), rows(lambda J: J[:-1]))
case("B", "E_next_nai", rows(lambda J: J[-1].pop("E_next") and None))
case("B", "s_nai", rm("s_002.npz"))
case("B", "st_nai", (), rm("st_003.npz"))
case("B", "mon_nai", (), rm("gate.jsonl"))
case("B", "log_kae", (), log_bytes(lambda b: b.replace(b'"secs": 1.0', b'"secs": 2.0')))
case("B", "hosuu_36", (), lambda q: q.head.update(M=4, tau=q.head["T"] / 4))
case("B", "koushi_36", head(N=36))
case("B", "nensei_A100", head(muL=1e-4))
case("B", "kotei_sha", (), head(sha256={"kotei980.json": "0" * 64}))
case("B", "namae", head(name="MA_l_36_1"))
case("B", "area", rec(2, lambda r: r.update(area=r["area"] * (1 + 2e-9))))
case("B", "tomatta", died)
case("B", "zenchou_katahou", (), (), full=[E])      # E だけ 1280 歩、D は 7 歩。数の紙は T=1
case("B", "nai_ryouhou", absent, absent)
case("B", "nai_katahou", (), absent)
case("B", "kake_to_FAIL", s4(1.5e-3), rows(lambda J: J[:-1]))
case("B", "ten_64", head(ten=64))
case("B", "ten_nai", (), nohead("ten"))
case("B", "ten_ji", (), head(ten="256"))
case("B", "ten_died", [head(ten=64), died])
case("B", "hyou_mae", (), head(hyou="2" * 64))
case("B", "hyou_nai", nohead("hyou"))
case("B", "hyou_died", (), [head(hyou="2" * 64), died])
case("B", "ten_hyou_died", [head(ten=64, hyou="2" * 64), died])
case("B", "ten_to_FAIL", head(ten=64), s4(1.5e-3))
case("B", "ten_to_died", head(ten=64), died)

# T：台本の字を読んで足した場合
case("T", "zenchou", full=NAMES)
case("T", "zenchou_sen4", s4(1.5e-3), full=NAMES)
case("T", "head_2", rows(lambda J: J[:1] + J))
case("T", "done_2", rows(lambda J: J[:3] + J[-1:] + J[3:]))
case("T", "lines_nai", rows(lambda J: J[:1] + J[2:]))
case("T", "log_yomenai_gyou", log_bytes(lambda b: b + b"x\n", True))
case("T", "log_bytes", log_bytes(lambda b: b + b"\xff\n", True))
case("T", "log_kire", log_bytes(lambda b: b[:-9]))
case("T", "gate_ho_kake", attr(gate=[2]))
case("T", "gate_yomenai", files(gate_bad))
case("T", "deguchi_sha_ran_nai", dg(lambda q: q.pop("log_sha256")))
case("T", "deguchi_name", dg(lambda q: q.update(name="MA_l_36_1")))
case("T", "deguchi_steps", dg(lambda q: q.update(steps=6)))
case("T", "T_dake", head(T=1.))
case("T", "T_nai", nohead("T"))
case("T", "tau", lambda q: q.head.update(tau=q.head["tau"] * 1.01))
case("T", "M_shousuu", lambda q: q.head.update(M=float(q.M)))
case("T", "ten_shousuu", head(ten=256.))
case("T", "rL", head(rL=.002))
case("T", "kotei_sha_nai", nohead("sha256"))
case("T", "kotei_T_1", kT=1.)
case("T", "s_nan", files(lambda d: np.savez(d + "/s_002.npz", c1=np.full(NC, NAN + 0j), y1=np.zeros(1), cells=np.zeros(2, int))))
case("T", "s_kowareta", files(lambda d: open(d + "/s_002.npz", "wb").write(b"x")))
case("T", "cells_chigau", rec(3, lambda r: r.update(cells=[1, 0])))
case("T", "area0_fu", rec(0, lambda r: r.update(area=-r["area"])))
case("T", "dsurf_nan", rec(2, lambda r: r.update(dsurf=NAN)))
case("T", "dsurf_zure", rec(2, lambda r: r.update(dsurf=1e-3 * V)))
case("T", "sg_1ulp", rec(2, lambda r: r["kn"].update(sg=math.nextafter(G, 1.))))
case("T", "E_next_nan", rows(lambda J: J[-1].update(E_next=[NAN, 0.])))
case("T", "L0_inf", rec(2, lambda r: r["kn"].update(L0=INF)))
case("T", "umax_inf", rec(4, lambda r: r.update(umax_L=INF)))
case("T", "area_uchi", rec(2, lambda r: r.update(area=r["area"] * (1 + 5e-10))))
case("T", "died_hajime", (), rows(lambda J: J[:3] + [dict(died=1, why="LinAlgError: x")]))
case("T", "rec_nashi_died", rows(lambda J: J[:1] + [dict(died=0, why="x")]))
case("T", "P_fugou", [put("P", 0, .02 * V), put("P", 1, -.04 * V), put("P", 2, .06 * V)])

# S：線の際（丸めで割れ得る）
case("S", "sakai_sen4", [put("s", 1, -(E0 + .001) / 1000), put("s", 2, (E0 + .001) / 1000)])
case("S", "sakai_sen1a", put("yoh", 1, lambda q: q.K(1)))
case("S", "sakai_sen1", [put("Phi", 1, 0.), put("s", 1, lambda q: q.K(1))])


# ---------------- 流して比べる ----------------
def yomu(script, hon, kotei, table, out):
    for f in (out, out + ".shousai.json", out + ".tmp"):
        if os.path.exists(f):
            os.remove(f)
    env = dict(PATH="/nai", HOME=os.path.dirname(out), OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1", NUMEXPR_NUM_THREADS="1")
    try:
        p = subprocess.run([sys.executable, "-I", "-B", script, hon, kotei, table, out], capture_output=True, text=True, env=env, timeout=120)
    except subprocess.TimeoutExpired:
        return dict(go="止め（時間切れ）", cls="止め", row=None, runs={}, err="")
    if p.returncode or not os.path.exists(out):
        last = (p.stderr.strip().splitlines() or ["?"])[-1]
        why = last.split(":")[0].split(".")[-1] if "Traceback" in p.stderr else "自分で止めた"
        return dict(go=f"止め（{why}）", cls="止め", row=None, runs={}, err=p.stderr)
    o = json.load(open(out))
    s = o["sheets"]["MA48"]
    if s["word"]:
        cls, go = s["word"], f"{s['word']}（行 {s['row']}）"
    else:
        cls = go = "語はまだ出ない" if s["note"].startswith("語はまだ出ない") else "語を出さない"
    return dict(go=go, cls=cls, row=s["row"], runs=o["runs"], err=p.stderr)


def naka(a, b):
    """走りごとの欄の差の名"""
    o = []
    for n in sorted(set(a["runs"]) | set(b["runs"])):
        x, y = a["runs"].get(n), b["runs"].get(n)
        if x is None or y is None:
            continue
        o += [f"{n}.{k}" for k in ("complete", "hyou_ok") if x[k] != y[k]]
        for k, v in x["lines"].items():
            w = y["lines"][k]
            if v["pass"] != w["pass"]:
                o.append(f"{n}.線{k}")
            elif v["worst"] is not None and abs(v["worst"] - w["worst"]) > 1e-15:
                o.append(f"{n}.線{k}の値")
    return o


def main(tmp, kekka):
    global AREA, LEN, CURVE
    tmp = os.path.abspath(tmp)
    os.makedirs(tmp)      # 在れば止まる
    tree = tmp + "/tree"
    ops = tree + "/tools/ops"
    os.makedirs(ops)
    for ver, path in ((VA, PA), (VB, PB), (VT, PT)):
        dst = f"{tree}/{path}"
        os.makedirs(os.path.dirname(dst), exist_ok=True)
        b = subprocess.run(["git", "-C", REPO, "show", f"{ver}:{path}"], capture_output=True, check=True).stdout
        open(dst, "wb").write(b)
    sa, sb, table = f"{tree}/{PA}", f"{tree}/{PB}", f"{tree}/{PT}"
    if sha(table) != HYOU:
        raise SystemExit("固定の表の SHA-256 が違う")
    open(ops + "/open_gate.py", "w").write(FAKE)
    allow = lambda g: json.dump(g, open(ops + "/allow.json", "w"))
    # ---- 偽の門が使われる事を、先に確かめる（走りの置き場は無い）
    allow([])
    for i, sc in enumerate((sa, sb)):
        r = yomu(sc, tmp + "/nai", tmp + "/nai.json", table, tmp + "/o.json")
        calls = open(ops + "/calls.txt").read().splitlines() if os.path.exists(ops + "/calls.txt") else []
        ok = r["cls"] == "止め" and calls == [f"FAKE {VT} {GROUP}"] * (i + 1) and ("FAKE-GATE" in r["err"] or "許しが無い" in r["err"])
        if not ok:
            raise SystemExit(f"偽の門が使われていない（台本 {'ab'[i]}）：流さない")
    print("偽の門：a・b とも使われた")
    # ---- area は b の menseki の値を記録に書く
    spec = importlib.util.spec_from_file_location("yomi_b_menseki", sb)
    Y = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(Y)
    CURVE = np.exp(2j * np.pi * np.arange(NC) / NC) * R + .5 + .5j
    AREA = Y.menseki(CURVE)
    LEN = 2 * math.sqrt(math.pi * AREA) + .01

    def one(src, name, mods, env):
        base = f"{tmp}/{name}"
        hon = base + "/hon"
        os.makedirs(hon)
        full = env.get("full", [])
        T = 1. if full else 7 * TAU
        kT = env.get("kT", T)
        kotei, tb = base + "/kotei980.json", table
        v = lambda x: {"v": x}
        drop = dict(gamma=v(G), rho_omoi=v(1.), mu=v(.01))
        far = dict(mu_omoi=v(.01), mu_karui=v(1e-4))
        json.dump(dict(M=dict(l=drop, h=drop, l100=far, h100=far, R=v(R), T=v(kT)), kyotsu=dict(mitsudohi=v(1000.), tau_h2=v(1.8)),
                       hyou=dict(M4=v(env.get("khyou", HYOU)))), open(kotei, "w"))
        if env.get("table"):
            tb = base + "/hyou2.md"
            open(tb, "wb").write(open(table, "rb").read() + b"\n")
        ks = sha(kotei)
        for n in NAMES:
            M = 1280 if n in full else 7
            q = Run(n, M, T, ks)
            for f in mods[n]:
                f(q)
            q.write(hon)
        if env.get("other"):      # 読んではいけない走り。開けば読めない字
            for n in ("MA_l_24_1", "MA_l_36_1", "MC_h_36_1", "S2_l_48_1"):
                os.makedirs(f"{hon}/{n}")
                open(f"{hon}/{n}/log", "w").write("yomenai\n")
        allow(env.get("allow", [[VT, GROUP]]))
        a = yomu(sa, hon, kotei, tb, base + "/a.json")
        b = yomu(sb, hon, kotei, tb, base + "/b.json")
        shutil.rmtree(base)
        return a, b

    # ---- 自分の照らし：崩し無しは一致し、1 本を壊すと両方の語が変わり、比べは割れを見つける
    a0, b0 = one("x", "self0", {D: [], E: []}, {})
    a1, b1 = one("x", "self1", {D: [], E: line1}, {})
    checks = {"崩し無しは両方「語はまだ出ない」": a0["cls"] == b0["cls"] == "語はまだ出ない",
              "崩し無しは走りの欄も一致": bool(a0["runs"]) and not naka(a0, b0) and all(q["complete"] for q in a0["runs"].values()),
              "1 本を壊すと両方が未達": a1["cls"] == b1["cls"] == "未達",
              "違う出力どうしは割れと出る": a0["cls"] != b1["cls"] and bool(naka(a0, b1))}
    for k, t in checks.items():
        print(("照らし OK " if t else "照らし NG ") + k)
    if not all(checks.values()):
        print(f"a={a0['go']}/{a1['go']} b={b0['go']}/{b1['go']}")
        print(a0["err"][-600:], b0["err"][-600:])
        shutil.rmtree(tmp)
        return 2
    assert len({c[1] for c in CASES}) == len(CASES), "場合の名が重なる"
    out, broken = [], []
    for src, name, mods, env in CASES:
        try:
            a, b = one(src, name, mods, env)
        except Exception as e:      # 作れない・読ませられない場合は数に入れない
            broken.append(f"{name}（{type(e).__name__}）")
            shutil.rmtree(f"{tmp}/{name}", ignore_errors=True)
            continue
        ware = a["cls"] != b["cls"]
        iriguchi = ware and "止め" in (a["cls"], b["cls"])
        gyou = not ware and a["row"] != b["row"]
        d = naka(a, b)
        out.append(dict(src=src, name=name, a=a["go"], b=b["go"], ware=ware, iriguchi=iriguchi, gyou_dake=gyou, naka=d))
        tag = "割れ  " if ware else "行の差" if gyou else "一致  "
        print(f"{tag} [{src}] {name}  a={a['go']}  b={b['go']}" + (f"  中の差 {len(d)}：{' '.join(d[:4])}" if d else ""), flush=True)
    w = [q for q in out if q["ware"]]
    bysrc = lambda L: "・".join(f"{s} {sum(q['src'] == s for q in L)}" for s in "ABTS")
    summary = [f"数えた場合 {len(out)}（{bysrc(out)}）",
               f"語の割れ {len(w)}（{bysrc(w)}）、うち入口の違い {sum(q['iriguchi'] for q in w)}",
               f"行だけの差 {sum(q['gyou_dake'] for q in out)}",
               f"語は同じで走りの欄だけの差 {sum(bool(q['naka']) and not q['ware'] and not q['gyou_dake'] for q in out)}",
               f"数に入れない場合 {len(broken)}：{'、'.join(broken) or '無し'}"]
    print("\n".join(summary))
    print("割れた場合：" + "、".join(q["name"] for q in w))
    with open(kekka, "w", encoding="utf-8") as f:
        json.dump(dict(inputs=dict(a=VA, b=VB, table=VT, awase_sha256=sha(os.path.abspath(__file__))), summary=summary, broken=broken, cases=out), f, ensure_ascii=False, indent=1)
    shutil.rmtree(tmp)
    return 0


if __name__ == "__main__":
    if len(sys.argv) != 3:
        raise SystemExit("使い方：awase_dan3.py <一時の場所（無いこと）> <kekka.json の書き先>")
    sys.exit(main(*sys.argv[1:]))
