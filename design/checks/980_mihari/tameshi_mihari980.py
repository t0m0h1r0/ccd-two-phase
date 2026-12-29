"""mihari980.py の試し。作った記録だけを使う（git も本物の走りも読まない：版の読み口は偽物に差し替える）。
python tameshi_mihari980.py 空の置き場
終わりに「N rows, M bad」。符号は M が 0 なら 0。"""
import sys, os, io, json, math, shutil, hashlib, contextlib
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import mihari980 as M

INF, NAN = math.inf, math.nan
DAI = "design/checks/980_dai/"
VER = "a"*40
HID = {n: hashlib.sha256(("hidden " + n).encode()).hexdigest() for n in ("r3r_d.py", "r3t.py", "r2move.py", "r3o2.py")}
PATHS = [DAI + f for f in ("run980.py", "kotei980.json", "kotei_wb980.json", "start145.py", "kotei980.py", "mondai980.py", "nami980.py", "nami_omoi980.py", "wb980.py", "kn980.py")] + [
    "crest/step/setups/stop_tau_h4/stop.py"] + ["crest/step/" + f for f in ("fastA.py", "fastpy.py", "theta.py", "r2space.py", "r3g.py", "r3t.py", "r3r_d.py", "r3o2.py", "r2move.py")]
DOC = dict(Wh="design/checks/980_LINES_Wh_256.md", B="design/checks/980_LINES_B_256.md", G7="design/checks/980_LINES_G7_256.md", SM="design/checks/980_LINES.md", W="design/checks/980_LINES_W_light_256.md")


def sha(b):
    return hashlib.sha256(b).hexdigest()


HY = {k: sha(("doc " + p).encode()) for k, p in DOC.items()}


def fake_blob(ver, path):
    assert os.path.basename(path) not in HID, "the hidden files must not be read"
    if path in DOC.values():
        return ("doc " + path).encode()
    if path == DAI + "kotei980.json":
        return json.dumps(dict(hyou={k: dict(v=HY[k]) for k in ("G7", "SM", "W")})).encode()
    if path == DAI + "kotei_wb980.json":
        return json.dumps(dict(hyou={k: dict(v=HY[k]) for k in ("Wh", "B")})).encode()
    return ("file " + path).encode()


TREE = M.tree      # 本物の読み口（命令の引数を見る行に使う）
M.blob, M.tree = fake_blob, lambda ver: PATHS

# 走りごとの設定は、見張りの式を使わず、ここに手で書く
W60 = dict(name="W_h_48_1_60", kind="W", drop="h", pos="1", N=48, Nc=32, M=60, T=.375, ten=256, rL=1., rH=.001, muL=.01, muH=.01, U=[0., 0.], force=True, hy="Wh", centre=[.5, .5])
S0 = dict(name="S0_h_24_1", kind="S0", drop="h", pos="1", N=24, Nc=16, M=320, T=1., ten=64, rL=1., rH=.001, muL=.01, muH=.01, U=[0., 0.], force=False, hy="SM", centre=[.5, .5])
BL = dict(name="B_l_48_1", kind="B", drop="l", pos="1", N=48, Nc=32, M=480, T=.375, ten=256, rL=.001, rH=1., muL=.01, muH=.01, U=[1.2, .6], force=True, hy="B", centre=[.5, .5])
BH = dict(BL, name="B_h_48_1", drop="h", rL=1., rH=.001)
WL24 = dict(W60, name="W_l_24_1", drop="l", N=24, Nc=16, M=120, rL=.001, rH=1., hy="W")
WL36 = dict(WL24, name="W_l_36_1", N=36, Nc=24, M=270)
S48 = dict(S0, name="S0_h_48_1", N=48, Nc=32, M=1280)
P24 = dict(name="P0_l_24_1", kind="P0", drop="l", pos="1", N=24, Nc=16, M=320, T=1., ten=256, rL=.001, rH=1., muL=.01, muH=.01, U=[1.2, .6], force=False, hy="G7", centre=[.5, .5])
P36 = dict(P24, name="P0_l_36_1", N=36, Nc=24, M=720)
P36H = dict(P36, name="P0_h_36_1", drop="h", rL=1000., rH=1.)
WH12 = [dict(W60, name=f"W_h_48_{p}{q}", pos=p, M=m, centre=c) for p, c in (("1", [.5, .5]), ("2", [.5 + .31/48, .5 + .17/48]), ("3", [.5 + .5/48, .5 + .23/48]))
        for q, m in (("_60", 60), ("_120", 120), ("_240", 240), ("", 480))]

C1 = lambda s, dx=0.: np.full(s["Nc"], .5 + dx + .5j, complex)


def head_of(s):
    wave = s["kind"] in ("W", "B")
    wb = s["kind"] == "B" or (s["kind"] == "W" and s["drop"] == "h")
    sh = {os.path.basename(p): sha(fake_blob(VER, p)) for p in PATHS if os.path.basename(p) not in HID and os.path.basename(p) not in ("kotei_wb980.json", "wb980.py", "nami_omoi980.py")}
    sh.update(HID)
    notes = dict(wb980={f: sha(fake_blob(VER, DAI + f)) for f in ("wb980.py", "nami_omoi980.py", "kotei_wb980.json")}) if wb else {}
    return dict(name=s["name"], kind=s["kind"], drop=s["drop"], pos=s["pos"], kazu=None, hyou=HY[s["hy"]], notes=notes, ten=s["ten"], kn=True, U=s["U"], N=s["N"], Nc=s["Nc"], M=s["M"],
                r=s["rH"]/s["rL"], rL=s["rL"], rH=s["rH"], muL=s["muL"], muH=s["muH"], theta=.08, NTH=s["ten"]*s["Nc"], WT="mass", WL=s["rL"]/(s["rL"] + s["rH"]), SGM=.1, R=.26, center=s["centre"],
                T=s["T"], tau=s["T"]/s["M"], force=s["force"], load=wave, CQ=.01, DEEP=0, start_sha256=sha(C1(s).tobytes()), sha256=sh)


def lines_of_(s):
    u = s["T"]/s["M"]/s["N"]**4
    return dict(lines=dict(curve=min(1e-13*.26, .01*u), solve=.01*u, theta=.01*u/(math.sqrt(2*math.pi*.26)*2), map=min(8.9e-16, .01*u)), CQ=.01)


def rec_of(s, k, big=1.):
    a = dict(k=k, E=.5*big, area=.2*big, mass_L=.2*big, mass_H=.8, u_rho=1.*big, umax_L=1.*big, umax_H=1., dumax_L=1e-3*big, dumax_H=1e-3, kin_U=0., surf_U=1e-12, n_own=100)
    wave = s["kind"] in ("W", "B")
    if wave:
        a.update(dG=1e-9*big, dw_L=.01*big, dw_H=.02*big)
    if not k:
        return a
    kn = {x: 1e-15*big for x in M.KN}
    kn.update(ndof=[900, 900], n_pts=1000, n_curve=50)
    if s["U"] != [0., 0.] and not s["force"]:
        kn.update({x: 1e-7*big for x in M.KN_U}, U=s["U"])
    a.update(cells=[0, 0], stop=dict(curve=1e-16, solve=1e-15*big, theta=1e-12, map=2e-16, curve_it=[1e-16, 1e-17], theta_it=[[1e-12]]), kn=kn, E_step=dict(before=.5, after=.5, visc=9e-8),
             work=0., dsurf=-1e-8, q_mid=1e-15, q_end=1e-16, resid=1e-16, bad_w=0., step_secs=5., step_cpu=5., smin_all=[.1, .2], W_kappa=.1, rss_GB=1., secs=10.)
    return a


END = dict(secs=1., cpu=2., peak_GB=1., E_next=[0., 0.])


class Run:
    """作った 1 本。行は字の並びにして持つ"""
    def __init__(r, s, root, big=1.):
        r.s, r.d = s, f"{root}/{s['name']}"
        os.makedirs(r.d)
        r.L = [json.dumps(dict(head=head_of(s))), json.dumps(lines_of_(s))] + [json.dumps(dict(rec=rec_of(s, k, big))) for k in range(s["M"] + 1)] + [json.dumps(dict(done=True, **END))]
        r.write()
        for k in range(s["M"] + 1):
            r.state(k)
        for k in range(1, s["M"] + 1):
            np.savez(f"{r.d}/st_{k:03d}.npz", cm=C1(s), ym=np.zeros(900), t=0.)
        r.gate([1, *range(10, s["M"] + 1, 10)])

    def write(r, end="\n"):
        open(r.d + "/log", "w").write("\n".join(r.L) + end)

    def state(r, k, dx=0., cells=(0, 0), y=None, c1=None):
        np.savez(f"{r.d}/s_{k:03d}.npz", c1=C1(r.s, dx) if c1 is None else c1, y1=np.zeros(900) if y is None else y, cells=np.array(cells, int))

    def gate(r, ks, x=1.):
        row = lambda k: dict(k=k, grad=x, grad_y0=1., q=1., m=1., eta=1., kappa=[1., 1.], s=1., st=1., area=1., gap=[1., 1.], gapmax=[1., 1.], omega=[1., 1.], qend=1., W_kappa=1., ratio=[1., 1.])
        open(r.d + "/gate.jsonl", "w").writelines(json.dumps(row(k)) + "\n" for k in ks)

    def i(r, k):
        """歩 k の行の番号"""
        return next(i for i, l in enumerate(r.L) if l.startswith('{"rec": {"k": %d,' % k))

    def edit(r, k, f):
        i = r.i(k)
        q = json.loads(r.L[i])
        f(q["rec"])
        r.L[i] = json.dumps(q)

    def head(r, f, i=0):
        q = json.loads(r.L[i])
        f(q["head"])
        r.L[i] = json.dumps(q)


ROWS, BAD = [0], []


def row(name, ok, more=""):
    ROWS[0] += 1
    ok or BAD.append(name)
    print("ok " if ok else "BAD", ROWS[0], name, "" if ok else more, flush=True)


def main(T):
    assert not os.path.exists(T) or not os.listdir(T), "空の置き場が要る"
    os.makedirs(T, exist_ok=True)
    ban = M.Ban(VER, HID)
    base = {s["name"]: Run(s, T + "/base") for s in (W60, P24, S0)}
    n = [0]

    def copy(s):
        n[0] += 1
        d = f"{T}/c{n[0]}/{s['name']}"
        shutil.copytree(base[s["name"]].d, d)
        r = object.__new__(Run)
        r.s, r.d, r.L = s, d, list(base[s["name"]].L)
        return r

    def case(title, s, f, want, end="\n", b=None):
        """want：空なら「きれい」。そうでなければ、その番号が入っている事"""
        r = copy(s)
        if f:
            f(r)
        if os.path.exists(r.d + "/log"):
            r.write(end)
        got = M.miru(r.d, s["name"], b or ban)
        row(title, got == set() if not want else want <= got, f"got {sorted(got)}")
        shutil.rmtree(os.path.dirname(r.d))

    # ---- きれい
    for s in (W60, P24, S0):
        case(f"きれい {s['name']}", s, None, set())
    case("きれい：線の外の値（大きい数）", W60, lambda r: r.__setattr__("L", r.L[:2] + [json.dumps(dict(rec=rec_of(W60, k, 1e6))) for k in range(61)] + r.L[-1:]), set())
    case("きれい：流れ 0 の相の比が毎歩 +Infinity（W）", W60, lambda r: [r.edit(k, lambda a: a.update({q: INF for q in M.RATIO})) for k in range(61)], set())
    case("きれい：同じ頭と lines が 2 本", W60, lambda r: r.L.__setitem__(slice(0, 0), r.L[:2]), set())
    case("きれい：途中で続けた（paused・resumed）", W60, lambda r: r.L.__setitem__(slice(r.i(31), r.i(31)), [json.dumps(dict(paused=30, **END)), json.dumps(dict(resumed=30))]), set())

    def move(r):
        r.state(5, dx=3/24)
        for k in range(6, 321):
            r.state(k, cells=(3, 0))
            r.edit(k, lambda a: a.update(cells=[3, 0]))

    case("きれい：cells が式どおりに動く", P24, move, set())
    case("cells が式と違う（動くはずが動かない）", P24, lambda r: r.state(5, dx=8/24), {3})
    # ---- 項 1
    two = lambda r: r.L.__setitem__(slice(0, 0), r.L[:2])
    case("G7 の段 1 は、同じ頭 2 本でもきれいでない", P24, two, {1})
    case("頭 2 本が違う", W60, lambda r: (two(r), r.head(lambda h: h.update(CQ=.02), 2)), {1})
    case("頭 2 本の間に歩", W60, lambda r: r.L.__setitem__(slice(r.i(1), r.i(1)), r.L[:2]), {1})
    case("頭 3 本", W60, lambda r: (two(r), two(r)), {1})
    case("頭が無い", W60, lambda r: r.L.pop(0), {1})
    for key, v in (("ten", 64), ("hyou", "0"*64), ("M", 61), ("kazu", {}), ("kn", False), ("muL", .02), ("start_sha256", "0"*64), ("notes", {})):
        case(f"頭の {key} が違う", W60, lambda r, key=key, v=v: r.head(lambda h: h.update({key: v})), {1})
    case("頭に知らない欄", W60, lambda r: r.head(lambda h: h.update(zzz=1)), {1})
    case("台本の SHA-256 が違う", W60, lambda r: r.head(lambda h: h["sha256"].update({"run980.py": "0"*64})), {1})
    for f in sorted(M.SHA_NAMES):
        case(f"頭の sha256 に {f} が無い", W60, lambda r, f=f: r.head(lambda h: h["sha256"].pop(f)), {1})
    case("頭の sha256 に余りの名", W60, lambda r: r.head(lambda h: h["sha256"].update({"r2step.py": sha(fake_blob(VER, "crest/step/r2step.py"))})), {1})
    case("読まない 4 つの SHA-256 が引数と違う", W60, None, {1}, b=M.Ban(VER, dict(HID, **{"r3t.py": "0"*64})))
    case("読まない 4 つの SHA-256 が引数に無い", W60, None, {1}, b=M.Ban(VER, {}))
    case("始めの状態が頭と違う", W60, lambda r: r.state(0, dx=1e-9), {1})
    # ---- 項 2
    case("歩の欠け", W60, lambda r: r.L.pop(r.i(30)), {2})
    case("歩の重なり", W60, lambda r: r.L.insert(r.i(30), r.L[r.i(30)]), {2})
    case("歩 0 が無い", W60, lambda r: r.L.pop(r.i(0)), {2})
    case("終わりまで無い", W60, lambda r: r.L.pop(r.i(60)), {2})
    case("壊れた行", W60, lambda r: r.L.__setitem__(r.i(30), r.L[r.i(30)][:-9]), {2})
    case("空の行", W60, lambda r: r.L.insert(5, ""), {2})
    case("終わりに改行が無い", W60, None, {2}, end="")
    case("died", W60, lambda r: r.L.__setitem__(-1, json.dumps(dict(died=60, why="x"))), {2})
    case("died の後に done", W60, lambda r: r.L.insert(-1, json.dumps(dict(died=60, why="x"))), {2})
    case("done が無い", W60, lambda r: r.L.pop(), {2})
    case("知らない型の行", W60, lambda r: r.L.insert(-1, json.dumps(dict(zzz=1))), {2})
    case("同じ鍵が 2 つ", W60, lambda r: r.L.__setitem__(r.i(3), r.L[r.i(3)][:-2] + ', "E": 1.0}}'), {2})
    # ---- 項 3
    for title, v in (("NaN", NAN), ("Infinity", INF), ("-Infinity", -INF), ("null", None)):
        case(f"欄に {title}", W60, lambda r, v=v: r.edit(30, lambda a: a.update(E=v)), {3})
    # 欄の組の照らしに隠れないように、欄は全部の歩に足してから、歩 30 だけを崩す
    def every(key, value, bad, f=lambda a: a):
        def g(r):
            for k in range(1, r.s["M"] + 1):
                r.edit(k, lambda a: f(a).update({key: value}))
            r.edit(30, lambda a: f(a).update({key: bad}))
        return g

    case("きれい：知らない欄が毎歩在る", W60, every("zzz", 1., 1.), set())
    case("知らない欄に NaN", W60, every("zzz", [1.], [NAN]), {3})
    case("sat の NaN は許さない", W60, every("sat", .1, NAN), {3})
    for key in sorted(M.RATIO):
        for title, v in (("NaN", NAN), ("Infinity", INF), ("-Infinity", -INF), ("有限", .5)):
            case(f"きれい：W の比の欄 {key} が {title}", W60, every(key, .1, v), set())
    case("比の欄の null は許さない", W60, every("e_L", .1, None), {3})
    for title, v in (("NaN", NAN), ("Infinity", INF), ("-Infinity", -INF)):
        case(f"W の st_K の {title} は許さない", W60, every("st_K", .1, v), {3})
    case("P の比の欄の +Infinity", P24, every("e_L", .1, INF), {3})
    case("P の st_K の NaN", P24, every("st_K", .1, NAN), {3})
    case("P の sat の NaN", P24, every("sat", .1, NAN), {3})
    for key in ("sat", "e_L", "e_H", "st_L", "st_H", "st11_L", "st11_H"):
        for title, v in (("NaN", NAN), ("Infinity", INF), ("-Infinity", -INF)):
            case(f"きれい：S0 の {key} が {title}", S0, every(key, .1, v), set())
    for key in ("st_K",):
        case(f"S0 の {key} の +Infinity は許さない", S0, every(key, .1, INF), {3})
    for title, f in (("E", lambda a: a.update(E=NAN)), ("area", lambda a: a.update(area=INF)), ("mass_L", lambda a: a.update(mass_L=NAN)), ("mass_H", lambda a: a.update(mass_H=-INF)),
                     ("dual_s", lambda a: a["kn"].update(dual_s=NAN)), ("dual_e", lambda a: a["kn"].update(dual_e=INF)), ("stop.theta", lambda a: a["stop"].update(theta=NAN)), ("stop.map", lambda a: a["stop"].update(map=INF)), ("E_step.visc", lambda a: a["E_step"].update(visc=NAN))):
        case(f"S0 の {title} は有限が要る", S0, lambda r, f=f: r.edit(30, f), {3})
    # 種類ごとの許し（記録 1 行だけを見る）
    for s, key, want in ((BL, "sat", False), (BL, "e_L", False), (BL, "st_K", False), (WL24, "e_L", True), (WL24, "st_K", False), (WL24, "sat", False), (S48, "sat", True), (S48, "st11_L", True), (S48, "st_K", False)):
        row(f"{s['name']} の {key} の NaN は" + ("許す" if want else "許さない"), M.rec_ok(rec_of(s, 30), M.spec(s["name"])) and M.rec_ok(dict(rec_of(s, 30), **{key: NAN}), M.spec(s["name"])) is want)

    def drop_at_30(add, pop):
        def g(r):
            for k in range(1, r.s["M"] + 1):
                r.edit(k, add)
            r.edit(30, pop)
        return g

    case("途中の歩で知らない欄が消える", W60, drop_at_30(lambda a: a.update(zzz=1.), lambda a: a.pop("zzz")), {3})
    case("途中の歩で知らない入れ子の鍵が消える", W60, drop_at_30(lambda a: a.update(theta={"L": 1, "H": 1}), lambda a: a["theta"].pop("H")), {3})
    case("歩 0 の欄が歩 1 に無い", W60, lambda r: r.edit(0, lambda a: a.update(zzz=1.)), {3})
    for title, f in (("step_secs", lambda a: a.pop("step_secs")), ("stop.curve_it", lambda a: a["stop"].pop("curve_it")), ("stop.theta_it", lambda a: a["stop"].pop("theta_it"))):
        case(f"欄 {title} が全部の歩で無い", W60, lambda r, f=f: [r.edit(k, f) for k in range(1, 61)], {3})
    case("bad_w が 0 でない", W60, lambda r: r.edit(30, lambda a: a.update(bad_w=1e-20)), {3})
    case("cells が式と違う（W）", W60, lambda r: r.edit(30, lambda a: a.update(cells=[1, 0])), {3})
    case("lines が式と違う", W60, lambda r: r.L.__setitem__(1, r.L[1].replace('"CQ": 0.01', '"CQ": 0.02')), {3})
    case("lines の数が違う", W60, lambda r: r.L.__setitem__(1, json.dumps(dict(lines=dict(json.loads(r.L[1])["lines"], solve=1.), CQ=.01))), {3})
    for title, f in (("E", lambda a: a.pop("E")), ("dG", lambda a: a.pop("dG")), ("kn.dual_s", lambda a: a["kn"].pop("dual_s")), ("stop.theta", lambda a: a["stop"].pop("theta")), ("E_step.visc", lambda a: a["E_step"].pop("visc")), ("kn", lambda a: a.pop("kn"))):
        case(f"欄 {title} が無い", W60, lambda r, f=f: r.edit(30, f), {3})
    case("kn に知らない欄", W60, lambda r: r.edit(30, lambda a: a["kn"].update(zzz=1.)), {3})
    case("U を引いた形の欄が無い（P）", P24, lambda r: r.edit(30, lambda a: a["kn"].pop("before_U")), {3})
    case("done の E_next が NaN", W60, lambda r: r.L.__setitem__(-1, json.dumps(dict(done=True, **dict(END, E_next=[NAN, 0.])))), {3})
    case("門の記録が無い", W60, lambda r: os.remove(r.d + "/gate.jsonl"), {3})
    case("門の歩が欠けた", W60, lambda r: r.gate([1, 10, 30, 40, 50, 60]), {3})
    case("門の数が NaN", W60, lambda r: r.gate([1, *range(10, 61, 10)], NAN), {3})
    # ---- 項 4
    case("状態が欠けた（s）", W60, lambda r: os.remove(r.d + "/s_007.npz"), {4})
    case("状態が欠けた（st。読みが使わない歩）", W60, lambda r: os.remove(r.d + "/st_059.npz"), {4})
    case("状態が壊れた", W60, lambda r: open(r.d + "/s_007.npz", "wb").write(b"PK\x03\x04broken"), {4})
    case("状態が空のファイル", W60, lambda r: open(r.d + "/st_007.npz", "wb").close(), {4})
    case("状態に NaN", W60, lambda r: r.state(7, y=np.full(900, NAN)), {4})
    case("状態に Infinity（複素）", W60, lambda r: r.state(7, c1=np.full(32, complex(INF, 0))), {4})
    case("状態の欄が違う", W60, lambda r: np.savez(r.d + "/st_007.npz", ym=np.zeros(900), t=0.), {4})
    st7 = lambda r, **kw: np.savez(r.d + "/st_007.npz", cm=C1(r.s), ym=np.zeros(900), **kw)
    case("状態の t が配列", W60, lambda r: st7(r, t=np.zeros(3)), set())
    case("状態の t が無い", W60, lambda r: st7(r), {4})
    case("状態の t が NaN", W60, lambda r: st7(r, t=NAN), {4})
    case("状態の長さが違う", W60, lambda r: r.state(7, y=np.zeros(899)), {4})
    case("余りの状態", W60, lambda r: r.state(61), {4})
    case("書きかけの状態が残る", W60, lambda r: open(r.d + "/s_007.tmp.npz", "wb").close(), {4})
    # ---- 走りが無い
    case("log が無い", W60, lambda r: os.remove(r.d + "/log"), {1, 2, 3})
    row("置き場が無い", M.miru(T + "/nashi", W60["name"], ban) == {1, 2, 3, 4})
    case("流した版が 40 桁でない", W60, None, {1}, b=M.Ban("main", HID))

    # ---- 通し（B と床）と、出力に値が無い事
    shaargs = [x for k, v in HID.items() for x in ("--sha", f"{k}={v}")]

    def run_main(args):
        out = io.StringIO()
        with contextlib.redirect_stdout(out), contextlib.redirect_stderr(io.StringIO()):
            try:
                code = M.main(args)
            except SystemExit as e:
                code = e.code
        return code, [l.split("\t") for l in out.getvalue().splitlines()]

    def toushi(title, spoil, want_code, want_floor):
        d = f"{T}/e{title}"
        for s in (BL, BH, P36, P36H):
            Run(s, d + "/hon")
        if spoil:
            spoil(d)
        args = ["--kumi", "B", "--oki", d, "--ban", VER, "--yuka", f"P0_l_36_1={d}/hon/P0_l_36_1", "--yuka", f"P0_h_36_1={d}/hon/P0_h_36_1", "--yuka-ban", VER] + shaargs
        out = io.StringIO()
        with contextlib.redirect_stdout(out):
            code = M.main(args)
        got = [l.split("\t") for l in out.getvalue().splitlines()]
        want = [["B_l_48_1", "きれい"], ["B_h_48_1", "きれい"], ["P0_l_36_1", "床", "きれい"], ["P0_h_36_1", "床", want_floor]]
        row(f"通し {title}", code == want_code and got == want, f"code {code} {got}")
        shutil.rmtree(d)

    toushi("きれい", None, 0, "きれい")
    toushi("床の状態に NaN", lambda d: np.savez(d + "/hon/P0_h_36_1/st_001.npz", cm=np.full(24, NAN, complex), ym=np.zeros(900), t=0.), 4, "5,4")
    toushi("床が無い", lambda d: shutil.rmtree(d + "/hon/P0_h_36_1"), 4, "5,1,2,3,4")
    toushi("始めの速度が 2 本で違っても、B に項 6 は無い", lambda d: np.savez(d + "/hon/B_h_48_1/s_000.npz", c1=C1(BH), y1=np.ones(900), cells=np.zeros(2, int)), 0, "きれい")

    # ---- 項 6：比べる所だけ
    y3 = np.r_[3., np.arange(4.)]
    moto = {s["name"]: ("c" + s["pos"], y3 + float(s["pos"])) for s in WH12}      # 位置が違えば、曲線も y1 も違う
    ichi = lambda p: {s["name"] for s in WH12 if s["pos"] == p}

    def kou6(title, kae, want):
        got = M.kou6({n: v for n, v in dict(moto, **kae).items() if v != "無い"})
        row(f"項 6 {title}", got == want, f"got {sorted(got)}")

    a60, a120, a240, a480 = [s["name"] for s in WH12[:4]]
    mk = lambda d: ("c1", y3 + 1. + d)      # 位置 1 の max|y1| は 4
    kou6("位置の間では比べない", {}, set())
    kou6("y1 の差が幅のすぐ内（3.9e-10/4）", {a120: mk(3.9e-10)}, set())
    kou6("y1 の差が幅のすぐ外（4.1e-10/4）", {a120: mk(4.1e-10)}, ichi("1"))
    kou6("始めの 1 本とは幅の内で、残りの 2 本の間が幅の外", {a120: mk(3e-10), a480: mk(-3e-10)}, ichi("1"))
    small = {n: ("c1", np.full(5, .01)) for n in ichi("1")}
    kou6("max|y1| が 1 より小さければ 1 で割る：内（9e-11）", dict(small, **{a60: ("c1", np.full(5, .01) + 9e-11)}), set())
    kou6("max|y1| が 1 より小さければ 1 で割る：外（1.1e-10）", dict(small, **{a60: ("c1", np.full(5, .01) + 1.1e-10)}), ichi("1"))
    kou6("y1 の長さが違う", {a240: ("c1", np.r_[y3 + 1., 0.])}, ichi("1"))
    kou6("始めの曲線の SHA-256 が違う", {a240: ("c9", y3 + 1.)}, ichi("1"))
    kou6("始めの状態の読めない走りが在る", {a240: None}, ichi("1"))
    kou6("走りの名が無い", {a240: "無い"}, ichi("1"))
    kou6("2 つの位置で違う", {a240: ("c9", y3 + 1.), "W_h_48_3": ("c3", y3)}, ichi("1") | ichi("3"))
    d = T + "/h6"
    os.makedirs(d)
    c = C1(W60)
    for title, z, want in (("読める", dict(c1=c, y1=y3), True), ("y1 が無い", dict(c1=c), False), ("c1 が無い", dict(y1=y3), False), ("y1 に NaN", dict(c1=c, y1=y3*NAN), False), ("y1 が複素", dict(c1=c, y1=y3 + 0j), False), ("y1 が空", dict(c1=c, y1=y3[:0]), False), ("y1 が 2 列", dict(c1=c, y1=np.ones((5, 2))), False)):
        np.savez(d + "/s_000.npz", **z)
        got = M.hajime(d)
        row(f"項 6 の読み口 {title}", got is not None and got[0] == sha(c.tobytes()) and np.array_equal(got[1], y3) if want else got is None)
    open(d + "/s_000.npz", "wb").write(b"PK\x03\x04broken")
    row("項 6 の読み口 壊れた状態", M.hajime(d) is None)
    row("項 6 の読み口 置き場が無い", M.hajime(T + "/nashi") is None)
    shutil.rmtree(d)

    # ---- 項 6：重い滴の W の 12 本の通し。1 本の s_000 を替えて流し、戻す
    d = f"{T}/wh"
    W = {s["name"]: Run(s, d + "/hon") for s in WH12}
    for m in ichi("2"):
        W[m].state(0, y=np.full(900, .5))      # 位置 2 だけ、始めの速度が違う（比べないので、きれい）
    whargs = ["--kumi", "Wh", "--oki", d, "--ban", VER, "--yuka", f"{S0['name']}={base[S0['name']].d}", "--yuka-ban", VER] + shaargs
    z0 = lambda r, y=0.: r.state(0, y=np.full(900, y))
    kyoku = lambda r: (r.state(0, dx=1e-9), r.head(lambda h: h.update(start_sha256=sha(C1(r.s, 1e-9).tobytes()))), r.write())
    for title, f, want in (("無傷", z0, {}), ("y1 が幅の内", lambda r: z0(r, 9e-11), {}), ("y1 が幅の外", lambda r: z0(r, 1.1e-10), {n: "6" for n in ichi("1")}),
                           ("y1 の長さが違う", lambda r: r.state(0, y=np.zeros(901)), {n: "6" for n in ichi("1")}),
                           ("y1 が NaN", lambda r: z0(r, NAN), {**{n: "6" for n in ichi("1")}, a120: "4,6"}),
                           ("始めの曲線が頭ごと違う", kyoku, {n: "1,6" for n in ichi("1")})):      # 最後の形は頭も替える（戻さない）
        f(W[a120])
        code, got = run_main(whargs)
        z0(W[a120])
        exp = [[s["name"], want.get(s["name"], "きれい")] for s in WH12] + [[S0["name"], "床", "きれい"]]
        row(f"通し Wh {title}", code == (4 if want else 0) and got == exp, f"code {code} {got}")
    shutil.rmtree(d)

    # ---- 床の引数（Wh の本の走りは置かない：全部が 1,2,3,4,6 になる。床の道だけを見る）
    for title, s in (("S0 の 24", S0), ("S0 の 48", S48)):
        d = f"{T}/f{s['N']}"
        r = Run(s, d + "/dokoka")
        code, got = run_main(["--kumi", "Wh", "--oki", d + "/nashi", "--ban", VER, "--yuka", f"{s['name']}={r.d}", "--yuka-ban", VER] + shaargs)
        row(f"床 {title}：引数の置き場を読む", code == 4 and len(got) == 13 and all(q[1] == "1,2,3,4,6" for q in got[:12]) and got[12] == [s["name"], "床", "きれい"], f"code {code} {got}")
        shutil.rmtree(d)
    code, got = run_main(["--kumi", "Wh", "--oki", T + "/nashi", "--ban", VER, "--yuka", f"S0_h_48_1={T}/nashi/S0_h_48_1", "--yuka-ban", VER] + shaargs)
    row("床の置き場が無ければ項 5（24 へ移らない）", code == 4 and got[12:] == [["S0_h_48_1", "床", "5,1,2,3,4"]], f"code {code} {got}")
    for title, kumi, yuka in (("Wh で床の引数が無い", "Wh", []), ("Wh で S0_l", "Wh", ["S0_l_24_1=x"]), ("Wh で 2 つ", "Wh", ["S0_h_24_1=x", "S0_h_48_1=y"]), ("置き場の無い名", "Wh", ["S0_h_24_1"]), ("B で床が 1 つ", "B", ["P0_l_36_1=x"]), ("G7 で床", "G7", ["P0_l_36_1=x"]), ("Wl1 で床", "Wl1", ["S0_l_24_1=x"])):
        code, got = run_main(["--kumi", kumi, "--oki", T + "/nashi", "--ban", VER] + [x for q in yuka for x in ("--yuka", q)] + shaargs)
        row(f"引数の誤り：{title}", code == 2 and got == [], f"code {code} {got}")

    # ---- 軽い滴の段 1（床は見ない）
    d = f"{T}/wl"
    for s in (WL24, WL36):
        Run(s, d + "/hon")
    code, got = run_main(["--kumi", "Wl1", "--oki", d, "--ban", VER] + shaargs)
    row("通し Wl1 きれい", code == 0 and got == [["W_l_24_1", "きれい"], ["W_l_36_1", "きれい"]], f"code {code} {got}")
    shutil.rmtree(d)
    for kumi, many in (("G7", 14), ("Wl1", 2)):
        code, got = run_main(["--kumi", kumi, "--oki", T + "/nashi", "--ban", VER] + shaargs)
        row(f"流していない {kumi} に項 6 は無い", code == 4 and len(got) == many and all(q[1:] == ["1,2,3,4"] for q in got), f"code {code} {got}")

    # ---- 版の読み口：道の指定が根から解かれる（本物の git は起こさない）
    seen, real = [], M.subprocess.run

    class Out:
        stdout = "a\n"

    M.subprocess.run = lambda cmd, **kw: (seen.append(cmd), Out())[1]
    try:
        TREE(VER)
    finally:
        M.subprocess.run = real
    row("tree の命令に --full-tree と 2 つの道", len(seen) == 1 and "ls-tree" in seen[0] and "--full-tree" in seen[0] and seen[0][-3:] == ["--", DAI, "crest/step"], str(seen))
    print(f"{ROWS[0]} rows, {len(BAD)} bad")
    return 1 if BAD else 0


if __name__ == "__main__":
    sys.exit(main(os.path.abspath(sys.argv[1])))
