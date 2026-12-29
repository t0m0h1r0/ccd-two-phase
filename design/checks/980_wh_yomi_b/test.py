"""作った入力の試し（Wh と B）。本物の走りも、値も読まない。流し方：python3 -I test.py
_shiken/（終わりに消す）に、偽の流す版の git（980_dai は 1ac5b366 の字）、偽の main（ファイルだけの git）、作った記録を置く。"""
import os, sys, io, json, math, types, shutil, atexit, hashlib, subprocess, contextlib, importlib.util
import numpy as np
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location("yomi", HERE + "/yomi.py"); Y = importlib.util.module_from_spec(spec); spec.loader.exec_module(Y)
DAI_VER = "1ac5b3661cbaa6545c041132f07030537a9f6276"
TMP = HERE + "/_shiken"; shutil.rmtree(TMP, ignore_errors=True); os.makedirs(TMP); atexit.register(shutil.rmtree, TMP, True)
SRC, VY, UP, GATE, ROOT = TMP + "/src", TMP + "/y", TMP + "/up", TMP + "/gate", TMP + "/runs"
N_OK = [0, 0]
def ok(cond, what):
    N_OK[0] += 1
    if not cond: N_OK[1] += 1; print("NG", what)

# ---- 本物の repo から読むのは、台本の字と固定の表だけ ----
def real(*a): return subprocess.run(["git", "-C", Y.TOP, *a], check=True, capture_output=True).stdout
os.makedirs(SRC); subprocess.run(["tar", "-x", "-C", SRC], input=real("archive", "--format=tar", DAI_VER + ":design/checks/980_dai"), check=True)
PAPERS = {k: real("show", f"{Y.TABLE}:{p}") for k, (p, _) in Y.PAPER.items()}
# ---- ここから偽の git だけ（網の通信は通らない）----
os.environ.update(GIT_CONFIG_GLOBAL=os.devnull, GIT_CONFIG_NOSYSTEM="1", GIT_ALLOW_PROTOCOL="file", GIT_TERMINAL_PROMPT="0",
                  GIT_AUTHOR_NAME="shiken", GIT_AUTHOR_EMAIL="shiken@invalid", GIT_COMMITTER_NAME="shiken", GIT_COMMITTER_EMAIL="shiken@invalid")
def git(d, *a): return subprocess.run(["git", "-C", d, *a], check=True, capture_output=True, text=True, stdin=subprocess.DEVNULL, timeout=60).stdout.strip()
def init(d):
    os.makedirs(d, exist_ok=True); git(d, "init", "-q", "-b", "main"); assert os.path.realpath(git(d, "rev-parse", "--show-toplevel")) == os.path.realpath(d)
def commit(d): git(d, "add", "-A"); git(d, "commit", "-q", "--allow-empty", "-m", "x"); return git(d, "rev-parse", "HEAD")
def put(f, data):
    os.makedirs(os.path.dirname(f), exist_ok=True); open(f, "wb").write(data)
init(VY)
for k, (p, sha) in Y.PAPER.items():
    ok(hashlib.sha256(PAPERS[k]).hexdigest() == sha, "固定の表の SHA-256 " + k); put(f"{VY}/{p}", PAPERS[k])
HAN = commit(VY)
DAI = VY + "/design/checks/980_dai"
shutil.copytree(SRC, DAI); shutil.copytree(Y.TOP + "/crest/step", VY + "/crest/step", ignore=shutil.ignore_patterns("__pycache__", "*.pyc"))
K = json.load(open(DAI + "/kotei980.json")); KW = json.load(open(DAI + "/kotei_wb980.json"))
for k, (p, sha) in Y.PAPER.items():
    K["hyou_han"][k]["v"] = f"{HAN}:{p}"; KW["hyou"][k]["v"] = sha
for k in ("W", "B"): K["ten"][k]["v"] = 256
K["W"]["eps"]["v"] = .02; KW["W"]["epsh"]["v"] = .025
json.dump(K, open(DAI + "/kotei980.json", "w"), ensure_ascii=False); json.dump(KW, open(DAI + "/kotei_wb980.json", "w"), ensure_ascii=False)
YV = commit(VY)
EXP, EXPWB = Y.version(VY, YV, "Wh", DAI, 1)
CREST = Y.TOP + "/crest/step"
evalz, ANS, WV = Y.shared(DAI, CREST)
def permit(*groups, section="## 未開封の値"):
    put(UP + "/docs/now.md", (section + "\n\n" + "".join(f"- 許す：{Y.TABLE} {g}\n" for g in groups) + "\n## ほか\n").encode()); commit(UP)
init(UP); permit()
git(TMP, "clone", "-q", UP, GATE)
assert git(GATE, "remote", "get-url", "origin") == UP and os.path.realpath(git(GATE, "rev-parse", "--show-toplevel")) == os.path.realpath(GATE)

# ---- 作った曲線と記録 ----
MAT = {}
def curve_of(nc, ctr, t, drop, extra=0.):
    w = WV[drop]; eps = Y.EPS[drop]; th = 2*np.pi*np.arange(nc)/nc
    z = complex(*ctr) + np.sqrt(Y.R**2 + 2*Y.R*(w.zeta(th, t) + eps*Y.R*extra*np.cos(3*(th - Y.TH0))))*np.exp(1j*th)
    if nc not in MAT: MAT[nc] = np.stack([evalz(np.eye(nc)[i], np.arange(nc)*1.) for i in range(nc)], 1)
    return np.linalg.solve(MAT[nc], z)
def amp_of(M): return 1e-4*(120./M)**2
def homes(name, k): return [0, 0] if not name.startswith("B_") else (lambda h: [6*h, 3*h])(sum(k >= s for s in (128, 256, 384)))
Y1 = np.linspace(-1., 1., 50)
STOP_SRC = "\n".join(l for l in open(CREST + "/setups/stop_tau_h4/stop.py").read().split("\n") if l.startswith(("def u():", "def line(")))
def real_lines(N, M):
    """停止の線を、stop.py の式の 2 行の字から出す（読みの台本の写しを使わない）"""
    ns = dict(math=math, CQ=.01, D=types.SimpleNamespace(N=N, TAU=.375/M), T3=types.SimpleNamespace(a=.26)); exec(STOP_SRC, ns); return {q: ns["line"](q) for q in ("curve", "solve", "theta", "map")}
STOP_OK = dict(curve=1e-14, solve=1e-12, theta=1e-13, map=1e-16)      # どれも線の内
def write(n, head_up=None):
    d = f"{ROOT}/{n}"; shutil.rmtree(d, ignore_errors=True); os.makedirs(d)
    N, p, M = Y.msteps(n); nc = 2*N//3; kind, drop = n.split("_")[:2]; B = kind == "B"; ctr = [.5 + x/N for x in Y.SHIFT[p]]
    rL, rH = (.001, 1.) if drop == "l" else (1., .001); U = list(Y.U_B) if B else [0., 0.]
    h = dict(name=n, kind=kind, drop=drop, pos=p, kazu=None, kn=True, U=U, N=N, Nc=nc, M=M, r=rH/rL, rL=rL, rH=rH, muL=.01, muH=.01, theta=.08, NTH=256*nc,
             WT="mass", WL=rL/(rL + rH), SGM=.1, R=.26, center=ctr, T=.375, tau=.375/M, force=True, load=True, CQ=.01, DEEP=0,
             ten=256, hyou=Y.PAPER["B" if B else "Wh"][1], sha256=dict(EXP), notes=dict(wb980=dict(EXPWB)),
             start_sha256=hashlib.sha256(np.asarray(curve_of(nc, ctr, 0., drop), complex).tobytes()).hexdigest())
    h.update(head_up or {})
    L = [dict(head=h), dict(lines=real_lines(N, M), CQ=.01)]
    for k in range(M + 1):
        r = dict(k=k, area=.2, u_rho=1e-3, E=1e-6, mass_L=.2, kin_U=1e-3, dG=1e-9)
        if not B: r.update(e_L=float("inf"))
        if k: r.update(cells=homes(n, k), bad_w=0, kn=dict(dual_s=1e-13, dual_e=1e-13), E_step=dict(visc=1e-12), stop=dict(STOP_OK))
        L.append(dict(rec=r))
    L.append(dict(done=True))
    open(d + "/log", "w").write("".join(json.dumps(q) + "\n" for q in L))
    open(d + "/gate.jsonl", "w").write("".join(json.dumps(dict(k=k)) + "\n" for k in [1, *range(10, M + 1, 10)]))
    used = [M*j//15 for j in range(16)]; prev = None
    for k in range(M + 1):
        cells = np.array(homes(n, k), int)
        if k in used:
            t = k*.375/M; c = [ctr[i] + U[i]*t - cells[i]/N for i in (0, 1)]
            prev = curve_of(nc, c, t, drop, 0. if B else amp_of(M)*math.sin(20*t))
        np.savez(f"{d}/s_{k:03d}.npz", c1=prev, cells=cells, **(dict(y1=Y1) if k == 0 else {}))
def one(n): return Y.load(f"{ROOT}/{n}", n, evalz, True)
def all_(names): return Y.cross({n: one(n) for n in names}, (EXP, EXPWB))
def log_edit(n, fn):
    f = f"{ROOT}/{n}/log"; L = open(f).read().split("\n")[:-1]; open(f, "w").write("\n".join(fn(L)) + "\n")
def upd(k, **kw):
    def fn(L):
        q = json.loads(L[2 + k]); q["rec"].update(kw); L[2 + k] = json.dumps(q); return L
    return fn
def linesx(drop=(), **mul):
    """lines の行（2 行め）の数に掛ける・欄を落とす"""
    def fn(L):
        q = json.loads(L[1]); q["lines"].update({k: q["lines"][k]*v for k, v in mul.items()}); [q["lines"].pop(k) for k in drop]; return [L[0], json.dumps(q), *L[2:]]
    return fn
def with_state(n, k, key, v, fn=one):
    """状態 1 つの 1 点だけを v に替えて fn(n) を読み、元へ戻す"""
    f = f"{ROOT}/{n}/s_{k:03d}.npz"; raw = open(f, "rb").read()
    with np.load(f) as z: q = {x: z[x] for x in z.files}
    a = np.array(q.get(key, Y1)); a[3] = v; np.savez(f, **{**q, key: a})
    try: return fn(n)
    finally: open(f, "wb").write(raw)
def vel(n, y1):
    f = f"{ROOT}/{n}/s_000.npz"
    with np.load(f) as z: keep = {x: z[x] for x in z.files if x != "y1"}
    np.savez(f, y1=y1, **keep)

# ---- 当てはめと a_答 ----
for d in ("l", "h"):
    s = Y.fit(ANS[d][1:], Y.S_START[d]); ok(s is not None and abs(s - Y.S_START[d]) < .1, "a_答 の当てはめ " + d)
    w = np.asarray(ANS[d]); ok((w > 0).any() and (w < 0).any(), "a_答 の符号 " + d)
C0 = np.exp(-1j*math.pi/4)
def wave(s): return (C0*np.exp(s*Y.TJ)).real
BASE = {d: wave(Y.S_START[d]) for d in "lh"}
def moved(d, which, v):
    s = Y.S_START[d]; return complex(s.real, s.imag*(1 + v)) if which == "freq" else complex(s.real*(1 + v), s.imag)
shape = np.sin(20*Y.TJ)

# ---- 両端の式 ----
ok(Y.two_ends(20, 1.9, 1.)[0] == "間", "補い 1 の例")
ok(Y.two_ends(20, 2.0, 1.)[0] == "間", "d1 = 2F")
ok(Y.two_ends(3.5, 1., 1e-6)[0] == "合格", "比 3.5")
ok(Y.two_ends(3.2, 1., 1e-6)[0] == "未達", "比 3.2")
ok(Y.two_ends(3.3, 1., 1e-3)[0] == "間", "比 3.3 は間")

# ---- Wh の読み（量を直に作る）----
def mkr(a): return dict(state="OK", why=[], note=[], tenhyou=[], setting=[], a=list(a), a0=float(a[0]), esum=1e-10, epart=1e-10, area=0., sha=None, wb=None,
                        start=None, start0=None, vel0=None, y1_diff={}, cells_end=[0, 0], home=0, g=None, clean=True, cand=False, rare=[])
def mkw(): return {n: mkr(BASE["h"] + amp_of(Y.msteps(n)[2])*shape) for n in Y.WH}
def seta(r, n, a): r[n].update(a=list(a), a0=float(a[0]))
def JW(r, s0=1e-11): return Y.judge_wh(r, BASE["h"], s0)
def JF(r): return Y.judge_wh(r, ANS["h"], 1e-11)          # ファイルから読んだ走りは、a_答 と照らす
g = JW(mkw()); G = g["group"]
ok(G["i"] == Y.AWASE and G["G4"] == "判定不能" and G["kono_kumi"] == "全部 線の内" and "sentence" in G and not G["fails"], "Wh 全部内：合わせの語は付けない")
ok("発散" in g["not_checked"], "発散は見ていないと書く")
for which, v, want in (("freq", .00069, "内"), ("freq", .00071, "外"), ("decay", .0069, "内"), ("decay", .0071, "外")):
    r = mkw(); seta(r, "W_h_48_2", wave(moved("h", which, v))); g = JW(r); q = g["runs"]["W_h_48_2"]
    ok(q["line11"][which] == want, f"Wh 線 11 {which} {v}")
    ok((q["label"] == "FAIL（行 4）") == (want == "外") and ("W_h_48_2" in g["group"]["fails"]) == (want == "外"), f"Wh 線 11 の札 {which} {v}")
r = mkw(); seta(r, "W_h_48_1", wave(moved("h", "freq", .001))); ok(JW(r)["group"]["i"] == "未達", "答えの角振動数 .1 %")
def ratios(k1, k2):
    r = mkw(); acc = {"": 0., "_240": 1., "_120": 1. + k2, "_60": 1. + k2 + k2*k1}
    for s, v in acc.items(): seta(r, "W_h_48_2" + s, BASE["h"] + 1e-5*v*shape)
    return r
u = JW(ratios(3.5, 4))["units"]; ok(u["10t_pos2_d1d2"]["label"] == "線の内" and u["10t_pos2_d2d3"]["label"] == "線の内", "比 3.5")
g = JW(ratios(3.2, 4)); ok(g["units"]["10t_pos2_d1d2"]["label"] == "FAIL（行 6）" and g["group"]["i"] == "未達", "比 3.2")
g = JW(ratios(3.2, 3.3)); u = g["units"]
ok(u["10t_pos2_d1d2"]["label"] == "FAIL（行 6）" and u["10t_pos2_d2d3"]["label"] == "判定不能（行 5）" and g["group"]["i"] == "未達", "1 つ間・1 つ未達は組が未達")
r = mkw(); [r[n].update(esum=1e-5) for n in Y.WH]; ok(all(u["label"] == "判定不能（行 5）" for u in JW(r)["units"].values()), "Δ <= 2F は間")
ok(JW(mkw(), 1.)["units"]["10t_pos1_d1d2"]["label"] == "判定不能（行 5）", "S0 の分が大きいと間")
ok(JW(mkw(), 0.)["units"]["10t_pos1_d1d2"]["F"] < JW(mkw(), 1e-11)["units"]["10t_pos1_d1d2"]["F"], "S0 の分は床に足す")
r = mkw(); seta(r, "W_h_48_1", np.abs(BASE["h"]) + 1e-6); ok(JW(r)["runs"]["W_h_48_1"]["label"] == "判定不能（行 2）", "Wh 符号が替わらない")
for off, want in ((9e-4, False), (1.1e-3, True)):
    r = mkw(); a = BASE["h"].copy(); a[0] += off; seta(r, "W_h_48_3", a); ok((2 in JW(r)["runs"]["W_h_48_3"]["rows"]) == want, f"a(0) {off}")
r = mkw(); seta(r, "W_h_48_3", np.r_[BASE["h"][0], (-1.0)**np.arange(15)]); q = JW(r)["runs"]["W_h_48_3"]
ok(q["label"] == "判定不能（行 5）" and "line11" not in q, "Wh 当てはめが収束しない")
r = mkw(); r["W_h_48_1_60"].update(state="INVALID", a=None, a0=None, esum=None, epart=None, area=None, why=["止まった"]); g = JW(r); u = g["units"]
ok(u["10t_pos1_d1d2"]["label"] == "INVALID" and u["10t_pos1_d2d3"]["label"] == "線の内" and u["10t_pos1_d2d3"]["F_runs"] == 3, "60 歩だけ止まった：単位")
ok(g["group"]["i"] == Y.AWASE and g["group"]["kono_kumi"] == "判定不能" and "W_h_48_1_60" in g["group"]["to_P"], "60 歩だけ止まった：組")
seta(r, "W_h_48_3", wave(moved("h", "freq", .001))); ok(JW(r)["group"]["i"] == "未達", "INVALID が在っても FAIL なら未達")
# 決め 0：G4 の語
ok(g["group"]["G4"] == "判定不能", "G4：INVALID だけなら判定不能"); ok(JW(r)["group"]["G4"] == "未達", "G4：INVALID が在っても FAIL なら未達")
r = mkw(); r["W_h_48_2"].update(setting=["頭の設定が違う"]); G = JW(r)["group"]; ok(G["i"] == Y.NOWORD and G["G4"] == "判定不能", "G4：(イ) の語を付けない時も判定不能")
seta(r, "W_h_48_3", wave(moved("h", "freq", .001))); G = JW(r)["group"]; ok(G["i"] == "未達" and G["G4"] == "未達", "G4：設定が違っても FAIL なら未達")
# 8191451683 の 4：読めない走りの床
for part, want in ((1e-10, "線の内"), (1e-3, Y.NOWORD)):
    r = mkw(); r["W_h_48_1_60"].update(state="INVALID", a=None, a0=None, esum=None, epart=part); g = JW(r); u = g["units"]["10t_pos1_d2d3"]
    ok(u["label"] == want and ("F_with_unread" in u) == (want == Y.NOWORD), f"読めない走りの床 {part}")
    ok((g["group"]["unread_floor_runs"].get("10t_pos1_d2d3") == ["W_h_48_1_60"]) == (want == Y.NOWORD), f"読めない床の走りの名 {part}")
    ok(g["group"]["kono_kumi"] == "判定不能", f"合格の側に数えない {part}")

# ---- B の読み（量を直に作る）----
BANS = {d: BASE[d] for d in "lh"}
def mkb(): return {n: mkr(BASE[n[2]]) for n in Y.BN}
def JB(r, p0={}, w={}): return Y.judge_b(r, BANS, p0, w)
g = JB(mkb()); ok(g["group"]["G7"] == Y.AWASE and g["group"]["kono_kumi"] == "2 本とも線の内" and "発散" in g["not_checked"], "B 2 本とも内")
ok(all(q["F_B_note"] == "P0 の分は無い" and "F_B" not in q for q in g["runs"].values()), "P0 が無い時の字")
g = JB(mkb(), p0={"l": ("P0_l_36_1", 1e-9), "h": ("P0_h_36_1", 1e-9)}, w={"l": dict(a=list(BASE["l"] + 1e-3), s=[0., 0.])})
ok(all("F_B" in q for q in g["runs"].values()) and "1000 倍" in g["runs"]["B_h_48_1"]["F_B_note"], "P0 の分")
ok(abs(g["runs"]["B_l_48_1"]["W_diff"]["a_rms"] - 1e-3) < 1e-9, "W との差")
for d, which, v, want in (("l", "freq", .00034, "内"), ("l", "freq", .00036, "外"), ("h", "freq", .00069, "内"), ("h", "freq", .00071, "外"),
                          ("l", "decay", .0069, "内"), ("l", "decay", .0071, "外"), ("h", "decay", .0069, "内"), ("h", "decay", .0071, "外")):
    n = f"B_{d}_48_1"; r = mkb(); seta(r, n, wave(moved(d, which, v))); g = JB(r); q = g["runs"][n]
    ok(q["line14"][which] == want and (q["label"] == "FAIL（行 5）") == (want == "外"), f"B 線 14 {d} {which} {v}")
    ok((g["group"]["G7"] == "未達") == (want == "外"), f"B の G7 {d} {which} {v}")
for d, want in (("l", "外"), ("h", "内")):
    n = f"B_{d}_48_1"; r = mkb(); seta(r, n, wave(moved(d, "freq", .0005))); ok(JB(r)["runs"][n]["line14"]["freq"] == want, "滴を取り違えると線が違う " + d)
r = mkb(); seta(r, "B_h_48_1", np.abs(BASE["h"]) + 1e-6); g = JB(r); ok(g["runs"]["B_h_48_1"]["label"] == "判定不能（行 3）" and g["group"]["G7"] == Y.AWASE and g["group"]["kono_kumi"] == "判定不能", "B 符号が替わらない")
r = mkb(); seta(r, "B_h_48_1", np.r_[BASE["h"][0], (-1.0)**np.arange(15)]); ok(JB(r)["runs"]["B_h_48_1"]["label"] == "判定不能（行 8）", "B 収束しないは行 8")
r = mkb(); r["B_l_48_1"].update(state="FAIL", cand=True); g = JB(r); ok(g["runs"]["B_l_48_1"]["label"] == "FAIL（行 2）" and g["group"]["G7"] == "未達", "B の FAIL")
r["B_l_48_1"].update(clean=False, setting=["頭の設定が違う"]); ok(JB(r)["group"]["G7"] == "未達", "died の FAIL は設定が違っても未達")
r["B_l_48_1"].update(cand=False); ok(JB(r)["group"]["G7"] == Y.NOWORD, "線 15 だけの FAIL で設定が違う：語を付けない（台本の置き）")

# ---- ファイルから：Wh ----
for n in Y.WH: write(n)
r = all_(Y.WH); ok(all(x["state"] == "OK" for x in r.values()), "Wh 無傷 " + str({n: x["why"] for n, x in r.items() if x["why"]})[:400])
def main(kind, *extra, root=ROOT):
    b = io.StringIO()
    with contextlib.redirect_stdout(b): code = Y.main([kind, root, "--y", YV, "--dai", DAI, "--crest", CREST, "--aru", "1", *extra], gate_repo=GATE, ver_repo=VY)
    return code, b.getvalue()
def js(out):
    try: return json.loads(out)
    except ValueError: return {}
def s0(name="S0_h_48_1", M=1280, drop="h"):
    d = f"{TMP}/{name}"; os.makedirs(d, exist_ok=True)
    L = [dict(head=dict(name=name, drop=drop, tau=1.8/48**2))] + [dict(rec=dict(k=k, u_rho=1e-11)) for k in range(M + 1)]
    open(d + "/log", "w").write("".join(json.dumps(q) + "\n" for q in L)); return d
S0 = s0()
OPEN_W = ("--s0", S0, "--open", Y.PAPER["Wh"][1], "--kumi", "980-Wh-256-dan2")
def opened(*extra): return main("Wh", *OPEN_W, *extra)
ok(opened()[0] == 3, "許しの行が無いと出さない")
permit("980-Wh-256-dan2")
code, out = opened(); g = js(out)
ok(code == 0 and "sentence" in g.get("group", {}), "Wh 端から端まで " + out[:400])
ok(bool(g.get("units")) and all(3.9 < u["ratio"] < 4.6 for u in g["units"].values()), "Wh 端から端まで：比")
ok(g.get("versions", {}).get("この紙") == Y.TABLE and g.get("y") == YV, "版を書く")
code, out = main("Wh"); ok(code == 0 and '"a"' not in out and "F_a" not in out, "開かない時は値を出さない")
code, out = main("Wh", "--dan", "1"); ok(code == 0 and sorted(js(out)) == sorted(Y.WH1), "段 1 は札だけ")
ok(main("Wh", "--dan", "1", *OPEN_W)[0] == 3, "段 1 は値を開かない")
ok(main("Wh", "--s0", S0, "--open", "0"*64, "--kumi", "980-Wh-256-dan2")[0] == 3, "紙の SHA が違う")
ok(main("Wh", "--s0", S0, "--open", Y.PAPER["Wh"][1], "--kumi", "980-Wh-256-dan1")[0] == 3, "段 1 の組では開かない")
ok(main("Wh", "--open", Y.PAPER["Wh"][1], "--kumi", "980-Wh-256-dan2")[0] == 3, "s0 を渡さないと止まる")
for bad, what in ((s0("S0_l_48_1", drop="l"), "S0_l"), (s0("S0_h_24_1", M=100), "S0 が .375 に届かない")):
    ok(main("Wh", "--s0", bad, "--open", Y.PAPER["Wh"][1], "--kumi", "980-Wh-256-dan2")[0] == 3, what + " で止まる")
permit("980-Wh-256-dan2", section="## ほかの節"); ok(opened()[0] == 3, "節の外の行")
permit("980-Wh-256-dan2")
# 曲線の読み違い
a2 = Y.crest(curve_of(32, [.5 + .31/48, .5 + .17/48], 0., "h"), [.5 + .31/48, .5 + .17/48], evalz, .025); ok(abs(a2 - ANS["h"][0]) < 1e-3, "正しい中心")
ok(abs(Y.crest(curve_of(32, [.5 + .31/48, .5 + .17/48], 0., "h"), [.5, .5], evalz, .025) - a2) > 1e-5, "位置 2 を位置 1 の中心で読むと合わない")
ok(abs(Y.crest(curve_of(32, [.5, .5], 0., "h"), [.5, .5], evalz, .02) - ANS["h"][0]) > .05, "ε に .02 を入れると合わない")

# 頭・欄・died
n = "W_h_48_1_60"
for up, what in ((dict(ten=64), "ten"), (dict(hyou="0"*64), "hyou")):
    write(n, head_up=up); log_edit(n, lambda L: L[:30] + [json.dumps(dict(died=28, why="x"))]); o = one(n)
    ok(o["state"] == "INVALID" and what in o["why"][0] and any("止まった" in w for w in o["why"]), "Wh 頭の違いを died より先に " + what)
write(n); log_edit(n, lambda L: L[:30] + [json.dumps(dict(died=28, why="x"))]); o = one(n); ok(o["state"] == "INVALID" and o["cand"], "Wh died は INVALID")
code, out = main("Wh"); ok(code == 0 and "「判定不能」の候補" in out and "「未達」の候補" not in out, "Wh の候補の字")
write(n); log_edit(n, upd(5, area=float("nan"))); ok(one(n)["state"] == "INVALID", "Wh 使う欄の NaN")
write(n); o = one(n); ok(o["state"] == "OK" and any("e_L" in x for x in o["note"]), "Wh 使わない欄の inf は並べる")
# 決め 10：中断の珍しい形
def held_case(kind, n, fn, form, cand, what):
    write(n); log_edit(n, fn)
    code, out = opened() if kind == "Wh" else opened_b(); g = js(out)
    ok(code == 3 and n in g.get("held", {}) and form in g["held"][n], what + "：名と形 " + out[:200])
    ok('"a"' not in out and "F_a" not in out and "F_B" not in out, what + "：値を出さない")
    ok((n in g.get("「未達」の候補" if kind == "B" else "「判定不能」の候補", [])) == cand, what + "：候補")
    write(n)
mid = lambda line: (lambda L: L[:30] + [line] + L[30:])
held_case("Wh", n, mid('{"rec": {"k'), "書きかけか壊れた行", False, "Wh 終わった走りの壊れた行")
held_case("Wh", n, lambda L: L[:30] + [json.dumps(dict(died=28)), '{"rec'], "書きかけか壊れた行", True, "Wh died と壊れた行")
held_case("Wh", n, lambda L: [L[0]] + L, "頭の重なり", False, "Wh 頭の重なり")
held_case("Wh", n, lambda L: L[:2] + L, "頭の重なり", False, "Wh 中身の同じ頭 2 本（決め 4 は B だけ）")
write(n); open(f"{ROOT}/{n}/log", "w").close(); code, out = opened("--notrun", n); ok(code == 3 and "空の記録" in out, "空の記録は --notrun でも開かない")
write(n)
# NOT RUN
shutil.rmtree(f"{ROOT}/W_h_48_2"); ok(opened()[0] == 3, "NOT RUN が在り --notrun が無い")
code, out = opened("--notrun", "W_h_48_2"); G = js(out).get("group", {}); ok(code == 0 and G.get("i") == Y.AWASE and G.get("kono_kumi") == "判定不能", "--notrun で開く")
write("W_h_48_2")
# 8191451683 の 1：始めの速度の幅
four = [x for x in Y.WH if x.startswith("W_h_48_2")]
bump = lambda x: np.where(np.arange(50) == 25, Y1 + x, Y1)
for x, same, what in ((.9e-10, True, "幅の内"), (1.1e-10, False, "幅の外")):
    vel("W_h_48_2_120", bump(x)); r = all_(Y.WH); G = JF(r)["group"]
    ok(all((r[m]["state"] == "OK") == same for m in four) and r["W_h_48_1"]["state"] == "OK", "速度 " + what + "：位置の全部")
    ok((G["i"] == Y.NOWORD) != same and bool(G["sha_differs"]) != same, "速度 " + what + "：組の語")
seta(r, "W_h_48_1", np.asarray(ANS["h"]) + wave(moved("h", "freq", .003)) - BASE["h"]); G = JF(r)["group"]; ok(G["i"] == "未達" and sorted(G["sha_differs"]) == sorted(four), "ほかの位置の FAIL は未達（表が先）")
vel("W_h_48_2_120", bump(1e-6)); code, out = main("Wh"); ok(code == 0 and "e-0" not in out and "y1_diff" not in out, "開かない時は差の値を出さない")
vel("W_h_48_2_120", Y1)
# 台本の SHA の違い
write(n, head_up=dict(sha256={**EXP, "run980.py": "0"*64})); r = all_(Y.WH); G = JF(r)["group"]
ok(r[n]["state"] == "INVALID" and G["i"] == Y.NOWORD and list(G["sha_differs"]) == [n], "台本の SHA の違い")
write(n)
# 決め 1（Wh）：lines と、停止の線の式
for nm, M in (("W_h_48_1", 480), (n, 60)): ok(all(abs(Y.stop_lines(nm)[q]/v - 1) < 1e-12 for q, v in real_lines(48, M).items()), "停止の線の式が stop.py の字と同じ " + nm)
ok(all(abs(Y.stop_lines("W_h_48_1")[q]/v - 1) < 1e-5 for q, v in dict(curve=2.6e-14, solve=1.47172e-12, theta=5.75729e-13, map=8.9e-16).items()), "停止の線の式が手の数と同じ")
for q in Y.STOPS: write(n); log_edit(n, linesx(**{q: 1 + 1e-9})); o = one(n); ok(o["state"] == "INVALID" and o["why"] == ["lines が停止の線の式と違う：" + q], "Wh lines の違い " + q)
write(n); log_edit(n, linesx(theta=1 + 4e-16)); ok(one(n)["state"] == "OK", "lines の丸めだけの差は通す")
write(n); log_edit(n, linesx(drop=("map",))); o = one(n); ok(o["state"] == "INVALID" and "lines が停止の線の式と違う：map" in o["why"], "Wh lines の欄が無い")
write(n); log_edit(n, lambda L: linesx(theta=2)(L)[:30]); ok(one(n)["state"] == "INVALID", "Wh 終わっていない走りの lines の違い")
write(n); log_edit(n, linesx(theta=2)); g = JF(all_(Y.WH))
ok(g["runs"][n]["label"] == "INVALID" and g["units"]["10t_pos1_d1d2"]["label"] == "INVALID" and g["group"]["G4"] == "判定不能" and n in g["group"]["to_P"], "Wh lines の違い：単位と組")
write(n)
# 決め 7（Wh）：状態の曲線。60 歩の走りで読みに使うのは 4 の倍数の歩
for k, what in ((5, "使わない歩"), (4, "使う歩")):
    for v in (np.nan, np.inf): o = with_state(n, k, "c1", v); ok(o["state"] == "INVALID" and o["cand"] and any("状態の曲線" in w for w in o["why"]), f"Wh 状態の曲線の {v}：{what}")
r = with_state(n, 5, "c1", np.nan, lambda _: all_(Y.WH)); g = JF(r)
ok(r[n]["a"] is not None and g["runs"][n]["label"] == "INVALID" and g["group"]["G4"] == "判定不能" and not g["group"]["fails"], "Wh 使わない歩の NaN：a は並べ、札は INVALID")
ok(with_state(n, 5, "y1", np.nan)["state"] == "OK", "Wh の y1 は、この決めでは見ない")
log_edit(n, lambda L: L[:30]); ok(with_state(n, 5, "c1", np.nan)["state"] == "INVALID", "Wh 終わっていない走りの状態の NaN")
write(n)

# ---- ファイルから：B ----
for m in Y.BN: write(m)
r = all_(Y.BN); ok(all(x["state"] == "OK" for x in r.values()), "B 無傷 " + str({m: x["why"] for m, x in r.items() if x["why"]})[:400])
for m, x in r.items():
    d = m[2]
    ok(x["a"] is not None and max(abs(p - q) for p, q in zip(x["a"], ANS[d])) < 1e-3, "cells が 3 回替わる列で a が戻る " + m)
    ok(x["cells_end"] == [18, 9] and x["home"] == 3, "cells の終わりと home の回数 " + m)
# 中心の間違い 3 つ（B_h の歩 128：cells が替わる歩）
nh = "B_h_48_1"; k = 128; t = k*.375/480; x0 = [.5, .5]
with np.load(f"{ROOT}/{nh}/s_{k:03d}.npz") as z: c, cells = z["c1"], z["cells"]
def at(center): return abs(Y.crest(c, center, evalz, .025) - ANS["h"][4])
ok(at(Y.center_at(x0, Y.U_B, t, cells, 48)) < 1e-3, "正しい中心")
ok(at(Y.center_at(x0, (0., 0.), t, cells, 48)) > 1e-3, "Ut を入れないと合わない")
ok(at(Y.center_at(x0, Y.U_B, t, [0, 0], 48)) > 1e-3, "cells を引かないと合わない")
ok(at(Y.center_at(x0, Y.U_B, t, homes(nh, k - 1), 48)) > 1e-3, "cells を 1 歩前にすると合わない")
def p0(drop):
    name = f"P0_{drop}_36_1"; d = f"{TMP}/{name}"; os.makedirs(d, exist_ok=True)
    L = [dict(head=dict(name=name, drop=drop, tau=1.8/36**2))] + [dict(rec=dict(k=k, kin_U=1e-20)) for k in range(271)]
    open(d + "/log", "w").write("".join(json.dumps(q) + "\n" for q in L)); return d
OPEN_B = ("--open", Y.PAPER["B"][1], "--kumi", "980-B-256")
def opened_b(*extra): return main("B", *OPEN_B, "--g7d2", "1", *extra)
permit("980-Wh-256-dan2"); ok(opened_b()[0] == 3, "B の許しの行が無い")
permit("980-B-256")
ok(main("B", *OPEN_B)[0] == 3, "G7 の段 2 を読み終えた番号が無いと開かない")
code, out = opened_b(); g = js(out); ok(code == 0 and g.get("group", {}).get("kono_kumi") == "2 本とも線の内", "B 端から端まで " + out[:400])
ok(g.get("g7d2") == 1 and g.get("group", {}).get("G7") == Y.AWASE, "B の合わせの語は付けない")
code, out = opened_b("--p0l", p0("l"), "--p0h", p0("h")); ok(code == 0 and all("F_B" in q for q in js(out).get("runs", {}).values()) and '"F_B"' in out, "B に P0 を渡す")
wj = TMP + "/wl.json"; json.dump(dict(runs={"W_l_48_1": dict(a=ANS["l"], s=[0., 0.])}), open(wj, "w"))
code, out = opened_b("--wl", wj); ok(code == 0 and "W_diff" in out, "B に W の出力を渡す")
code, out = main("B"); ok(code == 0 and '"a"' not in out and "F_B" not in out, "B の開かない呼び方")
# B の読みの順
died = lambda L: L[:100] + [json.dumps(dict(died=98, why="x"))]
write(nh); log_edit(nh, died); o = one(nh); ok(o["state"] == "FAIL", "B died は FAIL")
write(nh); log_edit(nh, upd(5, mass_L=float("nan"))); o = one(nh); ok(o["state"] == "FAIL" and o["cand"], "B はどの欄の NaN も FAIL")
write(nh); log_edit(nh, lambda L: died(upd(5, E_step={})(L))); ok(one(nh)["state"] == "FAIL", "B died は欄が欠けても FAIL")
for up, what in ((dict(ten=64), "ten"), (dict(hyou="0"*64), "hyou")):
    write(nh, head_up=up); log_edit(nh, died); o = one(nh); ok(o["state"] == "INVALID" and what in o["why"][0], "B 頭の違いは INVALID が先 " + what)
write(nh, head_up=dict(sha256={**EXP, "run980.py": "0"*64})); log_edit(nh, died); r = all_(Y.BN); g = JB(r)
ok(r[nh]["state"] == "FAIL" and any("台本の SHA" in w for w in r[nh]["why"]) and g["group"]["G7"] == "未達" and nh in g["group"]["sha_differs"], "版の違う died：FAIL のまま名指し、違いを並べる")
write(nh); np.savez(f"{ROOT}/{nh}/s_128.npz", c1=np.full(32, np.nan + 0j), cells=np.array(homes(nh, 128))); o = one(nh); ok(o["state"] == "FAIL" and o["cand"], "B 状態の NaN")
held_case("B", nh, mid('{"rec": {"k'), "書きかけか壊れた行", False, "B 終わった走りの壊れた行")
held_case("B", nh, lambda L: died(L) + ['{"rec'], "書きかけか壊れた行", True, "B died と壊れた行")
ok(main("B", "--dan", "1")[0] == 3, "B に段は無い")
LOG0 = open(f"{ROOT}/{nh}/log").read()
def blog(fn):
    open(f"{ROOT}/{nh}/log", "w").write(LOG0); log_edit(nh, fn); return one(nh)
def GB(r): return Y.judge_b(r, ANS, {}, {})          # ファイルから読んだ走りは、a_答 と照らす
has = lambda o, t: any(t in w for w in o["why"])
# 決め 1（B）
for q in Y.STOPS: o = blog(linesx(**{q: 1 + 1e-9})); ok(o["state"] == "INVALID" and o["why"] == ["lines が停止の線の式と違う：" + q], "B lines の違い " + q)
o = blog(lambda L: died(linesx(theta=2)(L))); ok(o["state"] == "FAIL" and "止まった" in o["why"][0] and has(o, "lines が"), "B died は lines の違いより先")
ok(GB(all_(Y.BN))["group"]["G7"] == "未達", "B died と lines の違い：G7")
o = blog(lambda L: upd(5, mass_L=float("nan"))(linesx(theta=2)(L))); ok(o["state"] == "FAIL" and has(o, "lines が"), "B 有限でない数は lines の違いより先")
over = upd(5, stop={**STOP_OK, "theta": 1e-9})
ok(blog(over)["state"] == "FAIL", "B 停止の線の超えだけは FAIL"); ok(blog(lambda L: over(linesx(theta=2)(L)))["state"] == "INVALID", "B 停止の線の超えと lines の違いは INVALID")
blog(linesx(theta=2)); g = GB(all_(Y.BN)); ok(g["runs"][nh]["label"] == "INVALID" and g["group"]["G7"] == Y.AWASE and g["group"]["kono_kumi"] == "判定不能" and nh in g["group"]["to_P"], "B lines の違い：組")
# 決め 4（B）：頭 2 本
A1 = blog(lambda L: L)["a"]
for fn, what in ((lambda L: [L[0]] + L, "lines の前に切れた"), (lambda L: L[:2] + L, "歩 0 の前に切れた")):
    o = blog(fn); ok(o["state"] == "OK" and not o["rare"] and o["a"] == A1 and any("頭が 2 本" in x for x in o["note"]), "B 同じ頭 2 本は 1 本と同じ：" + what)
code, out = opened_b(); ok(code == 0 and js(out).get("group", {}).get("kono_kumi") == "2 本とも線の内", "B 同じ頭 2 本で開く " + out[:200])
def head_x(L): q = json.loads(L[0]); q["head"]["betsu"] = 1; return [json.dumps(q), *L[1:]]
for fn, what in ((lambda L: head_x(L)[:2] + L, "頭の中身が違う"), (lambda L: linesx(theta=2)(L)[:2] + L, "lines の中身が違う"), (lambda L: L[:3] + L[:2] + L[3:], "間に歩の記録"), (lambda L: L[:2]*2 + L, "頭が 3 本")):
    o = blog(fn); ok(o["state"] == "INVALID" and "頭の重なり" in o["rare"] and has(o, "頭が "), "B 寄せない頭：" + what)
    code, out = opened_b(); ok(code == 3 and nh in js(out).get("held", {}) and '"a"' not in out, "B 寄せない頭は開かない：" + what)
o = blog(lambda L: died(L[:2] + L)); ok(o["state"] == "FAIL" and not o["rare"], "B 同じ頭 2 本と died")
o = blog(lambda L: died(head_x(L)[:2] + L)); ok(o["state"] == "FAIL" and o["rare"] == ["頭の重なり"], "B 違う頭 2 本と died も FAIL")
# 決め 7（B）：状態の曲線と y1。480 歩の走りで読みに使うのは 32 の倍数の歩
blog(lambda L: L)
for key, k in (("c1", 129), ("c1", 128), ("y1", 129), ("y1", 128), ("y1", 0)):
    for v in (np.nan, np.inf): o = with_state(nh, k, key, v); ok(o["state"] == "FAIL" and o["cand"] and has(o, "状態の" + ("曲線" if key == "c1" else "y1")), f"B 状態の {key} の {v}：歩 {k}")
ok(with_state(nh, 129, "y1", 0.)["state"] == "OK", "B 有限の y1 は通る")
g = GB(with_state(nh, 129, "y1", np.nan, lambda _: all_(Y.BN))); ok(g["runs"][nh]["label"] == "FAIL（行 2）" and g["group"]["G7"] == "未達", "B 使わない歩の NaN：G7")
code, out = with_state(nh, 129, "c1", np.nan, lambda _: main("B")); ok(code == 0 and "「未達」の候補" in out, "B 状態の NaN は候補に書く")
blog(linesx(theta=2)); ok(with_state(nh, 129, "c1", np.nan)["state"] == "FAIL", "B 状態の NaN は lines の違いより先")
blog(lambda L: L[:200]); ok(with_state(nh, 129, "c1", np.nan)["state"] == "FAIL", "B 終わっていない走りの状態の NaN")
write(nh, head_up=dict(ten=64)); o = with_state(nh, 129, "c1", np.nan); ok(o["state"] == "INVALID" and "ten" in o["why"][0], "B 頭の ten の違いは状態の NaN より先")
write(nh)

print(f"試し {N_OK[0]}、NG {N_OK[1]}"); sys.exit(bool(N_OK[1]))
