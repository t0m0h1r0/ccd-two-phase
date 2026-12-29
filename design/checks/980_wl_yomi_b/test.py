"""作った入力の試し。本物の走りは読まない。test.py（DIR は git から _src に出す）"""
import os, sys, json, math, shutil, subprocess, io, contextlib, hashlib, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); import yomi as Y
VER = "f14db4ffaba82f4ad487ba5900d69b877bec9f41"
SRC, TMP = HERE + "/_src", HERE + "/_shiken"
for d in (SRC, TMP): shutil.rmtree(d, ignore_errors=True); os.makedirs(d)
tar = subprocess.run(["git", "-C", HERE + "/../../..", "archive", "--format=tar", VER + ":design/checks/980_dai"], check=True, capture_output=True).stdout
subprocess.run(["tar", "-x", "-C", SRC], input=tar, check=True)
CREST = os.path.abspath(HERE + "/../../../crest/step")
evalz, ANS, W = Y.shared(SRC, CREST)
N_OK = [0, 0]
def ok(cond, what):
    N_OK[0] += 1
    if not cond: N_OK[1] += 1; print("NG", what)

# ---- 当てはめ：作った a(t) と、独立の解（scipy）----
from scipy.optimize import least_squares
t = Y.TJ[1:]
for i, (C, s) in enumerate([(np.exp(-1j*math.pi/4), -3.5+9.7j), (.8-.5j, -3.0+9.9j), (.7-.8j, -4.1+9.5j)]):
    y = (C*np.exp(s*t)).real; got = Y.fit(y); ok(got is not None and abs(got - s) < 1e-9, f"fit 作った s {i}")
    y2 = y + 1e-4*np.sin(37*t); got = Y.fit(y2)
    f = lambda p: (complex(p[0], p[1])*np.exp(complex(p[2], p[3])*t)).real - y2
    q = least_squares(f, [C.real, C.imag, s.real, s.imag], xtol=1e-15, ftol=1e-15, gtol=1e-15).x
    ok(got is not None and abs(got - complex(q[2], q[3])) < 1e-6, f"fit 独立の解 {i}")
ok(Y.fit((-1.0)**np.arange(15)) is None, "fit 収束しない（交互の符号）")
ok(Y.fit(np.r_[np.nan, np.ones(14)]) is None, "fit NaN")

# ---- 両端の式 ----
ok(Y.two_ends(20, 1.9, 1.)[0] == "間", "補い 1 の例")
ok(Y.two_ends(20, 2.0, 1.)[0] == "間", "d1 = 2F")
for x, want in ((3.5, "合格"), (3.2, "未達")): ok(Y.two_ends(x, 1., 1e-6)[0] == want, f"比 {x}")
F = .01
ok(Y.two_ends(3.3*(1 + 2*F) + 2*F + 1e-9, 1, F)[0] == "合格", "合格の端のすぐ内")
ok(Y.two_ends(3.3*(1 + 2*F) + 2*F - 1e-9, 1, F)[0] == "間", "合格の端のすぐ外")
ok(Y.two_ends(3.3*(1 - 2*F) - 2*F - 1e-9, 1, F)[0] == "未達", "未達の端のすぐ内")
ok(Y.two_ends(3.3*(1 - 2*F) - 2*F + 1e-9, 1, F)[0] == "間", "未達の端のすぐ外")

# ---- 読み（量を直に作る）----
S = complex(-3.51323226, 9.73412177); C0 = np.exp(-1j*math.pi/4)
wave = lambda s=S: (C0*np.exp(s*Y.TJ)).real
base = wave(); shape = np.sin(20*Y.TJ)
def amp_of(M): return 1e-4*(120./M)**2
def mk(ratio=None):
    out = {}
    for n in Y.NAMES:
        _, _, M = Y.msteps(n); a = base + (amp_of(M)*shape if "48" in n else 0)
        out[n] = dict(state="OK", why=[], note=[], tenhyou=[], setting=[], a=list(a), a0=a[0], esum=1e-10, epart=1e-10, area=0.)
    return out
def J(r, s0=1e-11): return Y.judge(r, base, s0)
def seta(r, n, a): r[n].update(a=list(a), a0=a[0])
g = J(mk()); ok(g["group"]["i"] == "判定不能" and "sentence" in g["group"] and not g["group"]["fails"], "全部内でも (イ) は判定不能")
for which, v, want in (("freq", .00034, "内"), ("freq", .00036, "外"), ("decay", .0069, "内"), ("decay", .0071, "外")):
    r = mk(); s = complex(S.real, S.imag*(1 + v)) if which == "freq" else complex(S.real*(1 + v), S.imag)
    seta(r, "W_l_48_2", wave(s)); g = J(r); q = g["runs"]["W_l_48_2"]
    ok(q["line11"][which] == want and (q["label"] == "FAIL（行 4）") == (want == "外"), f"線 11 {which} {v}")
    ok((g["group"]["i"] == "未達") == (want == "外") or g["group"]["i"] == "未達", f"組 {which} {v}")
r = mk(); seta(r, "W_l_48_1", wave(complex(S.real, S.imag*1.001))); ok(J(r)["group"]["i"] == "未達", "答えの角振動数 .1 %")
# 比：Δ1/Δ2 を 3.2 と 3.5
def ratios(k1, k2):
    r = mk(); acc = {"": 0., "_240": 1., "_120": 1. + k2, "_60": 1. + k2 + k2*k1}
    for s, v in acc.items(): seta(r, "W_l_48_2" + s, base + 1e-5*v*shape)
    return r
for k1, k2, w1, w2 in ((3.5, 4, "線の内", "線の内"), (3.2, 4, "FAIL（行 6）", "線の内")):
    u = J(ratios(k1, k2))["units"]; ok(u["10t_pos2_d1d2"]["label"] == w1 and u["10t_pos2_d2d3"]["label"] == w2, f"比 {k1}")
r = ratios(3.2, 3.3); g = J(r); u = g["units"]
ok(u["10t_pos2_d1d2"]["label"] == "FAIL（行 6）" and u["10t_pos2_d2d3"]["label"] == "判定不能（行 5）" and g["group"]["i"] == "未達", "1 つ間・1 つ未達は組が未達")
r = mk(); [r[n].update(esum=1e-5) for n in Y.NAMES]; g = J(r); ok(all(u["label"] == "判定不能（行 5）" for u in g["units"].values()), "Δ <= 2F は間")
ok(J(mk(), s0=1.)["units"]["10t_pos1_d1d2"]["label"] == "判定不能（行 5）" and J(mk(), 0.)["units"]["10t_pos1_d1d2"]["F"] < J(mk(), 1e-11)["units"]["10t_pos1_d1d2"]["F"], "S0 の分")
r = mk(); r["W_l_48_1"]["esum"] = 1e-3; ok(J(r)["units"]["10t_pos1_d1d2"]["label"] == "判定不能（行 5）", "F は 4 本の最大")
# 行 2
r = mk(); seta(r, "W_l_24_1", np.abs(base) + 1e-6); ok(J(r)["runs"]["W_l_24_1"]["label"] == "判定不能（行 2）", "符号が替わらない")
for off, want in ((9e-4, False), (1.1e-3, True)):
    r = mk(); a = base.copy(); a[0] += off; seta(r, "W_l_48_3", a); ok((2 in J(r)["runs"]["W_l_48_3"]["rows"]) == want, f"a(0) {off}")
# 行 5：当てはめが収束しない
r = mk(); seta(r, "W_l_48_3", np.r_[base[0], (-1.0)**np.arange(15)]); g = J(r)
ok(g["runs"]["W_l_48_3"]["label"] == "判定不能（行 5）" and "line11" not in g["runs"]["W_l_48_3"], "当てはめの行 5")
# 60 歩だけ INVALID
r = mk(); r["W_l_48_1_60"].update(state="INVALID", a=None, a0=None, esum=None, epart=None, area=None, why=["止まった"]); g = J(r); u = g["units"]
ok(u["10t_pos1_d1d2"]["label"] == "INVALID" and u["10t_pos1_d2d3"]["label"] == "線の内" and u["10t_pos1_d2d3"]["F_runs"] == 3 and g["group"]["i"] == "判定不能", "60 歩だけ止まった")
r["W_l_48_3"].update(a=list(wave(complex(S.real, S.imag*1.001))), a0=base[0]); ok(J(r)["group"]["i"] == "未達", "INVALID が在っても FAIL なら未達")
# 設定の違う走り
r = mk(); r["W_l_48_1"].update(state="INVALID", setting=["頭の設定が違う"]); seta(r, "W_l_48_1", wave(complex(S.real, S.imag*1.001))); g = J(r)
ok(g["group"]["i"].startswith("語を付けない") and g["runs"]["W_l_48_1"]["line11"]["freq"] == "外", "FAIL が設定の違う走りだけ")
seta(r, "W_l_48_2", wave(complex(S.real, S.imag*1.001))); ok(J(r)["group"]["i"] == "未達", "正しい設定の FAIL は未達")

# ---- 曲線から a（作った曲線）----
def curve_of(nc, ctr, t, extra=0.):
    th = 2*np.pi*np.arange(nc)/nc; z = complex(*ctr) + np.sqrt(Y.R**2 + 2*Y.R*(W.zeta(th, t) + Y.EPS*Y.R*extra*np.cos(3*(th - Y.TH0))))*np.exp(1j*th)
    if nc not in MAT: MAT[nc] = np.stack([evalz(np.eye(nc)[k], np.arange(nc)*1.) for k in range(nc)], 1)
    return np.linalg.solve(MAT[nc], z)
MAT = {}
for j in (0, 7, 15):
    ok(abs(Y.crest(curve_of(256, (.51, .5), Y.TJ[j]), (.51, .5), evalz) - ANS[j]) < 1e-8, f"crest と答え j={j}")
ok(abs(Y.crest(curve_of(32, (.5, .5), 0.), (.5 + .31/48, .5 + .17/48), evalz) - ANS[0]) > 1e-3, "別の位置の中心で読むと合わない")

# ---- ファイルから（作った記録）----
def write(root, n, extra_of=None, head_up=None):
    d = f"{root}/{n}"; os.makedirs(d, exist_ok=True); N, p, M = Y.msteps(n); nc = 2*N//3; ctr = [.5 + x/N for x in Y.SHIFT[p]]
    h = dict(name=n, kind="W", drop="l", pos=p, kazu=None, hyou=Y.HYOU, ten=256, kn=True, U=[0., 0.], N=N, Nc=nc, M=M, r=1000., rL=.001, rH=1., muL=.01, muH=.01, theta=.08,
             NTH=256*nc, WT="mass", WL=.001/1.001, SGM=.1, R=.26, center=ctr, T=.375, tau=.375/M, force=True, load=True, CQ=.01, DEEP=0)
    h["sha256"] = dict(Y.Y_SHA); h["start_sha256"] = hashlib.sha256(np.asarray(curve_of(nc, ctr, 0., 0.), complex).tobytes()).hexdigest(); h.update(head_up or {})
    L = [dict(head=h), dict(lines=dict(curve=1e-9, solve=1e-9, theta=1e-9, map=1e-15), CQ=.01)]
    for k in range(M + 1):
        r = dict(k=k, area=.2, u_rho=1e-3, E=1e-6, mass_L=.2, theta=1e-13, **{x: float("inf") for x in ("st_L", "st_H", "st11_L", "st11_H", "e_L", "e_H")})
        if k: r.update(cells=[0, 0], bad_w=0, kn=dict(dual_s=1e-13, dual_e=1e-13), E_step=dict(visc=1e-12), stop=dict(curve=1e-12, solve=1e-12, theta=1e-13, map=1e-16))
        L.append(dict(rec=r))
    L.append(dict(done=True))
    open(d + "/log", "w").write("".join(json.dumps(q) + "\n" for q in L))
    open(d + "/gate.jsonl", "w").write("".join(json.dumps(dict(k=k)) + "\n" for k in [1, *range(10, M + 1, 10)]))
    prev = None
    for k in range(M + 1):
        if k % (M//15) == 0:
            tt = k*.375/M; prev = curve_of(nc, ctr, tt, (amp_of(M)*math.sin(20*tt)) if N == 48 else 0.)
        np.savez(f"{d}/s_{k:03d}.npz", c1=prev, y1=Y1, cells=np.zeros(2, int))
# ---- 許しの行の偽の main（ファイルだけの git。網の通信は通らない形にする）----
os.environ.update(GIT_CONFIG_GLOBAL=os.devnull, GIT_CONFIG_NOSYSTEM="1", GIT_ALLOW_PROTOCOL="file", GIT_TERMINAL_PROMPT="0",
                  GIT_AUTHOR_NAME="shiken", GIT_AUTHOR_EMAIL="shiken@invalid", GIT_COMMITTER_NAME="shiken", GIT_COMMITTER_EMAIL="shiken@invalid")
UP, GATE = TMP + "/up", TMP + "/gate"
git = lambda d, *a: subprocess.run(["git", "-C", d, *a], check=True, capture_output=True, text=True, stdin=subprocess.DEVNULL, timeout=60).stdout.strip()
os.makedirs(UP + "/docs"); git(UP, "init", "-q", "-b", "main"); assert os.path.realpath(git(UP, "rev-parse", "--show-toplevel")) == os.path.realpath(UP)
def permit(*groups, section="## 未開封の値"):
    open(UP + "/docs/now.md", "w").write(section + "\n\n" + "".join(f"- 許す：{Y.VERSION} {g}\n" for g in groups) + "\n## ほか\n")
    git(UP, "add", "docs/now.md"); git(UP, "commit", "-q", "--allow-empty", "-m", "x")
permit()
git(TMP, "clone", "-q", UP, GATE)
assert git(GATE, "remote", "get-url", "origin") == UP and os.path.realpath(git(GATE, "rev-parse", "--show-toplevel")) == os.path.realpath(GATE)
ROOT = TMP + "/runs"
Y1 = np.linspace(-1., 1., 50)
for n in Y.NAMES: write(ROOT, n)
def s0(name="S0_l_48_1", steps=None, u=1e-11):
    d = f"{TMP}/{name}"; os.makedirs(d, exist_ok=True); tau = 1.8/48**2; M = steps or 1280
    open(d + "/log", "w").write("".join(json.dumps(q) + "\n" for q in [dict(head=dict(name=name, drop="l", tau=tau))] + [dict(rec=dict(k=k, u_rho=u)) for k in range(M + 1)]))
    return d
S0 = s0()
def run(*extra):
    b = io.StringIO()
    with contextlib.redirect_stdout(b): code = Y.main([ROOT, "--dai", SRC, "--crest", CREST, *extra], gate_repo=GATE)
    return code, b.getvalue()
ok(run("--s0", S0, "--open", Y.HYOU)[0] == 3, "許しの行が無いと出さない"); permit("980-Wl-256-dan2")
code, out = run("--s0", S0, "--open", Y.HYOU); g = json.loads(out)
ok(code == 0 and "sentence" in g["group"], "端から端まで：全部内")
if "sentence" not in g["group"]: print(json.dumps({k: (v["label"], v["why"]) for k, v in g["runs"].items()}, ensure_ascii=False), {k: v["label"] for k, v in g["units"].items()})
ok(all(3.9 < u["ratio"] < 4.6 for u in g["units"].values()), "端から端まで：比")
code, out = run(); ok(code == 0 and '"a"' not in out and "F_a" not in out, "開かない時は値を出さない")
ok(run("--open", "0"*64, "--s0", S0)[0] == 3, "紙の SHA が違うと出さない")
ok(run("--open", Y.HYOU)[0] == 3, "s0 を渡さないと止まる")
ok(run("--open", Y.HYOU, "--s0", s0("S0_l_24_1", steps=100))[0] == 3, "S0 が .375 に届かないと止まる")
def one(n="W_l_24_1"): return Y.load(f"{ROOT}/{n}", n, evalz)
def edit(fn, n="W_l_24_1"):
    write(ROOT, n); f = f"{ROOT}/{n}/log"; L = open(f).read().split("\n")[:-1]; L = fn(L); open(f, "w").write("\n".join(L) + "\n"); return one(n)
def upd(k, **kw):
    def fn(L):
        q = json.loads(L[2 + k]); q["rec"].update(kw); L[2 + k] = json.dumps(q); return L
    return fn
o = edit(lambda L: L[:50] + [json.dumps(dict(died=48, why="x"))]); ok(o["state"] == "INVALID" and o["why"][0].startswith("止まった"), "died")
o = edit(lambda L: L[:-1]); ok(o["state"] == "NOTRUN" and o["a"] is None, "done も died も無い")
o = edit(lambda L: L[:50] + [L[50][:40]]); ok(o["state"] == "NOTRUN", "書きかけの行")
o = edit(lambda L: L[:50] + ['{"rec": {"k": 48, "area": NaN, "u_']); ok(o["state"] == "INVALID", "壊れた行の中の NaN")
o = edit(upd(5, kn=dict(dual_s=float("nan"), dual_e=0.))); ok(o["state"] == "INVALID", "NaN の残り")
o = edit(upd(5, mass_L=float("inf"))); ok(o["state"] == "OK" and any("mass_L" in x for x in o["note"]), "線に使わない欄の inf は並べる")
o = edit(upd(0, e_L=float("nan"))); ok(o["state"] == "OK" and o["note"] and not o["why"], "比の欄の NaN は並べるだけ")
o = edit(upd(5, E_step={})); ok(o["state"] == "INVALID", "欄の欠け")
o = edit(upd(5, cells=[1, 0])); ok(o["state"] == "INVALID", "cells")
o = edit(upd(5, stop=dict(curve=1e-3, solve=0., theta=0., map=0.))); ok(o["state"] == "INVALID", "stop が線を超えた")
o = edit(lambda L: L[:10] + L[11:]); ok(o["state"] == "INVALID", "歩の欠け（done あり）")
for up, what, sett in ((dict(ten=64), "ten", True), (dict(hyou="0"*64), "hyou", True), (dict(muL=.02), "muL", True)):
    write(ROOT, "W_l_24_1", head_up=up); o = one(); ok(o["state"] == "INVALID" and bool(o["setting"]) == (what == "muL") and bool(o["tenhyou"]) == (what != "muL") and what in o["why"][0], "頭 " + what)
write(ROOT, "W_l_24_1", head_up=dict(ten=64)); f = ROOT + "/W_l_24_1/log"; L = open(f).read().split("\n")[:50]; open(f, "w").write("\n".join(L + [json.dumps(dict(died=48))]) + "\n")
o = one(); ok("ten" in o["why"][0] and any("止まった" in w for w in o["why"]), "頭の違いを先に書く")
write(ROOT, "W_l_24_1"); os.remove(ROOT + "/W_l_24_1/s_008.npz"); o = one(); ok(o["state"] == "INVALID", "読みに使う状態の欠け")
write(ROOT, "W_l_24_1"); os.remove(ROOT + "/W_l_24_1/s_009.npz"); o = one(); ok(o["state"] == "OK" and o["note"], "使わない状態の欠けは並べる")
write(ROOT, "W_l_24_1"); np.savez(ROOT + "/W_l_24_1/s_008.npz", c1=np.full(16, np.nan+0j), cells=np.zeros(2, int)); ok(one()["state"] == "INVALID", "状態の NaN")
write(ROOT, "W_l_24_1"); os.remove(ROOT + "/W_l_24_1/gate.jsonl"); o = one(); ok(o["state"] == "OK" and o["note"], "門の欠けは書くだけ")
shutil.rmtree(ROOT + "/W_l_24_1"); ok(one()["state"] == "NOTRUN", "記録が無い")
ok(run("--open", Y.HYOU, "--s0", S0)[0] == 3, "NOT RUN が在り --notrun が無いと出さない")
code, out = run("--open", Y.HYOU, "--s0", S0, "--notrun", "W_l_24_1"); ok(code == 0 and json.loads(out)["group"]["i"] == "判定不能", "--notrun で開く")
# ---- 直し（8173613033）の場合 ----
for n in Y.NAMES: write(ROOT, n)
def state(o, want, what): ok(o["state"] == want, what + f" → {o['state']} {o['why'][:2]}")
state(one(), "OK", "無傷（比の欄は Infinity）")
cut = lambda line: (lambda L: L[:50] + [line])
for line, want, what in (('{"rec": {"k": 48, "mass_L": NaN, "u_', "NOTRUN", "線に使わない欄の NaN の切れ"),
                         ('{"rec": {"k": 48, "theta": NaN, "u_', "NOTRUN", "stop の外の theta の NaN の切れ"),
                         ('{"rec": {"k": 48, "stop": {"theta": NaN, "ma', "INVALID", "stop.theta の NaN の切れ"),
                         ('{"rec": {"k": 48, "kn": {"dual_s": Infinity', "INVALID", "dual_s の切れ"),
                         ('_s": NaN, "du', "NOTRUN", "欄の決まらない切れ端"),
                         ('{"done": tr', "NOTRUN", "書きかけの done")):
    state(edit(cut(line)), want, what)
state(edit(lambda L: L[:-1] + ['{"done": tr']), "NOTRUN", "記録はそろい done だけ書きかけ")
state(edit(upd(5, mass_L=float("nan"))), "OK", "mass_L の NaN は並べる")
state(edit(upd(5, area=float("nan"))), "INVALID", "area の NaN")
state(edit(upd(5, stop=dict(curve=float("nan"), solve=0., theta=0., map=0.))), "INVALID", "stop.curve の NaN")
nod = lambda f: (lambda L: f(L)[:-1])
state(edit(nod(upd(5, cells=[1, 0]))), "INVALID", "done の無い cells")
edit(lambda L: L[:-1]); np.savez(ROOT + "/W_l_24_1/s_009.npz", c1=np.ones(16, complex), cells=np.array([1, 0])); state(one(), "INVALID", "done の無い状態の cells の食い違い")
state(edit(lambda L: L[1:]), "INVALID", "頭が無く done 在り")
state(edit(lambda L: ['{"head": {"na'] + L[1:]), "INVALID", "頭が壊れて done 在り")
state(edit(lambda L: L[1:-1]), "NOTRUN", "頭が無く done 無し")
state(edit(lambda L: L + [L[-1]]), "INVALID", "done が 2 つ")
state(edit(lambda L: L + ['{"nazo": 1}']), "INVALID", "done の後の知らない行")
o = edit(nod(upd(5, stop=dict(curve=1e-3, solve=0., theta=0., map=0.)))); ok(o["state"] == "NOTRUN" and any("stop が線" in x for x in o["note"]), "切れた走りの停止の線の超えは並べる")
edit(lambda L: L[:50]); os.remove(ROOT + "/W_l_24_1/gate.jsonl")
o = one(); ok(o["state"] == "NOTRUN" and any("門の行" in x for x in o["note"]), "切れた走りの門の欠けは並べる")
write(ROOT, "W_l_24_1")
def all_(): return Y.cross({n: Y.load(f"{ROOT}/{n}", n, evalz) for n in Y.NAMES})
# died でも読めた量の線の内外は並べる
f = ROOT + "/W_l_48_2/log"; L = open(f).read().split("\n")[:-2]; open(f, "w").write("\n".join(L + [json.dumps(dict(died=480, why="x"))]) + "\n")
q = Y.judge(all_(), ANS, 1e-11)["runs"]["W_l_48_2"]; ok(q["label"] == "INVALID" and "line11" in q, "died の走りの線の内外")
write(ROOT, "W_l_48_2")
# 始めの状態と台本の SHA
ok(all(r["state"] == "OK" for r in all_().values()), "無傷の 14 本は SHA の違いが無い")
write(ROOT, "W_l_24_1", head_up=dict(start_sha256="0"*64)); o = all_()["W_l_24_1"]; ok(o["state"] == "INVALID" and bool(o.get("sha_differs")), "始めの状態の SHA（頭と s_000）")
write(ROOT, "W_l_24_1", head_up=dict(sha256={"run980.py": "y"})); r = all_(); g = Y.judge(r, ANS, 1e-11)["group"]
ok(r["W_l_24_1"]["state"] == "INVALID" and r["W_l_36_1"]["state"] == "OK" and g["setting_differs"] == ["W_l_24_1"] and g["i"].startswith("語を付けない"), "台本の SHA の違い")
write(ROOT, "W_l_24_1", head_up=dict(hyou="0"*64)); g = Y.judge(all_(), ANS, 1e-11)["group"]; ok(g["i"] == "判定不能" and g["tenhyou_differs"] == ["W_l_24_1"], "hyou だけの違いは判定不能")
write(ROOT, "W_l_24_1")
# 行 2 の走りを使う単位
r = mk(); seta(r, "W_l_48_2_60", np.abs(base) + 1e-6); g = J(r); u = g["units"]["10t_pos2_d1d2"]
ok(u["label"] in ("線の内", "FAIL（行 6）", "判定不能（行 5）") and u["row2_runs"] == ["W_l_48_2_60"] and "10t_pos2_d1d2" in g["group"]["row2_units"] and "sentence" not in g["group"], "行 2 の単位は別に読む")
r = ratios(3.2, 4); r["W_l_48_2"].update(a0=base[0] + .01); g = J(r); ok(g["units"]["10t_pos2_d1d2"]["label"] == "FAIL（行 6）" and g["group"]["i"] == "未達", "行 2 の走りが在っても単位の FAIL は未達")
# 読めない走りの F
for part, want in ((1e-10, "線の内"), (1e-3, "語を付けない（P 統括へ）")):
    r = mk(); r["W_l_48_1_60"].update(state="INVALID", a=None, a0=None, esum=None, epart=part)
    u = J(r)["units"]["10t_pos1_d2d3"]; ok(u["label"] == want and ("F_with_unread" in u) == (part == 1e-3), f"読めない走りの F {part}")
# ---- 台本の SHA は Y の定数（8174091878）----
def blob(p): return hashlib.sha256(subprocess.run(["git", "-C", HERE + "/../../..", "show", f"{VER}:{p}"], check=True, capture_output=True).stdout).hexdigest()
paths = {k: ("design/checks/980_dai/" if "980" in k or k == "start145.py" else "crest/step/") + ("setups/stop_tau_h4/" if k == "stop.py" else "") + k for k in Y.Y_SHA}
ok(Y.Y_COMMIT == VER and len(Y.Y_SHA) == 17 and all(blob(p) == Y.Y_SHA[k] for k, p in paths.items()), "定数は Y の中身")
ok(Y.Y_SHA["run980.py"] == "62607adc174418176d7c6523fa6128b56f0e8851469680e52d1ce4e8861d136a", "run980 の SHA")
other = {**Y.Y_SHA, "run980.py": "0"*64}
def sha_case(off, fail=None, head=None):
    for n in Y.NAMES: write(ROOT, n, head_up=(head or dict(sha256=other)) if n in off else None)
    r = all_()
    if fail: a = list(wave(complex(S.real, S.imag*1.001))); r[fail].update(a=a, a0=a[0])
    return r, Y.judge(r, ANS, 1e-11)
NOWORD = "語を付けない（P 統括へ）"
r, g = sha_case([]); ok(not g["group"]["sha_differs"] and g["group"]["i"] == "判定不能" and all(x["state"] == "OK" for x in r.values()), "全部 Y")
for off, what in (([Y.NAMES[13]], "1 本だけ違う"), (Y.NAMES, "全部そろって違う"), (Y.NAMES[::2], "半々"), (Y.NAMES[1:], "Y は 1 本だけ")):
    r, g = sha_case(off); G = g["group"]
    ok(sorted(G["sha_differs"]) == sorted(off) and G["i"] == G["G4"] == NOWORD and "sentence" not in G, what)
    ok(all((r[n]["state"] == "INVALID") == (n in off) for n in Y.NAMES) and all(g["runs"][n]["sha256"]["run980.py"] == (other if n in off else Y.Y_SHA)["run980.py"] for n in Y.NAMES), what + "：走りの札と SHA の並び")
    ok(all("line11" in g["runs"][n] for n in Y.LINE11) and all("inout" in u for u in g["units"].values()), what + "：線の内外を並べる")
r, g = sha_case([Y.NAMES[0]], fail="W_l_48_2"); ok(g["group"]["i"] == NOWORD and "W_l_48_2" in g["group"]["fails"], "Y の走りに FAIL が在っても組の語を付けない")
r, g = sha_case([]); a = list(wave(complex(S.real, S.imag*1.001))); r["W_l_48_2"].update(a=a, a0=a[0]); ok(Y.judge(r, ANS, 1e-11)["group"]["i"] == "未達", "全部 Y の FAIL は未達")
r, g = sha_case(["W_l_48_1"], head=dict(sha256={k: v for k, v in Y.Y_SHA.items() if k != "theta.py"})); ok(r["W_l_48_1"]["state"] == "INVALID" and g["group"]["i"] == NOWORD, "SHA の欄の欠け")
# 始めの状態の SHA：同じ格子・位置で違えば、その組の全部を選ばない
def start_case(off):
    for n in Y.NAMES: write(ROOT, n)
    r = {n: Y.load(f"{ROOT}/{n}", n, evalz) for n in Y.NAMES}
    for n in off: r[n]["start"] = r[n]["start0"] = "0"*64
    Y.cross(r); return r, Y.judge(r, ANS, 1e-11)["group"]
four = [n for n in Y.NAMES if n.startswith("W_l_48_2")]
for off, what in ((four[:1], "1 本だけ"), (four[:2], "半々"), (four[:3], "3 本")):
    r, G = start_case(off); ok(sorted(G["sha_differs"]) == sorted(four) and G["i"] == NOWORD and all((r[n]["state"] == "INVALID") == (n in four) for n in Y.NAMES), "始めの状態 " + what)
# ---- 途中で切れた走り（8174091878）と、始めの状態の SHA（8184284558）----
def cut_off(n, paused, up=None):
    write(ROOT, n, head_up=up); f = f"{ROOT}/{n}/log"; L = open(f).read().split("\n")[:50]
    if paused: L.append(json.dumps(dict(paused=47)))
    open(f, "w").write("\n".join(L) + "\n")
for n in Y.NAMES: write(ROOT, n)
for paused, what in ((False, "切れ"), (True, "paused")):
    cut_off("W_l_48_2", paused); ok(all_()["W_l_48_2"]["state"] == "NOTRUN", f"Y の版の{what}は NOT RUN")
    cut_off("W_l_48_2", paused, dict(sha256=other)); r = all_(); G = Y.judge(r, ANS, 1e-11)["group"]
    ok(r["W_l_48_2"]["state"] == "INVALID" and "台本の SHA" in r["W_l_48_2"]["why"][0] and G["i"] == NOWORD and list(G["sha_differs"]) == ["W_l_48_2"], f"違う版の{what}は INVALID")
    cut_off("W_l_48_2", paused, dict(start_sha256="1"*64)); r = all_(); G = Y.judge(r, ANS, 1e-11)["group"]
    ok(all(r[n]["state"] == "INVALID" for n in four) and sorted(G["sha_differs"]) == sorted(four) and G["i"] == NOWORD, f"始めの状態の違う{what}：位置の全部が INVALID")
    write(ROOT, "W_l_48_2")
r = all_(); ok(all(x["state"] == "OK" for x in r.values()), "戻すと全部 OK")
write(ROOT, "W_l_48_2_60", head_up=dict(start_sha256="1"*64)); r = all_(); why = r["W_l_48_2"]["why"][0]
ok("1"*64 in why and "W_l_48_2_60 の頭" in why and r["W_l_48_2"]["start"] in why and r["W_l_48_1"]["state"] == "OK" and r["W_l_24_1"]["state"] == "OK", "SHA の値と走りを添え、ほかの位置は読む")
write(ROOT, "W_l_48_2_60")
np.savez(ROOT + "/W_l_48_2/s_000.npz", c1=np.ones(32, complex), y1=Y1, cells=np.zeros(2, int)); r = all_(); ok(all(r[n]["state"] == "INVALID" for n in four), "s_000 の中身だけが違う")
write(ROOT, "W_l_48_2"); shutil.rmtree(ROOT + "/W_l_48_2"); write(ROOT, "W_l_48_2_60", head_up=dict(start_sha256="1"*64)); r = all_()
ok(r["W_l_48_2"]["state"] == "NOTRUN" and r["W_l_48_2_120"]["state"] == "INVALID", "記録の無い走りは NOT RUN のまま")
write(ROOT, "W_l_48_2"); write(ROOT, "W_l_48_2_60")
# ---- 段 2：始めの速度、語の字 ----
for n in Y.NAMES: write(ROOT, n)
def vel(n, y1):
    f = f"{ROOT}/{n}/s_000.npz"
    with np.load(f) as z: keep = {k: z[k] for k in z.files if k != "y1"}
    np.savez(f, **keep, **({} if y1 is None else dict(y1=y1)))
r = all_(); ok(all(x["state"] == "OK" for x in r.values()) and len({x["vel0"] for x in r.values()}) == 1, "速度が同じなら全部 OK")
Y2 = Y1.copy(); Y2[7] += 1e-6
vel("W_l_48_2_120", Y2); r = all_(); g = Y.judge(r, ANS, 1e-11); G = g["group"]
ok(all(r[n]["state"] == "INVALID" for n in four) and sorted(G["sha_differs"]) == sorted(four) and G["i"] == G["G4"] == NOWORD and "sentence" not in G, "速度の違いで位置の全部が INVALID")
ok(r["W_l_48_1"]["state"] == "OK" and r["W_l_48_3"]["state"] == "OK" and g["units"]["10t_pos1_d1d2"]["label"] == "線の内", "ほかの位置は読む")
ok("始めの速度" in r["W_l_48_2"]["why"][0] and "W_l_48_2_60・W_l_48_2_120 = " in r["W_l_48_2"]["why"][0]
   and "line11" in g["runs"]["W_l_48_2"] and g["runs"]["W_l_48_2_120"]["y1_sha256"] == r["W_l_48_2_120"]["vel0"], "違いを並べ、線の内外も並べる")
a = list(wave(complex(S.real, S.imag*1.001))); r["W_l_48_1"].update(a=a, a0=a[0]); G = Y.judge(r, ANS, 1e-11)["group"]; ok(G["i"] == NOWORD and "W_l_48_1" in G["fails"], "ほかの位置の FAIL が在っても組の語なし")
cut_off("W_l_48_2_60", True); vel("W_l_48_2_60", Y2); vel("W_l_48_2_120", Y1); r = all_(); ok(r["W_l_48_2_60"]["state"] == "INVALID" and r["W_l_48_2"]["state"] == "INVALID", "切れた走りの速度の違い")
write(ROOT, "W_l_48_2_60"); vel("W_l_48_2_120", None); o = one("W_l_48_2_120"); ok(o["state"] == "INVALID" and any("y1" in w for w in o["why"]), "done の走りに速度が無い")
write(ROOT, "W_l_48_2_120")
r = ratios(3.2, 4); g = J(r); ok(g["units"]["10t_pos2_d1d2"]["sentence"] == "格子 48 で、時間 2 次と合わない" and "sentence" not in g["units"]["10t_pos2_d2d3"] and g["group"]["koumoku16"] == "判定不能", "行 6 の字と項目 16")
permit("980-Wl-256-dan2"); vel("W_l_48_3_240", Y2); code, out = run("--open", Y.HYOU, "--s0", S0); g = json.loads(out) if code == 0 else {}
ok(code == 0 and len(g["runs"]) == 14 and g["group"]["i"] == NOWORD and sum(q["state"] == "INVALID" for q in g["runs"].values()) == 4, "段 2 を端から端まで")
write(ROOT, "W_l_48_3_240")
# ---- 始めの速度の幅（8189024269）----
for n in Y.NAMES: write(ROOT, n)
def vcase(base_y, other_y):
    for n in four: vel(n, base_y)
    vel("W_l_48_2_120", other_y); r = all_(); G = Y.judge(r, ANS, 1e-11)["group"]
    d = {(a, b): x for a, b, x in G["y1_diff"]}; return r, G, d
def bump(y, x): z = y.copy(); z[25] += x; return z
big, small = 100*Y1, 1e-3*Y1
for base_y, x, same, what in ((Y1, 0., True, "バイトが同じ"), (Y1, 2.3e-16, True, "丸めの差"), (Y1, .9e-10, True, "幅のすぐ内"), (Y1, 1.1e-10, False, "幅のすぐ外"),
                              (big, .9e-8, True, "大きい y1 の内"), (big, 1.1e-8, False, "大きい y1 の外"), (small, .9e-10, True, "小さい y1 は 1 で割る：内"), (small, 1.1e-10, False, "小さい y1：外")):
    r, G, d = vcase(base_y, bump(base_y, x))
    ok(all((r[n]["state"] == "OK") == same for n in four) and bool(G["sha_differs"]) != same and (G["i"] == NOWORD) != same, "速度 " + what)
    got = d[("W_l_48_2_60", "W_l_48_2_120")]; ok(len(G["y1_diff"]) == 18 and (got == 0.) == (x == 0.) and (got <= 1e-10) == same, "差を並べる " + what)
for other_y, what in ((Y1[:-1], "形が違う"), (bump(Y1, np.nan), "NaN")):
    r, G, d = vcase(Y1, other_y); ok(all(r[n]["state"] == "INVALID" for n in four) and G["i"] == NOWORD and r["W_l_48_1"]["state"] == "OK", "速度 " + what)
for n in four: vel(n, Y1)
vel("W_l_48_2_60", bump(Y1, -.7e-10)); vel("W_l_48_2", bump(Y1, .7e-10)); r = all_(); ok(all(r[n]["state"] == "INVALID" for n in four), "基準とは幅の内でも、超える対が在る")
for n in four: write(ROOT, n)
# ---- 段 2 の寄せ（8190287283）----
for n in Y.NAMES: write(ROOT, n)
def one1(n="W_l_24_1"): return Y.load(f"{ROOT}/{n}", n, evalz, 1)
for key in ("E", "kin_U", "umax_L", "umax_H", "u_rho", "drop", "kn.drop"):
    for k in (0, 5):
        if key == "kn.drop" and k == 0: continue
        up = dict(kn=dict(dual_s=1e-13, dual_e=1e-13, drop=float("nan"))) if key == "kn.drop" else {key: float("nan")}
        o2 = edit(upd(k, **up)); ok(o2["state"] == "INVALID" and any(key in w for w in o2["why"]) and one1()["state"] == "OK", f"段 2 は INVALID、段 1 は前のまま：歩 {k} の {key}")
for line, what in (('{"rec": {"k": 48, "E": NaN, "u_', "E"), ('{"rec": {"k": 48, "umax_H": Infinity, "u_', "umax_H")):
    o2 = edit(cut(line)); ok(o2["state"] == "INVALID" and one1()["state"] == "NOTRUN", "壊れた行の " + what)
write(ROOT, "W_l_24_1")
# 子：log が空の走り。寅：切れた走りは、違いで INVALID になっても名指すまで開かない
permit("980-Wl-256-dan2")
def opened(*extra): return run("--open", Y.HYOU, "--s0", S0, *extra)
for how, what in ((lambda: open(ROOT + "/W_l_48_2/log", "w").close(), "子：log が空"), (lambda: cut_off("W_l_48_2", False), "切れ"), (lambda: cut_off("W_l_48_2", True), "paused")):
    write(ROOT, "W_l_48_2"); how(); vel("W_l_48_2_60", bump(Y1, 1e-6))
    ok(opened()[0] == 3, "寅（速度）" + what + "：名指さないと開かない")
    code, out = opened("--notrun", "W_l_48_2"); g = json.loads(out) if code == 0 else {}
    ok(code == 0 and g["runs"]["W_l_48_2"]["state"] == "INVALID" and g["group"]["i"] == NOWORD, "寅（速度）" + what + "：名指すと開き INVALID")
    vel("W_l_48_2_60", Y1); write(ROOT, "W_l_48_2_60", head_up=dict(start_sha256="1"*64)); ok(opened()[0] == 3, "寅（曲線）" + what)
    write(ROOT, "W_l_48_2_60")
cut_off("W_l_48_2", False, dict(sha256=other)); ok(opened()[0] == 3 and opened("--notrun", "W_l_48_2")[0] == 0, "違う版の切れた走りも名指すまで開かない")
write(ROOT, "W_l_48_2")
# 開かない呼び方は差の値を出さない
vel("W_l_48_2_60", bump(Y1, 1e-6)); code, out = run(); brief = json.loads(out)
ok(code == 0 and brief["W_l_48_2"]["state"] == "INVALID" and "W_l_48_2_60・W_l_48_2_120" in out and "e-0" not in out and "y1_diff" not in out, "--open 無しは差の値を出さない")
code, out = opened(); ok(code == 0 and "1.000e-06" in out, "--open では差を出す")
vel("W_l_48_2_60", Y1)
# 段 1 の出しは 3e9e99ca と同じ
import importlib.util
os.makedirs(TMP + "/mae/a/b/c"); old_src = subprocess.run(["git", "-C", HERE + "/../../..", "-c", "safe.directory=*", "show", "3e9e99ca25c7ec7948a5a05af7d481b55c5bf9c9:design/checks/980_wl_yomi_b/yomi.py"], check=True, capture_output=True, env={**os.environ, "GIT_CONFIG_GLOBAL": os.devnull}).stdout
open(TMP + "/mae/a/b/c/mae.py", "wb").write(old_src); os.makedirs(TMP + "/mae/tools/ops"); shutil.copy(HERE + "/../../../tools/ops/open_gate.py", TMP + "/mae/tools/ops/open_gate.py")
spec = importlib.util.spec_from_file_location("mae", TMP + "/mae/a/b/c/mae.py"); M0 = importlib.util.module_from_spec(spec); spec.loader.exec_module(M0)
def both(*extra):
    res = []
    for mod in (Y, M0):
        b = io.StringIO()
        with contextlib.redirect_stdout(b): code = mod.main([ROOT, "--dai", SRC, "--crest", CREST, "--dan", "1", *extra], gate_repo=GATE)
        res.append((code, b.getvalue()))
    return res
permit("980-Wl-256-dan1")
for n in Y.NAMES[:2]: write(ROOT, n)
forms = [("無傷", lambda: None), ("u_rho の NaN", lambda: edit(upd(5, u_rho=float("nan")))), ("E の NaN の切れ", lambda: edit(cut('{"rec": {"k": 48, "E": NaN, "u_'))), ("切れ", lambda: cut_off("W_l_24_1", False)),
         ("違う版の切れ", lambda: cut_off("W_l_24_1", True, dict(sha256=other))), ("始めが違う切れ", lambda: cut_off("W_l_24_1", False, dict(start_sha256="1"*64))), ("area の NaN", lambda: edit(upd(5, area=float("nan"))))]
for what, how in forms:
    write(ROOT, "W_l_24_1"); how()
    for extra in ((), ("--open", Y.HYOU), ("--open", Y.HYOU, "--notrun", "W_l_24_1")):
        new, old = both(*extra); ok(new == old, f"段 1 は前と同じ：{what} {extra[2:] if len(extra) > 2 else len(extra)}")
for n in Y.NAMES[:2]: write(ROOT, n)
# 段 1 は S0 無しで、48 の記録が無くても読む
permit("980-Wl-256-dan1")
for n in Y.NAMES[2:]: shutil.rmtree(f"{ROOT}/{n}")
code, out = run("--dan", "1", "--open", Y.HYOU); g = json.loads(out) if code == 0 else {}
ok(code == 0 and sorted(g["runs"]) == Y.NAMES[:2] and "F_a" not in out and "units" not in g and "E" in g["runs"]["W_l_24_1"], "段 1 だけ")
ok(run("--open", Y.HYOU, "--s0", S0)[0] == 3, "段 1 の行で段 2 は開かない")
permit(); ok(run("--dan", "1", "--open", Y.HYOU)[0] == 3, "許しの行が無い")
permit("980-Wl-256-dan1", section="## ほかの節"); ok(run("--dan", "1", "--open", Y.HYOU)[0] == 3, "節の外の行")
ok(run("--dan", "1")[0] == 0, "開かない時は許しの行を見ない")
shutil.rmtree(TMP); shutil.rmtree(SRC)
print(f"試し {N_OK[0]}、NG {N_OK[1]}"); sys.exit(bool(N_OK[1]))
