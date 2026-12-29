"""作った入力の試し。本物の走りは読まない。test.py（DIR は git から _src に出す）"""
import os, sys, json, math, shutil, subprocess, io, contextlib, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); import yomi as Y
VER = "1ac5b3661cbaa6545c041132f07030537a9f6276"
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
        out[n] = dict(state="OK", why=[], note=[], setting=[], a=list(a), a0=a[0], esum=1e-10, area=0.)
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
r = mk(); r["W_l_48_1_60"].update(state="INVALID", a=None, a0=None, esum=None, area=None, why=["止まった"]); g = J(r); u = g["units"]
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
    h.update(head_up or {})
    L = [dict(head=h), dict(lines=dict(curve=1e-9, solve=1e-9, theta=1e-9, map=1e-15), CQ=.01)]
    for k in range(M + 1):
        r = dict(k=k, area=.2, u_rho=1e-3, E=1e-6)
        if k: r.update(cells=[0, 0], bad_w=0, kn=dict(dual_s=1e-13, dual_e=1e-13), E_step=dict(visc=1e-12), stop=dict(curve=1e-12, solve=1e-12, theta=1e-13, map=1e-16))
        L.append(dict(rec=r))
    L.append(dict(done=True))
    open(d + "/log", "w").write("".join(json.dumps(q) + "\n" for q in L))
    open(d + "/gate.jsonl", "w").write("".join(json.dumps(dict(k=k)) + "\n" for k in [1, *range(10, M + 1, 10)]))
    prev = None
    for k in range(M + 1):
        if k % (M//15) == 0:
            tt = k*.375/M; prev = curve_of(nc, ctr, tt, (amp_of(M)*math.sin(20*tt)) if N == 48 else 0.)
        np.savez(f"{d}/s_{k:03d}.npz", c1=prev, cells=np.zeros(2, int))
ROOT = TMP + "/runs"
for n in Y.NAMES: write(ROOT, n)
def s0(name="S0_l_48_1", steps=None, u=1e-11):
    d = f"{TMP}/{name}"; os.makedirs(d, exist_ok=True); tau = 1.8/48**2; M = steps or 1280
    open(d + "/log", "w").write("".join(json.dumps(q) + "\n" for q in [dict(head=dict(name=name, drop="l", tau=tau))] + [dict(rec=dict(k=k, u_rho=u)) for k in range(M + 1)]))
    return d
S0 = s0()
def run(*extra):
    b = io.StringIO()
    with contextlib.redirect_stdout(b): code = Y.main([ROOT, "--dai", SRC, "--crest", CREST, *extra])
    return code, b.getvalue()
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
o = edit(upd(5, u_rho=float("inf"))); ok(o["state"] == "INVALID", "inf の u_rho")
o = edit(upd(0, e_L=float("nan"))); ok(o["state"] == "OK" and o["note"], "比の欄の NaN は並べるだけ")
o = edit(upd(5, E_step={})); ok(o["state"] == "INVALID", "欄の欠け")
o = edit(upd(5, cells=[1, 0])); ok(o["state"] == "INVALID", "cells")
o = edit(upd(5, stop=dict(curve=1e-3, solve=0., theta=0., map=0.))); ok(o["state"] == "INVALID", "stop が線を超えた")
o = edit(lambda L: L[:10] + L[11:]); ok(o["state"] == "INVALID", "歩の欠け（done あり）")
for up, what, sett in ((dict(ten=64), "ten", True), (dict(hyou="0"*64), "hyou", True), (dict(muL=.02), "muL", True)):
    write(ROOT, "W_l_24_1", head_up=up); o = one(); ok(o["state"] == "INVALID" and bool(o["setting"]) == sett and what in o["why"][0], "頭 " + what)
write(ROOT, "W_l_24_1", head_up=dict(ten=64)); f = ROOT + "/W_l_24_1/log"; L = open(f).read().split("\n")[:50]; open(f, "w").write("\n".join(L + [json.dumps(dict(died=48))]) + "\n")
o = one(); ok("ten" in o["why"][0] and any("止まった" in w for w in o["why"]), "頭の違いを先に書く")
write(ROOT, "W_l_24_1"); os.remove(ROOT + "/W_l_24_1/s_008.npz"); o = one(); ok(o["state"] == "INVALID", "読みに使う状態の欠け")
write(ROOT, "W_l_24_1"); os.remove(ROOT + "/W_l_24_1/s_009.npz"); o = one(); ok(o["state"] == "OK" and o["note"], "使わない状態の欠けは並べる")
write(ROOT, "W_l_24_1"); np.savez(ROOT + "/W_l_24_1/s_008.npz", c1=np.full(16, np.nan+0j), cells=np.zeros(2, int)); ok(one()["state"] == "INVALID", "状態の NaN")
write(ROOT, "W_l_24_1"); os.remove(ROOT + "/W_l_24_1/gate.jsonl"); o = one(); ok(o["state"] == "OK" and o["note"], "門の欠けは書くだけ")
shutil.rmtree(ROOT + "/W_l_24_1"); ok(one()["state"] == "NOTRUN", "記録が無い")
ok(run("--open", Y.HYOU, "--s0", S0)[0] == 3, "NOT RUN が在り --notrun が無いと出さない")
code, out = run("--open", Y.HYOU, "--s0", S0, "--notrun", "W_l_24_1"); ok(code == 0 and json.loads(out)["group"]["i"] == "判定不能", "--notrun で開く")
shutil.rmtree(TMP); shutil.rmtree(SRC)
print(f"試し {N_OK[0]}、NG {N_OK[1]}"); sys.exit(bool(N_OK[1]))
