"""作った記録（run980.py f14db4ff の字の形）を書く側。読む台本 a・b の関数を使わない。"""
import os, sys, json, math, hashlib, numpy as np
KI = os.environ["WL_KI"]; sys.path[:0] = [KI + "/crest/step", KI + "/design/checks/980_dai"]
from curve import evalz
import nami980, kotei980
R, EPS, TH0, GAM, T = .26, .02, .1, .1, .375
HYOU = hashlib.sha256(b"").hexdigest()      # 呼ぶ側が入れ替える
KZ = kotei980.Kazu(); W = nami980.Nami(48, R, EPS, .001, 1., .01, GAM, 40., (.33, .49), 9, (.5, .5))
TJ = np.arange(16)/40.; ANS = np.array([W.answer(t) for t in TJ])
_g, _w = np.polynomial.legendre.leggauss(40)
def hakaru(c, z0):
    """a を測る 3 つ目の書き方：atan2 の増えを使わず Im(z'/z) で。片ごと 40 点"""
    n = len(c); s = (np.arange(n)[:, None] + (_g + 1)/2).ravel(); w = np.tile(_w/2, n); z = evalz(c, s) - z0; d = evalz(c, s, 1)
    return float((w*np.abs(z)*np.cos(3*(np.angle(z) - TH0))*(d/z).imag).sum()/(math.pi*R*EPS))
_M = {}
# run980.py の files と同じ 17 個（名は頭と同じ基の名）
F17 = ["design/checks/980_dai/" + f for f in ("run980.py", "kotei980.json", "start145.py", "kotei980.py", "mondai980.py", "nami980.py", "kn980.py")] + ["crest/step/setups/stop_tau_h4/stop.py"] + ["crest/step/" + f for f in ("fastA.py", "fastpy.py", "r3t.py", "r3o2.py", "r3r_d.py", "r2space.py", "r2move.py", "r3g.py", "theta.py")]
SHA17 = {os.path.basename(f): hashlib.sha256(open(f"{KI}/{f}", "rb").read()).hexdigest() for f in F17}; assert len(SHA17) == 17
def tooru(z):
    n = len(z)
    if n not in _M: _M[n] = np.linalg.inv(np.stack([evalz(np.eye(n)[k], np.arange(n)*1.) for k in range(n)], 1))
    return _M[n] @ z
def kyokusen(n, z0, a, t):
    nc = 2*n//3; th = 2*np.pi*np.arange(nc)/nc; x = a - W.answer(t)
    for _ in range(12):
        c = tooru(z0 + np.sqrt(R*R + 2*R*(W.zeta(th, t) + EPS*R*x*np.cos(3*(th - TH0))))*np.exp(1j*th)); d = a - hakaru(c, z0)
        if abs(d) < 2e-15: break
        x += d
    return c
def bunkai(name): k, d, n, p, st = kotei980.parse(name); b = KZ.bussei(name); return n, p, b["M"], b
def atama(name):
    n, p, M, b = bunkai(name); ctr = .5 + np.array(KZ["kyotsu.ichi"][p])/n; sh = lambda f: hashlib.sha256(open(f"{KI}/design/checks/980_dai/{f}", "rb").read()).hexdigest()
    return dict(name=name, kind="W", drop="l", pos=p, kazu=None, hyou=HYOU, notes={}, ten=b["ten"], kn=True, U=[0., 0.], N=n, Nc=2*n//3, M=M, r=float(repr(b["rH"]/b["rL"])), rL=b["rL"], rH=b["rH"], muL=b["muL"], muH=b["muH"], theta=.08, NTH=b["ten"]*(2*n//3), WT="mass", WL=b["rL"]/(b["rL"] + b["rH"]), SGM=b["gamma"], R=R, center=ctr.tolist(), T=b["T"], tau=b["T"]/M, force=True, load=True, CQ=.01, DEEP=0, start_sha256=None, sha256=dict(SHA17))
def hi0(x):
    """r3o2.py の meas・stage の比の式（91・80 行）を、相手の流れ 0 で：書かれる値そのもの"""
    w = np.array([.3, .7]); u = np.array([1., 2.]); a = 0*u + 0.
    with np.errstate(all="ignore"): return float(np.sqrt(w @ ((u - x*a)**2)/(w @ (a**2))))
def kiroku(name, dual=1e-16, st=True):
    """log の行（dict の並び）。st=False：st_*・st11_* の 4 欄を書かない（実の記録には在る）"""
    n, p, M, b = bunkai(name); tau = b["T"]/M; h = atama(name); u = .01*tau/n**4; LI = dict(curve=min(1e-13*R, u), solve=u, theta=u/(math.sqrt(2*math.pi*R)*2), map=min(8.9e-16, u)); INF = hi0(1.); assert math.isinf(INF)
    m = lambda k: dict(e_L=INF, mass_L=math.pi*R*R*(1 + 1e-14*(k % 5)), e_H=INF, mass_H=1 - math.pi*R*R, e_G=1e-6, E=3e-4, mom=[1e-9, -1e-9], area=math.pi*R*R*(1 + 1e-14*(k % 5)), sat=1e-16, umax_L=.01, dumax_L=.01, umax_H=.01, dumax_H=.01, u_rho=.004, kin_U=1e-5, surf_U=1e-5, n_own=20000, dG=1e-7, dw_L=1e-4, dw_H=1e-4)
    L = [dict(head=h), dict(lines=LI, CQ=.01), dict(rec=dict(k=0, **m(0)))]
    for k in range(1, M + 1):
        r = dict(k=k, cells=[0, 0], stop=dict(map=4e-16, curve_it=[1e-9, 1e-15], solve=u*.3, curve=LI["curve"]*.2, theta_it=[[1e-9, 1e-17], [1e-9, 1e-17]], theta=LI["theta"]*1e-4), **m(k), kn=dict(work_s=1e-20, work_e=1e-20, dual_s=dual, dual_e=dual/2, abs_work_s=1e-19, abs_work_e=1e-19, drop=1e-12, dA=0., mu=1., L0=1.63, L1=1.63, sg=.1, before=3e-4, after=3e-4, abs_visc=1e-6, abs_force=1e-6, n_pts=9000, n_curve=300, ndof=[900, 900], secs=.03, cpu=.03, rss_up_GB=0.), s_n=.01, s_ref=.1, o_n=0., o_ref=0., o_dev=0., leak_L=dict(l=1e-9, Lam=1e-9), leak_mean=1e-12, leak_K=1e-9)
        if st: r.update(st_L=hi0(1.), st11_L=hi0(1.1), st_H=hi0(1.), st11_H=hi0(1.1))
        r.update(st_K=.1, st_G=1e-7, st_E=1e-4, st_Ex=0., wave_L=.1, en_mean_L=.1, dsurf=1e-7, gain=.1, theta=dict(L=[1e-9, 1e-17], H=[1e-9, 1e-17]), work=1e-7, its=3, dc=1e-14, map_its=[5, 5], map_res=[4e-16, 4e-16], bad_w=0., corr=[1e-20, 1e-20], lam=0., e_n=dict(L=1e-9, H=1e-9), seam=[-1e-3, 1e-3], npts=9000, rows=[1, 1], smin=.1, E_step=dict(before=3e-4, after=3e-4, visc=1e-7*(480/M)), mult=[0., 0.], ratio=[1., 1.1], curve=[[.1], [.1]], grad_L=1., grad_H=1., q_mid=1e-16, q_end=1e-16, th_H1=[0., 0.], th_max=[1e-17, 1e-17], step_secs=40., step_cpu=40., resid=1e-12, smin_all=[.1, .1], W_kappa=.35, rss_GB=3., secs=40.*k)
        L.append(dict(rec=r))
    return L + [dict(done=True, secs=1., cpu=1., peak_GB=3., E_next=[3e-4, 3e-4])]
_C = {}
def joutai(dai, name, a):
    """状態のファイルを dai/ に作る（同じ物は 1 度だけ）。戻り：場所"""
    n, p, M, b = bunkai(name); key = (n, p, M, hashlib.sha256(np.asarray(a).tobytes()).hexdigest()[:12])
    if key in _C: return _C[key]
    d = f"{dai}/{n}_{p}_{M}_{key[3]}"; os.makedirs(d); z0 = complex(*(.5 + np.array(KZ["kyotsu.ichi"][p])/n)); cc = [kyokusen(n, z0, x, t) for x, t in zip(a, TJ)]
    for k in range(M + 1): np.savez(f"{d}/s_{k:03d}.npz", c1=cc[min(15, (15*k + M//2)//M)], y1=np.zeros(4), cells=np.zeros(2, int))
    _C[key] = d, hashlib.sha256(cc[0].tobytes()).hexdigest(), M; return _C[key]
def oku(root, dai, name, a, dual=1e-16, st=True, f=None, g=None):
    """root/name を作る。f：log の行の並びを替える（戻り None なら同じ並び）。g(k)：その歩の状態。None なら消す、dict なら上書き、True ならそのまま"""
    s, h0, M = joutai(dai, name, a); d = f"{root}/{name}"; os.makedirs(d); L = kiroku(name, dual, st); L[0]["head"]["start_sha256"] = h0
    if f: L = f(L) or L
    open(d + "/log", "w").write("".join(x if isinstance(x, str) else json.dumps(x, default=float) + "\n" for x in L))
    open(d + "/gate.jsonl", "w").write("".join(json.dumps(dict(k=k)) + "\n" for k in [1, *range(10, M + 1, 10)]))
    for k in range(M + 1):
        q = g(k) if g else True
        if q is None: continue
        if q is True: os.symlink(f"{s}/s_{k:03d}.npz", f"{d}/s_{k:03d}.npz")
        else:
            with np.load(f"{s}/s_{k:03d}.npz") as z: x = {i: z[i] for i in z.files}
            x.update(q); np.savez(f"{d}/s_{k:03d}.npz", **{i: v for i, v in x.items() if v is not None})
def oku_s0(root, name="S0_l_48_1", u=1e-11, M=None, f=None):
    n, p, MM, b = bunkai(name); d = f"{root}/{name}"; os.makedirs(d); h = dict(name=name, kind="S0", drop="l", pos="1", kazu=None, hyou=KZ.d["hyou", "SM"], notes={}, ten=64, kn=True, U=[0., 0.], N=n, Nc=2*n//3, M=MM, r=1000., rL=.001, rH=1., muL=b["muL"], muH=b["muH"], theta=.08, NTH=64*(2*n//3), WT="mass", WL=.001/1.001, SGM=b["gamma"], R=R, center=[.5, .5], T=b["T"], tau=b["T"]/MM, force=False, load=False, CQ=.01, DEEP=0)
    L = [dict(head=h), dict(lines={}, CQ=.01)] + [dict(rec=dict(k=k, u_rho=u*(1 + .5*math.sin(k)), e_L=math.inf)) for k in range((M or MM) + 1)]; L = f(L) or L if f else L
    open(d + "/log", "w").write("".join(json.dumps(x) + "\n" for x in L)); return d
