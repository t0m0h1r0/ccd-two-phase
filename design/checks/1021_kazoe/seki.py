"""6 節の 6.3 の照らし → 全部通った時だけ、格子ごとの値をファイルに書く。画面には「通った・外れた」（と番号・格子）だけを出す。
seki.py 置き場 [--nidome]：置き場の raw/ten_{24,36,48}.json（ten.py の出力）を読み、atai_{N}.json を書く。上限で止まった格子は raw/ten_N.tometa が在る。
--nidome：6.4 の順 2 の流し直し（n = 512、400 ビット、冪級数 120 項）。1 度だけ。値は atai2_{N}.json。"""
import sys, os, json, math, hashlib, subprocess, time, resource
from fractions import Fraction as Fr
import kukan as I
from kukan import mid, rad, hi, lo, upr, fin, gam
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.normpath(os.path.join(HERE, "../../..")); STEP = os.path.join(ROOT, "crest/step"); BASE = "adc45aaa"
GRIDS = (24, 36, 48); fx = float.fromhex; s_ = lambda f: f"{f.numerator}/{f.denominator}"; exact_t = lambda N, k: (k + Fr(1, 2))*I.TEND/I.MS[N]
_tab = {}
def table(n0, J, prec):
    if (n0, J, prec) not in _tab: _tab[n0, J, prec] = I.Setting(n0, J, prec)
    return _tab[n0, J, prec]
def same_source():
    """crest/step の全部のファイルの SHA-256 が、BASE の版と同じ（多い・少ないファイルも外れ）。"""
    git = lambda *a: subprocess.run(["git", "-C", ROOT, *a], capture_output=True, check=True).stdout; sha = lambda b: hashlib.sha256(b).hexdigest()
    base = git("ls-tree", "-r", "--name-only", BASE, "crest/step").decode().split("\n")[:-1]; here = sorted(os.path.relpath(os.path.join(d, f), ROOT) for d, _, fs in os.walk(STEP) for f in fs if "__pycache__" not in d)
    return len(base) > 0 and sorted(base) == here and all(sha(git("show", f"{BASE}:{p}")) == sha(open(os.path.join(ROOT, p), "rb").read()) for p in base)
WANT = dict(M=None, RHO="1e2", RV="1", CASE="tgs", WT="mass", PAD="1", NGQ="12", NGCT="24", XCROSS="1", R2DROPN="1", FINALPROJ="ne", R2ETA="0", SHIFT="0")      # env.sh の theoremA と SHIFT=0
def checks(d, tab, n, prec, src_ok, La):
    """1 格子の照らし。{番号: 真偽} と、F の球の列（値は返すだけで、出さない）。"""
    N, M = d["N"], I.MS[d["N"]]; c = {}; e = d.get("env", {})
    c["1"] = bool(d["head_ok"] and src_ok and (d["numpy"], d["scipy"]) == ("2.5.5", "1.18.1") and d["threads"] == ["2"]*3 and d["ev"] and d["mid"] == "old" and all(e.get(k) == v for k, v in WANT.items() if v is not None) and (e.get("N"), e.get("M"), e.get("NC"), e.get("NTH")) == (str(N), str(M), str(2*N//3), str(64*(2*N//3))))
    if not d["head_ok"]: return c, None
    St = d["steps"]; Ft = [[Fr(x) for x in s["Ft"]] for s in St]; S = [Fr(s["S"]) for s in St]; H = [[Fr(fx(x)) if math.isfinite(fx(x)) else None for x in s["H"]] for s in St]; tau = fx(d["tau"]); wH = Fr(fx(d["wH"]))
    F = [tab.F(exact_t(N, s["k"]), n) for s in St]; F0 = tab.F(Fr(0), n); balls = all(fin(x) for f in F + [F0] for x in f)
    c["2"] = bool([s["k"] for s in St] == list(range(M)) and all(s["nq"] % 6 == 0 and 6144 <= s["nq"] <= 8192 for s in St) and all(s["finite"] for s in St) and None not in sum(H, []) and balls and all(x > 0 for x in S) and any(a[i] != mid(f[i]) for a, f in zip(Ft, F) for i in (0, 1)))
    B0 = [I.bessel(I.CX, prec=200), I.bessel(I.CY, prec=200)]; c["3"] = bool(balls and all(fin(b) and b.overlaps(f) for b, f in zip(B0, F0)))
    if N == 24: a, b = tab.F(exact_t(24, 23), 512), tab.F(exact_t(24, 23), 256); c["3"] = bool(c["3"] and all(fin(x) and fin(y) and x.overlaps(y) for x, y in zip(a, b)))
    ok = True
    for s in (St[0], St[-1]):
        v = tab.vel(exact_t(N, s["k"]), range(0, tab.n0, tab.n0//1024)); ok = ok and "uv" in s and all(len(a) == 1024 for a in s["uv"]) and all(fin(b) and abs(Fr(fx(x)) - mid(b)) + rad(b) <= Fr(1, 10**9) for i in (0, 1) for x, b in zip(s["uv"][i], (w[i] for w in v)))
    for s in St: k, t = s["k"], fx(s["t"]); a = mid(tab.a2(exact_t(N, k))); ok = ok and t.hex() == (k*tau + tau/2).hex() and abs(Fr(fx(s["amp"])**2) - a) <= a/10**12
    c["4"] = bool(ok)
    c["5"] = bool(balls and all(abs(a[i] - mid(f[i])) + rad(f[i]) <= x/10**4 for a, f, x in zip(Ft, F, S) for i in (0, 1)))
    ok = True
    for i, cc in enumerate((I.CX, I.CY)): r = I.bessel(cc + Fr(1, 10**8), prec=200) - I.bessel(cc, prec=200); ok = ok and fin(r) and mid(r) != 0 and abs(Fr(d["control"][i]) - mid(r)) + rad(r) <= (abs(mid(r)) - rad(r))/100
    c["6"] = bool(ok)
    c["7"] = bool(None not in sum(H, []) and all(abs(h[i] - wH*a[i]) <= gam(s["nq"] + 3)*wH*x for h, a, s, x in zip(H, Ft, St, S) for i in (0, 1)))
    c["Λ・35.1"] = bool(La[0] <= Fr("1.5") and La[1] <= Fr("4.25") and La[2] <= Fr("8.25") and La[1]*La[2] <= Fr("35.1"))
    return c, F
def values(d, F, n, prec, J, La):
    """6.1・6.2 の量。中の値は厳密な有理数、E・δ_H・δ_L は上へ丸めた有理数。"""
    N = d["N"]; wL, wH = Fr(fx(d["wL"])), Fr(fx(d["wH"])); o = []
    for s, f in zip(d["steps"], F):
        Ft = [Fr(x) for x in s["Ft"]]; H = [Fr(fx(x)) for x in s["H"]]; S = Fr(s["S"]); dL = I.delta_L(N, wL, S, La[0])
        o.append(dict(k=s["k"], t=s["t"], nq=s["nq"], S_n=s["S"], Ft=s["Ft"], H=s["H"], F_mid=[s_(mid(x)) for x in f], E=[s_(upr(rad(x))) for x in f], dH=[s_(upr(abs(h - wH*a) + abs(wL + wH - 1)*abs(a) + 3*I.U53*abs(h))) for h, a in zip(H, Ft)], dL=s_(dL)))
    return dict(N=N, M=I.MS[N], n=n, bits=prec, terms=J, Lambda_upper=s_(upr(La[0])), coef_sums=[s_(La[1]), s_(La[2])], wL=d["wL"], wH=d["wH"], steps=o)
def main(out, again=False, raw=None, src_ok=None):
    """戻り：(全部通ったか, 照らしの表)。raw・src_ok は自分の試し（tameshi.py）だけが渡す。"""
    n, prec, J, name = (512, 400, 120, "atai2") if again else (256, 200, 60, "atai"); La = I.lam(I.basis(STEP)); src_ok = same_source() if src_ok is None else src_ok; tab = table(1024, J, prec); res, keep = {}, {}
    for N in GRIDS:
        if raw is None and os.path.exists(f"{out}/raw/ten_{N}.tometa"): res[N] = "止めた"; continue
        d = raw[N] if raw else json.load(open(f"{out}/raw/ten_{N}.json")); assert d["N"] == N; c, F = checks(d, tab, n, prec, src_ok, La); res[N] = c; keep[N] = (d, F)
    ok = all(all(c.values()) for c in res.values() if c != "止めた")
    if ok:
        for N, (d, F) in keep.items(): json.dump(values(d, F, n, prec, J, La), open(f"{out}/{name}_{N}.json", "w"), indent=0)
    return ok, res
if __name__ == "__main__":
    out = sys.argv[1]; again = "--nidome" in sys.argv; name = "atai2" if again else "atai"; assert not any(os.path.exists(f"{out}/{name}_{N}.json") for N in GRIDS), "値のファイルがもう在る"; t0 = time.time(); ok, res = main(out, again)
    for N, c in res.items(): print(f"格子 {N}：" + (c if c == "止めた" else "、".join(f"{k} {'通った' if v else '外れた'}" for k, v in c.items())))
    r = resource.getrusage(resource.RUSAGE_SELF); print("照らし：" + ("全部通った。値のファイルを書いた" if ok else "外れた。値は書いていない")); print(f"芯の時間 {r.ru_utime + r.ru_stime:.0f} s、メモリ {r.ru_maxrss/2**20:.2f} GB"); sys.exit(0 if ok else 4)
