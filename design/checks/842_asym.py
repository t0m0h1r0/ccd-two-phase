"""Rough sizes for 'where does the asymptotic range start' (B #842 8086936316, D1). Arithmetic on opened records only:
errors E 8033069515 (density ratio 100, centre), time differences E 8056055291 (N = 48), defect F G 8061878950 (24-48)."""
import sys, math
N = [24, 36, 48, 60]; h4 = {n: n**-4. for n in N}
ERR = {("vL", "T/3"): [3.430e-04, 1.584e-05, 1.102e-06, 1.337e-07], ("vL", "2T/3"): [7.544e-04, 4.736e-05, 6.131e-06, 7.726e-07], ("vL", "T"): [1.390e-03, 1.201e-04, 2.172e-05, 4.109e-06],
       ("vH", "T/3"): [1.240e-04, 8.825e-06, 5.629e-07, 1.330e-07], ("vH", "2T/3"): [7.010e-04, 6.848e-05, 4.491e-06, 1.463e-06], ("vH", "T"): [2.153e-03, 2.751e-04, 3.128e-05, 7.734e-06],
       ("nu", "T/3"): [5.134e-04, 4.997e-05, 4.712e-06, 9.438e-07], ("nu", "2T/3"): [1.472e-03, 2.656e-04, 2.487e-05, 6.159e-06], ("nu", "T"): [3.160e-03, 8.195e-04, 9.240e-05, 2.556e-05]}
D3 = {("vL", "T/3"): 8.78e-7, ("vL", "2T/3"): 1.29e-6, ("vL", "T"): 1.42e-6, ("vH", "T/3"): 7.22e-7, ("vH", "2T/3"): 1.13e-6, ("vH", "T"): 1.35e-6, ("nu", "T/3"): 3.10e-7, ("nu", "2T/3"): 6.11e-7, ("nu", "T"): 8.89e-7}   # 48 steps minus 96 steps, N = 48
sl = lambda a, b, na, nb: math.log(a/b)/math.log(nb/na)
def cross(P60, a, q):            # N where P60 (60/N)^q = a N^-4
    return 60*(P60/(a*60**-4.))**(1/(q - 4))
if "--tools" in sys.argv:
    ok = True
    a, b, q = 2.5, 3e5, 7.0; e = {n: a*n**-4. + b*n**-q for n in (48, 60)}; P = {n: e[n] - a*n**-4. for n in e}; qq = sl(P[48], P[60], 48, 60); nx = cross(P[60], a, qq); ex = (b/a)**(1/3)
    print(f"synthetic a N^-4 + b N^-7: recovered slope {qq:.6f} (7), crossover {nx:.4f} (known {ex:.4f})"); ok &= abs(qq - 7) < 1e-9 and abs(nx - ex) < 1e-6*ex
    print(f"slope of h^4 between 48 and 60: {sl(48**-4., 60**-4., 48, 60):.6f} (4)"); ok &= abs(sl(48**-4., 60**-4., 48, 60) - 4) < 1e-12
    x = cross(1.0, 2.0, 5.0); print(f"wrong exponent (q = 5 for the q = 7 data) moves the crossover: {cross(P[60], a, 5.0):.1f} vs {ex:.1f}"); ok &= abs(cross(P[60], a, 5.0) - ex) > 10
    print("tools:", "all OK" if ok else "NG"); sys.exit(0 if ok else 1)
print("== 1. error / h^4 and local slopes (records)")
for k, v in ERR.items():
    print(k, " E/h^4:", " ".join(f"{e/h4[n]:8.2f}" for e, n in zip(v, N)), " slopes:", " ".join(f"{sl(v[i], v[i+1], N[i], N[i+1]):.2f}" for i in range(3)))
print("== 2. time term at the base step (N = 48: d3/3), in units of h^4; share of the error; remainder P")
A = {}
for k, v in ERR.items():
    a = D3[k]/3/h4[48]; A[k] = a; row = []
    for n, e in zip(N, v): row.append(f"{a*h4[n]/e*100:5.1f}%")
    P48, P60 = v[2] - a*h4[48], v[3] - a*h4[60]; qP = sl(P48, P60, 48, 60) if P60 > 0 else float("nan")
    print(k, f" a_tau = {a:.2f}  share of a_tau h^4 at N = 24..60:", " ".join(row), f"  P48 = {P48:.3e} P60 = {P60:.3e} slope of P {qP:.2f}  P60/(a h^4) = {P60/(a*h4[60]):.2f}")
print("== 3. crossover N (P = a_tau h^4), P continued from N = 60 with slope q; and N where P <= 10 % of a_tau h^4")
for k in (("vL", "T"), ("vH", "T"), ("nu", "T"), ("vL", "2T/3"), ("vH", "2T/3"), ("nu", "2T/3")):
    v = ERR[k]; a = A[k]; P60 = v[3] - a*h4[60]; P48 = v[2] - a*h4[48]; qP = sl(P48, P60, 48, 60); out = []
    for q in (qP, 6.0, 9.0): out.append(f"q = {q:.2f}: {cross(P60, a, q):6.0f} / {cross(P60, 0.1*a, q):6.0f}")
    e72 = P60*(60/72)**qP + a*72**-4.; print(k, " | ".join(out), f" | at N = 72: P/(a h^4) = {P60*(60/72)**qP/(a*72**-4.):.1f}, slope 60->72 = {sl(v[3], e72, 60, 72):.2f}")
print("== 4. growth of the error from T/3 to T")
for s in ("vL", "vH", "nu"):
    print(s, " ".join(f"{ERR[(s, 'T')][i]/ERR[(s, 'T/3')][i]:7.1f}" for i in range(4)), " exponent in N:", " ".join(f"{sl(ERR[(s, 'T')][i+1]/ERR[(s, 'T/3')][i+1], ERR[(s, 'T')][i]/ERR[(s, 'T/3')][i], N[i], N[i+1]):.2f}" for i in range(3)))
print("== 5. defect F (density ratio 100; 36 and 48 from the record, 24 from the recorded slope 24->36): two-term fit, slow slope s, fast slope q")
F = {("L", "T/3"): (7.5e-12, 3.3e-12, 5.80), ("L", "2T/3"): (1.6e-11, 4.7e-12, 6.34), ("L", "T"): (2.4e-11, 6.9e-12, 7.37), ("H", "T/3"): (1.0e-11, 2.6e-12, 7.73), ("H", "2T/3"): (3.2e-11, 5.8e-12, 10.06), ("H", "T"): (1.0e-10, 1.5e-11, 9.55)}
for k, (f36, f48, p24) in F.items():
    out = [f"slope 36->48 {sl(f36, f48, 36, 48):.2f}"]
    for s, q in ((3.0, 6.5), (3.5, 6.5), (3.0, 9.0), (3.5, 9.0)):
        rs, rq = (4/3)**s, (4/3)**q; x = (rq*f48 - f36)/(rq - rs); y = f48 - x
        if x <= 0 or y <= 0: out.append(f"s={s} q={q}: no positive fit"); continue
        f60 = x*.8**s + y*.8**q; out.append(f"s={s} q={q}: slow share at 48 {x/f48*100:.0f}%, slope 48->60 {sl(f48, f60, 48, 60):.2f}")
    print(k, " | ".join(out))
print("== 6. (C 8087091931) a space h^4 coefficient b in units of h^4 at T hidden in P: fast part 48 -> 60, its power, value at 72 (velocity, T)")
for k in (("vL", "T"), ("vH", "T")):
    v = ERR[k]; e48, e60 = v[2]/h4[48], v[3]/h4[60]; a = A[k]
    for b in (0., 10., 20., 40.):
        if e60 - a - b <= 0: print(k, f"b = {b}: not possible"); continue
        f48, f60 = e48 - a - b, e60 - a - b; q = math.log(f48/f60)/math.log(1.25); f72 = f60*(60/72)**q; print(k, f"b = {b:4.0f}: fast {f48:.1f} -> {f60:.1f}, power beyond 4: {q:.2f}, at 72: fast {f72:.1f} vs h^4 terms {a + b:.1f}  -> {'h^4 terms lead at 72' if f72 < a + b else 'fast part leads at 72'}")
print("== 7. T/3: remainder by straight difference and by squares (orthogonal), N where remainder = time term")
for k in (("vL", "T/3"), ("vH", "T/3")):
    v = ERR[k]; a = A[k]; r = {n: v[i]/h4[n] for i, n in enumerate(N)}
    for name, lev in (("difference", 2*a), ("squares", math.sqrt(2)*a)):
        nx = 48*1.25**(math.log(r[48]/lev)/math.log(r[48]/r[60])); print(k, name, f"crossing N = {nx:.1f}", f"share at 60: {(a/r[60] if name == 'difference' else (a/r[60])**2)*100:.0f}%", f"remainder at 60: {((r[60] - a) if name == 'difference' else math.sqrt(r[60]**2 - a*a))*h4[60]:.3e}")
