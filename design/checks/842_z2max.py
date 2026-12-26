"""(Z2) max column: 1D facts used in design/842_assumed_rows.md section 4. No fluid. numpy only.
(1) sup|f - I_M f| <= c2 (1+3/n)^(1/2) n^(-3/2) ||f''||_{L2(0,2pi)}, n = M/2, c2 = 2 sqrt(2/3)/sqrt(2 pi)
(2) Lebesgue constant of M equispaced samples (even M), and data of size 1 that reaches it between samples."""
import sys, numpy as np
TOOLS = "--tools" in sys.argv
c2 = 2*np.sqrt(2/3)/np.sqrt(2*np.pi)
def P3(x):                         # 2pi-periodic, P3'' = pi - x on [0,2pi): unit-slope sawtooth, jump 2pi at 0
    x = np.mod(x, 2*np.pi); return -2*(np.pi**2*x/6 - np.pi*x**2/4 + x**3/12)
def make(a, pj):                   # f = sum a_j P3(p - p_j)/(2pi): f'' jumps by a_j at p_j ; needs sum a_j = 0 for nothing (P3 has zero mean slope already)
    f = lambda p: sum(aj*P3(p - q) for aj, q in zip(a, pj))/(2*np.pi)
    def n2():                      # exact L2 norm of f'' (piecewise linear between jump points)
        q = np.sort(np.mod(pj, 2*np.pi)); ed = np.concatenate([q, [q[0] + 2*np.pi]]); s = 0.
        g = lambda p: sum(aj*(np.pi - np.mod(p - r, 2*np.pi)) for aj, r in zip(a, pj))/(2*np.pi)
        for l, r in zip(ed[:-1], ed[1:]):
            if r - l < 1e-14: continue
            u, v = g(l + 1e-13*(r - l)), g(r - 1e-13*(r - l)); s += (r - l)/3*(u*u + u*v + v*v)
        return np.sqrt(s)
    return f, n2()
def interp(v, K=16):               # trigonometric interpolant of samples v (even M), on the K*M grid; Nyquist split in two halves
    M = len(v); F = np.fft.fft(v)/M; G = np.zeros(K*M, complex); h = M//2
    G[:h] = F[:h]; G[-h + 1:] = F[h + 1:]; G[h] = F[h]/2; G[-h] = F[h]/2
    return np.fft.ifft(G*K*M).real
def supratio(f, n2, M, K=16, cst=c2):
    p = 2*np.pi*np.arange(M)/M; pf = 2*np.pi*np.arange(K*M)/(K*M); n = M/2
    err = np.abs(f(pf) - interp(f(p), K)).max(); return err, err/(cst*np.sqrt(1 + 3/n)*n**-1.5*n2)
def leb(M):                        # Lebesgue function at the midpoint pi/M (its maximum), from the cardinal function sin(Mp/2)cot(p/2)/M
    x = np.pi/M - 2*np.pi*np.arange(M)/M; l = np.sin(M*x/2)/np.tan(x/2)/M; return np.abs(l).sum(), np.sign(l)
rng = np.random.default_rng(12345); ok = True
print("== tool rows (known answers)")
f = lambda p: np.cos(3*p); e, _ = supratio(f, 1., 64); print(f"cos(3p), M=64: sup error {e:.2e}  (known: 0 up to round-off)", "OK" if e < 1e-13 else "NG"); ok &= e < 1e-13
L2, _ = leb(2); print(f"Lebesgue constant M=2: {L2:.12f} (known: cos^2+sin^2 = 1)", "OK" if abs(L2 - 1) < 1e-12 else "NG"); ok &= abs(L2 - 1) < 1e-12
f, n2 = make([1.], [0.3]); ex = np.sqrt(2*np.pi*(np.pi**2/3))/(2*np.pi)   # ||(pi-x)/(2pi)||_{L2(0,2pi)} = sqrt(2pi^3/3)/(2pi)
print(f"norm of f'' for one jump: {n2:.12f} (known {ex:.12f})", "OK" if abs(n2 - ex) < 1e-9 else "NG"); ok &= abs(n2 - ex) < 1e-9
g1, m1 = make([1.], [2*np.pi*5.25/256]); g2, m2 = make([1.], [2*np.pi*5.25/512]); e1, _ = supratio(g1, m1, 256); e2, _ = supratio(g2, m2, 512)   # the jump sits at the same fraction (.25) of the sample spacing: a fixed point 0.3 changes its fraction with M (.22, .45) and the error with it (factor 2.06)
print(f"one jump at fraction .25: sup error M=256 {e1:.3e}, M=512 {e2:.3e}, ratio {e1/e2:.3f} (known order M^-2: 4)", "OK" if abs(e1/e2 - 4) < .05 else "NG"); ok &= abs(e1/e2 - 4) < .05
f, n2 = make([1., -.7, .4], [0.3, 2.1, 4.4]); _, r = supratio(f, n2, 256, cst=c2/200); print(f"wrong constant c2/200: ratio {r:.3f} (> 1 = the check finds it)", "OK" if r > 1 else "NG"); ok &= r > 1
if TOOLS: print("tools:", "all OK" if ok else "NG"); sys.exit(0 if ok else 1)
print("== (1) max of  sup|f - I_M f| / (c2 (1+3/n)^(1/2) n^(-3/2) ||f''||),  c2 = %.4f" % c2)
worst = 0.
for M in (64, 256, 1024, 2560):
    rows = []
    for th in (0., .25, .5):                                   # one jump at sample + th*spacing
        f, n2 = make([1.], [2*np.pi*(5 + th)/M]); rows.append(supratio(f, n2, M)[1])
    r1 = max(rows); rows = []
    for J in (2, max(2, M//26), M//4):                          # random jumps: few, one per h (26 samples), dense
        for s in range(10):
            a = rng.standard_normal(J); pj = rng.uniform(0, 2*np.pi, J); f, n2 = make(a, pj); rows.append(supratio(f, n2, M)[1])
    r2 = max(rows)
    pj = 2*np.pi*(np.arange(M) + .5)/M; a = (-1.)**np.arange(M); f, n2 = make(a, pj); r3 = supratio(f, n2, M)[1]   # resonant: alternating jumps at every midpoint
    pj = 2*np.pi*(np.arange(M//2)*2 + .5)/M; a = (-1.)**np.arange(M//2); f, n2 = make(a, pj); r4 = supratio(f, n2, M)[1]
    worst = max(worst, r1, r2, r3, r4); print(f"M={M:5d}: one jump {r1:.4f}  random {r2:.4f}  alternating(every sample) {r3:.4f}  alternating(every 2nd) {r4:.4f}")
print(f"max ratio {worst:.4f}  (<= 1 : the bound holds on these rows)", "OK" if worst <= 1 else "NG")
print("== (2) Lebesgue constant Lam_M and data of size 1 reaching it between samples")
for N, M in ((24, 1024), (36, 1536), (48, 2048), (60, 2560)):
    Lm, sg = leb(M); v = interp(sg, 2)[1]                     # value of the interpolant of the sign data at the midpoint pi/M (other path: FFT)
    print(f"N={N} M={M}: Lam_M = {Lm:.4f}, interpolant of the +-1 data at the midpoint = {v:.4f}, (2/pi)ln M = {2/np.pi*np.log(M):.4f}, difference {Lm - 2/np.pi*np.log(M):.4f}")
print("== (3) numbers of the base setting: samples per h, constant of the error part")
for N, M in ((24, 1024), (36, 1536), (48, 2048), (60, 2560)):
    L = 2*np.pi*.26; d = L/M; ms = (1/N)/d; print(f"N={N}: spacing {d:.3e}, samples per h m_s = {ms:.2f}, m_s^(-3/2) = {ms**-1.5:.3e}, c2/pi^1.5 = {c2/np.pi**1.5:.4f}")
