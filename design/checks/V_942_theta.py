"""V-942: what one residual inside the repeated Theta leaves behind (paper V_942.md, sections 3.2, 3.3). Uses Curve and one of crest/step/theta.py as they are; the target curve is an exact circle, so the gap is
measured exactly (offset of theta.py is not used). Counterexample columns only: residuals are put in by hand, nothing here is a run of the scheme.
Usage: python -B -I V_942_theta.py <crest/step directory> <output json>"""
import sys, json, math
import numpy as np
sys.path.insert(0, sys.argv[1])
from theta import Curve, one
R0, W, M = .25, .08, 1024; TH = np.arange(M)*2*np.pi/M; RAY = np.exp(1j*TH)
def gap(G):                                                   # exact signed distance along the normal of G to the circle |z| = R0
    n = G.normal(G.d1); b = (np.conj(G.z)*n).real; return -b + np.sqrt(b*b - np.abs(G.z)**2 + R0**2)
def ring(A, m, ph=0.):                                        # radial shift A cos(m theta) - b with the enclosed area unchanged
    return (A*np.cos(m*TH + ph) - (R0 - math.sqrt(R0**2 - A*A/2)))*RAY
def theta(x, line, om0=None, om={}, eps={}, kmax=6):          # om0: error of the image samples; om[k]: error of the samples in map k; eps[k]: error of the k-th measured gap
    z = R0*RAY + (0 if om0 is None else om0); rec = []
    for k in range(1, kmax + 2):
        G = Curve(z); g = gap(G); e = g + eps.get(k, 0.); rec.append(float(np.abs(e).max()))
        if (rec[-1] <= line and k > max([0, *om, *eps])) or k == kmax + 1: break
        x = one(G, e, W, x); z = one(G, e, W, G.z) + om.get(k, 0.)
    return x, rec, float(np.abs(g).max())
g, w = np.polynomial.legendre.leggauss(24); e0 = [0., R0 - W, R0 - W/2, R0]
r = np.concatenate([(a + b)/2 + (b - a)/2*g for a, b in zip(e0, e0[1:])]); wr = np.concatenate([(b - a)/2*w for a, b in zip(e0, e0[1:])]); NT = 96; t = np.arange(NT)*2*np.pi/NT
P = (r[:, None]*np.exp(1j*t)[None, :]).ravel(); w2 = np.repeat(wr*r, NT)*2*np.pi/NT
def tests(x):                                                 # curl phi, phi = s^k (1 - s^2)^2 s^(2j) cos/sin(k theta), s = r/R0: divergence free, zero with its trace on the circle
    rr, th = np.abs(x), np.angle(x); s = np.minimum(rr/R0, 1); out = []
    for k in range(1, 8):
        for j in range(4):
            f = s**(k + 2*j)*(1 - s*s)**2; fs = (k + 2*j)*s**(k + 2*j - 1)*(1 - s*s)**2 - 4*s*(1 - s*s)*s**(k + 2*j)
            for c, dc in ((np.cos(k*th), -k*np.sin(k*th)), (np.sin(k*th), k*np.cos(k*th))): out.append((f*dc/rr - 1j*fs/R0*c)*np.exp(1j*th))      # (1/r d_theta phi, -d_r phi)
    return np.array(out)
V = tests(P); GR = ((V*w2)@V.conj().T).real; ev, U = np.linalg.eigh(GR); B = (U[:, ev > 1e-10*ev[-1]]/np.sqrt(ev[ev > 1e-10*ev[-1]])).T
FLOW = dict(strain=lambda x: np.conj(x), rotation=lambda x: 1j*x)
def err(x, f):                                                # lower bound of the L2 size of the solenoidal part of (value carried to x) - (field at x), inner phase, density 1
    return float(np.linalg.norm(B@(((f(P) - f(x))*w2*tests(x).conj()).sum(1).real)))
def l2(d): return float(np.sqrt((w2*np.abs(d)**2).sum()))
out = {}
for N in (24, 48, 96):
    h = 1/N; tau = 1.8*h*h; line = .01*tau*h**4/(2*math.sqrt(2*math.pi*R0)); A = .2*h; q = ring(A, 3); z2 = tau*np.cos(2*TH)*RAY
    base, rb, _ = theta(P, line, om0=z2 - (R0 - math.sqrt(R0**2 - tau**2/2))*RAY); rows = {}
    for name, kw in (("omega1", dict(om={1: q})), ("omega_Gamma", dict(om0=q)), ("omega1=-omega2", dict(om={1: q, 2: -q})), ("eps1", dict(eps={1: A*np.cos(3*TH)})), ("omega1, A=h^3.5", dict(om={1: ring(h**3.5, 3)})), ("eps1, A=.2h^1.5", dict(eps={1: .2*h**1.5*np.cos(3*TH)}))):
        x, rec, last = theta(P, line, **kw); rows[name] = dict(maps=len(rec) - 1, last_gap=last, reached=bool(rec[-1] <= line), moved=l2(x - P), err_strain=err(x, FLOW["strain"]), err_rotation=err(x, FLOW["rotation"]))
    kw = dict(om0=z2 - (R0 - math.sqrt(R0**2 - tau**2/2))*RAY); x, rec, last = theta(P, line, **kw, eps={1: A*np.cos(3*TH)}); rows["eps1 on a gap tau cos 2 theta, minus the same without eps"] = dict(maps=len(rec) - 1, last_gap=last, reached=bool(rec[-1] <= line), moved=l2(x - base))
    plain = A*np.cos(3*TH)*RAY; x, rec, last = theta(P, line, om={1: plain}); rows["omega1, area not kept"] = dict(maps=len(rec) - 1, last_gap=last, reached=bool(rec[-1] <= line), A2_over_4R=A*A/4/R0)
    out[N] = dict(h=h, A=A, line=line, h4=h**4, rows=rows)
open(sys.argv[2], "w").write(json.dumps(out, indent=1) + "\n")
