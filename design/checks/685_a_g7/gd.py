"""D(t) of 685_e_g7: gd.py OUT.jsonl REF RUN [RUN ...] [--every m]. On the phases of the reference run: kinetic part 1/2 sum rho |u_P - u_0|^2 (phase by phase), surface part gamma/2 contour (|d_s delta|^2 - delta^2/R^2) ds, delta = distance of the curve of RUN from the curve of REF along the normal of REF. Nothing measured goes to the terminal."""
import sys, json, numpy as np; a = sys.argv[1:]; m = int(a[a.index("--every") + 1]) if "--every" in a else 1; a = a[:a.index("--every")] if "--every" in a else a; sys.argv = ["g7.py"]; from g7 import *
def surface(c0, c1):
    n = 32*len(c0); s = np.arange(n)/32; z, p = evalz(c0, s), evalz(c0, s, 1); f = D.signed(z, np.asarray(c1))[0]; d = -f; k = np.fft.fftfreq(n, 1/n); k[n//2] = 0; ds = np.abs(p)/32; dd = np.fft.ifft(1j*k*np.fft.fft(d)).real*2*np.pi/n/ds; q = d - (d @ ds)/ds.sum(); return D.SGM/2*float(ds @ (dd**2 - q**2/R**2)), float(np.abs(d).max())
def kinetic(S0, y0, S1, y1):
    o = {}; m_ = 0.
    for p in "LH": x, z, w = S0.pts[p][:3]; u0, v0, b0 = T3.vel(S0, p, y0, x, z); u1, v1, b1 = T3.vel(S1, p, y1, x, z); e = (u1 - u0)**2 + (v1 - v0)**2; o[p] = rho[p]/2*float(w @ e); m_ = max(m_, float(np.sqrt(e.max()))); assert not (np.any(b0) or np.any(b1)), "a point without unknowns"
    return o, m_
if __name__ == "__main__":
    out, ref, runs = a[0], a[1], a[2:]; f = open(out, "w"); k = 0
    while os.path.exists(f"{ref}/s_{k:03d}.npz") and all(os.path.exists(f"{r}/s_{k:03d}.npz") for r in runs):
        q = np.load(f"{ref}/s_{k:03d}.npz"); S0 = RM.space(q["c1"])["S"]
        for r in runs: g = np.load(f"{r}/s_{k:03d}.npz"); assert g["shift"].tolist() == q["shift"].tolist(); K, dm = kinetic(S0, q["y1"], RM.space(g["c1"])["S"], g["y1"]); E_, dd = surface(q["c1"], g["c1"]); print(json.dumps(dict(k=k, run=os.path.basename(r), D=sum(K.values()) + E_, kin=K, surf=E_, dumax=dm, dcurve=dd)), file=f, flush=True)
        k += m
    print("written", k//m)
