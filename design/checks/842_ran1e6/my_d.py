"""D(t) rebuilt from the state files by my own script (fixed A8).
my_d.py OUT.jsonl REF RUN [RUN ...] [--k0 a] [--k1 b]
Kinetic part: 1/2 rho sum w |u_run - u_ref|^2 on the quadrature points of the phases of the REF state (velocity evaluation and space of the base code; sums by math.fsum).
Surface part: gamma/2 * integral (|d_s delta|^2 - delta^2/R^2) ds, delta = signed normal distance (outward +) from the REF curve to the RUN curve, found by Newton on P + t n = z1(sigma1) from 2048 points (not the 512 points / signed-distance routine of the maker's gd.py); d_s by FFT of delta over the reference parameter divided by the speed."""
import sys, json, math, os
a = sys.argv[1:]; opt = {}
for key in ("--k0", "--k1"):
    if key in a: i = a.index(key); opt[key] = int(a[i + 1]); del a[i:i + 2]
sys.argv = ["g7.py"]; from g7 import *
NS_ = 2048
def my_surface(c0, c1, n=NS_):
    s = np.arange(n)*NC/n; z0 = evalz(c0, s); t0 = evalz(c0, s, 1); sp = np.abs(t0); nr = -1j*t0/sp
    cen = z0.mean(); nr = nr if np.mean(((z0 - cen)*np.conj(nr)).real) > 0 else -nr          # outward
    t = np.zeros(n); s1 = s.copy()
    for it in range(8):
        F = z0 + t*nr - evalz(c1, s1); J1 = nr; J2 = -evalz(c1, s1, 1)
        det = J1.real*J2.imag - J1.imag*J2.real; dt = (F.real*J2.imag - F.imag*J2.real)/-det; ds1 = (J1.real*F.imag - J1.imag*F.real)/-det
        # solve J1 dt + J2 ds1 = -F
        t = t + dt; s1 = s1 + ds1
        if max(np.abs(dt).max(), np.abs(ds1).max()) < 1e-15: break
    res = float(np.abs(z0 + t*nr - evalz(c1, s1)).max()); assert res < 1e-12, f"Newton residual {res}"
    k = np.fft.fftfreq(n, 1/n); k[n//2] = 0; dd = np.fft.ifft(1j*k*2*np.pi/NC*np.fft.fft(t)).real/sp; w = sp*NC/n
    return D.SGM/2*float(w @ (dd**2 - t**2/R**2)), float(np.abs(t).max()), res
def kinetic(S0, y0, S1, y1):
    K = {}; m_ = 0.; ws = {}; nb = 0
    for p in "LH":
        x, z, w = S0.pts[p][:3]; u0, v0, b0 = T3.vel(S0, p, y0, x, z); u1, v1, b1 = T3.vel(S1, p, y1, x, z); e = (u1 - u0)**2 + (v1 - v0)**2
        K[p] = rho[p]/2*math.fsum(w*e); m_ = max(m_, float(np.sqrt(e.max()))); ws[p] = math.fsum(w); nb += int(np.sum(b0) + np.sum(b1))
    return K, m_, ws, nb
if __name__ == "__main__":
    out, ref, runs = a[0], a[1], a[2:]; k = opt.get("--k0", 0); k1 = opt.get("--k1", 10**9); f = open(out, "a")
    while k <= k1 and os.path.exists(f"{ref}/s_{k:03d}.npz") and all(os.path.exists(f"{r}/s_{k:03d}.npz") for r in runs):
        q = np.load(f"{ref}/s_{k:03d}.npz"); S0 = RM.space(q["c1"])["S"]
        for r in runs:
            g = np.load(f"{r}/s_{k:03d}.npz"); assert g["shift"].tolist() == q["shift"].tolist(); K, dm, ws, nb = kinetic(S0, q["y1"], RM.space(g["c1"])["S"], g["y1"]); sf, dc, res = my_surface(q["c1"], g["c1"])
            print(json.dumps(dict(k=k, run=os.path.basename(r), D=sum(K.values()) + sf, kin=K, surf=sf, dumax=dm, dcurve=dc, wsum=ws, area=float(area_quad(q["c1"])), nbad=nb, newton_res=res)), file=f, flush=True)
        k += 1
    print("written up to", k - 1)
