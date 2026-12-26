"""A10 (1): surface part of a wave m = 1,2,3 of amplitude a on a circle (known gamma/2 pi a^2/R (m^2-1)... as in rows7.py) with my_surface."""
import sys; sys.argv = ["wave.py"]
import my_d; from my_d import *
ang = 2*np.pi*np.arange(NC)/NC; c0 = np.asarray(RM.make_c(NC, (CTR - .5)*N, N)); fit = lambda g: np.linalg.solve(np.stack([t4.pphi(np.arange(NC) - m, NC) for m in range(NC)], 1), g); z0 = CTR[0] + 1j*CTR[1]; a = 1e-4; bad = 0
for m, want in ((1, 0.), (2, 3.), (3, 8.)):
    e, dm, res = my_surface(c0, fit(z0 + (R + a*np.cos(m*ang))*np.exp(1j*ang))); w_ = D.SGM/2*np.pi*a*a/R*want; ok = abs(e - w_) < (.03*w_ if want else .02*D.SGM/2*np.pi*a*a/R*3); bad += not ok
    print(f"m={m}: mine {e:.6e} known {w_:.6e} ratio {e/w_ if w_ else float('nan'):.5f} max|delta| {dm:.3e} {'ok' if ok else 'NO'}")
e, dm, res = my_surface(c0, c0); print("same curve:", e, dm, res); bad += e != 0.
print("WAVE ROWS", "OK" if not bad else "FAIL")
