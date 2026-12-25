"""E: tool rows for reading the box defect of the version with the two total-momentum constraints (pillar A), on a saved state of the present version (N=24, step 5)."""
import sys, numpy as np
sys.argv = ['box.py', 'x']; exec(open('box_pa.py').read().split("if __name__ == '__main__':")[0])
n = 5; PHS = PH
base, band, chk = step(n)
zero, _, c0 = step(n, pa_a=(0., 0.))
print('row1 a = 0 gives the present reading: max diff D %.1e M %.1e (constant fields reproduced to %.1e)' % (max(np.abs(zero[p][0] - base[p][0]).max() for p in PH), max(np.abs(zero[p][1] - base[p][1]).max() for p in PH), c0['const']))
q = pts(np.load(f"{RUN}/s_{n + 1:03d}.npz")['c1']); mass = sum(rho[p]*q[p][2].sum() for p in PH)
def total(res): return np.array([sum(rho[p]*h*h*res[p][0][d].sum() for p in PH) for d in (0, 1)])
a = -total(base)/mass                                                 # sum_e D = -J; the constraint adds the velocity that closes it
for sg in (1., -1.):
    A_ = tuple(sg*a); fix, _, _ = step(n, pa_a=A_, pa_syn=True)
    print('row2 sum_e D with a = %+.0f * (the closing velocity %.2e %.2e): %.1e %.1e | M unchanged %.1e' % (sg, *a, *total(fix), max(np.abs(fix[p][1] - base[p][1]).max() for p in PH)))
c = (1e-6, -2e-6); add, _, _ = step(n, pa_a=c, pa_syn=True)
for p in PH:
    x, z, w = q[p]; ref = np.zeros((2, N*N)); ix, iz = np.floor(x*N).astype(int), np.floor(z*N).astype(int); scatter(ref, ix, iz, x, z, [rho[p]*c[0]*w, rho[p]*c[1]*w])
    print('row3 %s D(c) - D(0) = c times the box mass on the new points: max diff %.1e (size %.1e)' % (p, np.abs((add[p][0] - base[p][0]) - ref/(rho[p]*h*h)).max(), np.abs(ref/(rho[p]*h*h)).max()))
