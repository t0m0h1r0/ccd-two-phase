"""tool rows of karui.py: phi~, exactness of the light field in the space, order of a smooth case."""
import numpy as np, karui as K
print("phi~(0,1,2) - (8/15, 2/9, 1/90):", K.phi(np.array([0., 1., 2.]), 0) - np.array([8/15, 2/9, 1/90])); print("phi~'(1), phi~''(0) - (-2/5, -9/10):", K.phi(np.array([1.]), 1) + .4, K.phi(np.array([0.]), 2) + .9)
for f, n in ((K.swirl, "swirl"), (K.slab, "slab")):
    o, w, q = f(12, 48); print(n, "start: |u0 - exact|_L =", np.sqrt(w @ (o[0][1] - q["exact"](0.))**2), " |u|_L =", np.sqrt(w @ q["exact"](0.)**2))
# largest eigenvalue of the viscous form (h = 1, nu = 1): 1-d form u'v' on u = psi', and the 2-d symbol of curl psi
def sym(th):
    k = th + 2*np.pi*np.arange(-60, 61); s = np.sinc(k/2/np.pi); F = s**6 - (k**2*s**6)/60; return [np.sum(F**2*k**(2*d)) for d in range(3)]
t = np.linspace(1e-3, np.pi, 200); m = np.array([sym(a) for a in t]); print("1-d max of m2/m1:", (m[:, 2]/m[:, 1]).max())
m0, m1, m2 = m.T; Q = (m2[:, None]*m0 + 2*m1[:, None]*m1 + m0[:, None]*m2)/(m1[:, None]*m0 + m0[:, None]*m1); i = np.unravel_index(Q.argmax(), Q.shape); print("2-d max of |D|^2 form / mass:", Q.max(), "at theta =", t[i[0]], t[i[1]])
