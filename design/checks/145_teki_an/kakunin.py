"""checks of the points raised by the second reader (145_sen_tenken.md, plan 2). Known curves, formulas and made-up errors only; no step, no record."""
import numpy as np, disp
from equil import equil, parts, vec, OPS
from uneven import interp, Len, area_quad, evalz, R
Z = .5473+.5119j
def phat(c):
    """d.gradL/(d.gradA), d = M^-1 gradA (note 190, sections 5 and 7), over 1/sqrt(A/pi)"""
    v = vec(c); gL, gA, *_ = parts(v); o = OPS[len(c)]; sp = np.hypot(o.dP @ v[0::2], o.dP @ v[1::2]); M = (o.P*(o.W*sp)[:, None]).T @ o.P; d = np.zeros(2*len(c))
    for q in (0, 1): d[q::2] = np.linalg.solve(M, gA[q::2])
    return (d @ gL)/(d @ gA)*np.sqrt(area_quad(c)/np.pi)-1
out = {}
for N in (24, 36, 48):
    n = 2*N//3; t = 2*np.pi*np.arange(n)/n; s = np.arange(0, n, 1/64); c2 = interp(Z+R*np.exp(1j*(t+.02*np.sin(2*t+.7)))); c1 = equil(c2)[0]; th = 2*np.pi/n; row = []
    for nm, c in (('S0', interp(Z+R*np.exp(1j*t))), ('S1', c1), ('S2', c2)):
        r = np.abs(evalz(c, s)-Z); ex = Len(c)-2*np.sqrt(np.pi*area_quad(c)); row.append((phat(c), -ex/Len(c), np.abs(r/np.sqrt(area_quad(c)/np.pi)-1).max())); print('N %d %s  p/(g/R)-1 %+.2e  -(L excess)/L %+.2e  shape off the circle/R %.2e' % (N, nm, *row[-1]))
    out[N] = row; print('   polygon of the same n: p/(g/R_area)-1 %+.2e, shape %.1e; 4th order curve, shape th^4/384 = %.1e; 4th order length rule th^4/2880 = %.1e; 6th order th^6/46080 = %.1e' % (np.sqrt(n*np.tan(np.pi/n)/np.pi)-1, 1-np.cos(np.pi/n), th**4/384, th**4/2880, th**6/46080))
sl = lambda a, b, x, y: np.log(a/b)/np.log(y/x)
for i, nm in ((1, 'S1'), (2, 'S2')): print(nm, 'slopes of the shape', *['%.2f' % sl(out[a][i][2], out[b][i][2], a, b) for a, b in ((24, 36), (36, 48))])
g = np.random.default_rng(1); x = np.log([24, 36, 48])
for w in (.05, .1, .2):
    for p in (1, 2, 3):
        C = np.log(1+w*g.uniform(-1, 1, (400000, 3)))-p*x; a, b, c = (C[:, 0]-C[:, 1])/np.log(1.5), (C[:, 1]-C[:, 2])/np.log(4/3), (C[:, 0]-C[:, 2])/np.log(2); print('order %d, constants +-%.0f%%: both neighbours >= 1.8: %.3f   24->48 >= 1.8: %.3f' % (p, 100*w, ((a >= 1.8) & (b >= 1.8)).mean(), (c >= 1.8).mean()))
s0 = disp.track(3, R, 1e-3, 1., .01, .01, .1)
for r in (180, 185, 190, 1e6): s = disp.track(3, R, 1/r, 1., .01, .01, .1); print('density ratio %g: decay %+.3f %%  frequency %+.3f %%' % (r, 100*(s.real/s0.real-1), 100*(s.imag/s0.imag-1)))
a = -3.51323226+9.73412177j; tt = np.arange(1, 31)/80; A = lambda q: ((q[0]+1j*q[1])*np.exp((q[2]+1j*q[3])*tt)).real; q0 = np.array([2**-.5, -2**-.5, a.real, a.imag]); J = np.stack([(A(q0+1e-6*e)-A(q0-1e-6*e))/2e-6 for e in np.eye(4)], 1); C = np.linalg.inv(J.T @ J); rm = np.sqrt((A(q0)**2).mean())
print('spread of a relative error E into (decay, frequency): %.2f %.2f; far crest at t = %.4f' % (np.sqrt(C[2, 2]*30)*rm/abs(a.real), np.sqrt(C[3, 3]*30)*rm/a.imag, (1.75*np.pi-np.angle(a))/a.imag))
for N in (24, 36): u = .01*1.8/N**6; print('stop line sum, N %d: one step %.1e, to T = .25: %.1e' % (N, 3*u, 3*u*.25*N*N/1.8))
