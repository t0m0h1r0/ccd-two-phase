"""made records (no run) through the judge of plan 1.  usage: energy_lines.py PLAN1.md   (the judge is taken from the python block of the plan)"""
import sys, re, numpy as np
src = re.search(r"```python\n(.*?)```", open(sys.argv[1]).read(), re.S).group(1); J = {"__name__": "judge"}; exec(src, J); judge, literal, table = J["judge"], J["literal"], J["table"]
def make(M=24, E0=.2, D=.028, q=9.4e-11, extra=0., seam=0., work=0., visc=1., front=False):
    """kinetic energy falls by D/M per step; extra = part of the dissipation lost once more in the projection; seam = sum of the seam gains / D; visc = real viscosity over the right one; work = energy put in by a wrong load, booked as work."""
    r, b = {}, E0
    for k in range(1, M + 1):
        v = visc*D/M; w = work*D/M; a = b + w - v - extra*D/M; r[k] = dict(k=k, E_step=dict(before=b, after=a, visc=v), work=w, dsurf=0., q_mid=q, q_end=q, st_E=b); b = a + seam*D*((k == 1) if front else 1/M)
    return r
def show(t, r): o, j = table(r); V, T = sum(o[k]["v"] for k in o), sum(o[k]["tol"] for k in o); print(f"{t:66s} {judge(r, len(r), True)} | literal {literal(r)} | V/T {V/T:.1e} E(T)/E(0) {r[len(r)]['E_step']['after']/r[1]['E_step']['before']:.3f}")
show("right", make()); show("projection loses 50 % of the dissipation once more", make(extra=.5)); show("projection loses 300 % more", make(extra=3.)); show("viscosity 10 times too small", make(visc=.1)); show("wrong load feeds energy, booked as work (3 x dissipation)", make(work=3.))
show("seams give .09 % of the dissipation", make(seam=.0009)); show("same, all in the first seam", make(seam=.0009, front=True)); show("seams give 1 %, solver residual 9.4e-11", make(seam=.01)); show("seams give 1 %, solver residual 9.0e-6", make(seam=.01, q=9.0e-6))
D = 1.5e-6
for q in (3e-13, 1.5e-11): show(f"P-S size (E 107, dissipation 1.5e-6, 320 steps), q {q:.0e}, seams .5 %", make(M=320, E0=107., D=D, q=q, seam=.005))
A = np.pi*.26**2
for r in (1., 1e-2, 1e-3): EL = .25*r*A; print(f"density of the inside {r:g}: kinetic energy of the inside {EL:.2e} (mean of u^2 = 1/2); a gain of 2.8e-5 there is velocity x {np.sqrt(1 + 2.8e-5/EL):.3f}")
k2 = (2*np.pi)**2; Q = .25*np.exp(-4*.01*k2*np.array([0, .075])); print("dissipation of the vortex over T = .075:", Q[0] - Q[1], "h^4 x 9.3 at 24:", 9.3/24**4)
