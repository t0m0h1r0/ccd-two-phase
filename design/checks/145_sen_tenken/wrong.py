"""wrong answers for the n = 3 wave: s = -beta + i omega of other problems, and the relative distance from the right one."""
from mode import root, F
kw = dict(M=12, nc=60); s0 = root(-3.5 + 9.7j, M=15, nc=75); p = lambda t, s: print(f"{t:44s} beta {-s.real:9.5f} omega {s.imag:9.5f}  d_beta {-s.real/-s0.real - 1:+.2%} d_omega {s.imag/s0.imag - 1:+.3%} |ds|/|s| {abs(s - s0)/abs(s0):.3%}")
p("right", s0)
for t, k in (("no box", dict(box=False)), ("density ratio 100", dict(rin=1e-2, **kw)), ("density ratio 1e6", dict(rin=1e-6, **kw)), ("density ratio 1", dict(rin=1., **kw)), ("inner viscosity 1e-5", dict(muin=1e-5, **kw)), ("inner viscosity x 0.9", dict(muin=.009, **kw)), ("outer viscosity x 0.9", dict(muout=.009, **kw)), ("both viscosities x 0.99", dict(muin=.0099, muout=.0099, **kw)), ("gamma x 0.99", dict(g=.099, **kw)), ("R x 1.001", dict(R=.26026, **kw)), ("nearly inviscid (mu 1e-6), no box", dict(muin=1e-6, muout=1e-6, box=False)), ("heavy inside, light outside (nu_out 10), no box", dict(rin=1., rout=1e-3, box=False))): p(t, root(-3.5 + 9.7j if "inviscid" not in t else -.01 + 11.6j, **k))
f, r, e = F(s0, M=15, nc=75, full=True); print("mode content", {m: complex(round(complex(v).real, 5), round(complex(v).imag, 5)) for m, v in list(e.items())[:5]})
s2 = root(-1 + 5j, n=2, box=False); print("n = 2, no box", s2)
