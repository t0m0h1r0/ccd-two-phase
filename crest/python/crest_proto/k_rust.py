"""Thin wrapper: the same call shapes as k_numpy / k_numba over the Rust module crest_proto_core."""
import numpy as np, crest_proto_core as R
def vel(sp, y, x, z, F): return R.vel(*sp[:3], y, x, z, F)
def carry(sp, y, x, z, tau, F, tol=8e-16, nmax=60): return R.carry(*sp[:3], y, x, z, tau, F, tol, nmax)
def assemble(sp, x, z, w, rho, F, M): R.assemble(*sp[:3], x, z, w, rho, F, M)
def viscous(sp, x, z, w, mu, F, A): R.viscous(sp[0], sp[1], 0, x, z, w, mu, F, A)
def load(sp, x, z, w, rho, tu, tv, y, F, r): R.load(*sp[:3], x, z, w, rho, tu, tv, y, F, r)
def stage(A, y, Bs, x, z, w, rho, tau, F, M): X, Z, ch, it, b = carry(A, y, x, z, tau, F); tu, tv, _ = vel(A, y, x, z, F); assemble(Bs, X, Z, w, rho, F, M); return X, Z, tu, tv, ch, it
threads = R.threads
