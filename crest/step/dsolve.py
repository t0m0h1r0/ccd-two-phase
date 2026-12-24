"""(delta) solve pieces for R2 (moved out of scratch-r1/r1.py unchanged): longdouble reductions + double LU with longdouble residual refinement (12)."""
import numpy as np, scipy.linalg as _sl
LD_ = np.longdouble
CALLS = {"refine": 0, "red_ld": 0}
def refine(A_ld, rhs_ld, it=12):
    CALLS["refine"] += 1
    lu = _sl.lu_factor(A_ld.astype(float)); x = _sl.lu_solve(lu, rhs_ld.astype(float)).astype(LD_)
    for _ in range(it): x = x + _sl.lu_solve(lu, (rhs_ld - A_ld @ x).astype(float)).astype(LD_)
    return x
def red_ld(Za, G, Zb):
    CALLS["red_ld"] += 1
    assert np.abs(np.imag(Za)).max() == 0 and np.abs(np.imag(G)).max() == 0 and np.abs(np.imag(Zb)).max() == 0
    return np.real(Za).astype(LD_).T @ np.real(G).astype(LD_) @ np.real(Zb).astype(LD_)
