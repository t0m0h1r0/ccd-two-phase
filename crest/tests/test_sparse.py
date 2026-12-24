"""The compressed rows of k_numba.sparse must equal the dense matrices of the same kernels bit for bit, also with nodes without a number."""
import numpy as np, pytest, scipy.sparse as sps
K = pytest.importorskip("crest_proto.k_numba")
from test_kernels import F
@pytest.mark.parametrize("holes", [0, 3])
@pytest.mark.parametrize("nc", [0, 2])
@pytest.mark.parametrize("visc", [False, True])
def test_rows(holes, nc, visc):
    N, off = 12, 4; lut = np.full((N, N), -1); keep = np.ones(N*N, bool); keep[30:30 + holes] = False; lut.ravel()[keep] = np.arange(keep.sum()); nn = int(keep.sum()); nd = off + nn + nc; x, z, w = np.random.default_rng(5).random((3, 700)); s = (lut, off, nc, nd); M = np.zeros((nd, nd))
    if visc: K.viscous(s, x, z, w, .3, F, M)
    else: K.assemble(s, x, z, w, 2.0, F, M)
    v, i, p = K.sparse(s, x, z, w, *((1.2, .3) if visc else (2.0, 2.0)), F, visc); S = sps.csr_array((v, i, p), shape=(nn + nc, nd)); assert (S.toarray() == M[off:]).all() and np.abs(M[off:]).max() > 0
