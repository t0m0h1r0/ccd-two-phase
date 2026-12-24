//! One cluster of the point work: carry points by the implicit midpoint rule, evaluate the basis there, add up the small matrices.
//! Same loops and order of operations as python/k_numba.py. No unsafe, no fast-math.
use numpy::{PyArray1, PyReadonlyArray1, PyReadonlyArray2, PyReadwriteArray1, PyReadwriteArray2, ToPyArray};
use pyo3::{exceptions::PyValueError, prelude::*};
use rayon::prelude::*;

type Poly = [[f64; 6]; 6];

/// velocity space of one phase: node numbers (-1 = none), first column, number of constant columns (0 or 2) after the nodes
struct Space<'a> { lut: &'a [i64], n: usize, off: usize, nc: usize, nodes: usize }

/// the 6 x 6 local functions at one point: values and first derivatives in x and z, wrapped node indices
struct Local { a0: [f64; 6], a1: [f64; 6], b0: [f64; 6], b1: [f64; 6], ii: [usize; 6], kk: [usize; 6] }

fn basis(t: f64, f: &Poly, n: f64) -> ([f64; 6], [f64; 6]) {
    let (mut p, mut d) = (f[5], [0.0; 6]);
    for q in (0..5).rev() {
        for a in 0..6 { d[a] = d[a] * t + p[a]; p[a] = p[a] * t + f[q][a]; }
    }
    for a in 0..6 { d[a] *= n; }
    (p, d)
}

impl Space<'_> {
    fn local(&self, x: f64, z: f64, f: &Poly) -> Local {
        let n = self.n as f64;
        let (xs, zs) = (x * n, z * n);
        let (i, k) = (xs.floor(), zs.floor());
        let ((a0, a1), (b0, b1)) = (basis(xs - i, f, n), basis(zs - k, f, n));
        let wrap = |i: f64| std::array::from_fn(|a| (i as i64 + a as i64 - 2).rem_euclid(self.n as i64) as usize);
        Local { a0, a1, b0, b1, ii: wrap(i), kk: wrap(k) }
    }
    fn node(&self, i: usize, k: usize) -> i64 { self.lut[i * self.n + k] }
    fn constants(&self, y: &[f64]) -> (f64, f64) {
        if self.nc == 0 { (0.0, 0.0) } else { (y[self.off + self.nodes], y[self.off + self.nodes + 1]) }
    }
    /// velocity at one point; the flag says that a node without a number was met (its value is taken as 0)
    fn velocity(&self, l: &Local, y: &[f64], e: (f64, f64)) -> (f64, f64, bool) {
        let (mut u, mut v, mut bad) = (0.0, 0.0, false);
        for a in 0..6 {
            let row = &self.lut[l.ii[a] * self.n..(l.ii[a] + 1) * self.n];
            let (mut p, mut q) = (0.0, 0.0);
            for b in 0..6 {
                let j = row[l.kk[b]];
                if j < 0 { bad = true } else { let c = y[self.off + j as usize]; p += c * l.b1[b]; q += c * l.b0[b]; }
            }
            u += l.a0[a] * p;
            v -= l.a1[a] * q;
        }
        (u + e.0, v + e.1, bad)
    }
}

fn velocities(s: &Space, y: &[f64], x: &[f64], z: &[f64], f: &Poly) -> (Vec<f64>, Vec<f64>, usize) {
    let e = s.constants(y);
    let (mut u, mut v) = (vec![0.0; x.len()], vec![0.0; x.len()]);
    let bad = (&mut u, &mut v, x, z).into_par_iter().with_min_len(1024).map(|(u, v, &x, &z)| {
        let r = s.velocity(&s.local(x, z, f), y, e);
        *u = r.0; *v = r.1; r.2 as usize
    }).sum();
    (u, v, bad)
}

/// implicit midpoint X = x + tau w((x + X)/2); every point makes the same number of sweeps, the largest change stops them
fn carry_points(s: &Space, y: &[f64], x: &[f64], z: &[f64], tau: f64, f: &Poly, tol: f64, nmax: usize) -> (Vec<f64>, Vec<f64>, f64, usize, usize) {
    let e = s.constants(y);
    let (mut xn, mut zn, mut ch, mut bad, mut it) = (x.to_vec(), z.to_vec(), f64::INFINITY, 0, 0);
    while it < nmax && !(ch < tol) {
        it += 1;
        (ch, bad) = (&mut xn, &mut zn, x, z).into_par_iter().with_min_len(1024).map(|(px, pz, &x, &z)| {
            let (u, v, b) = s.velocity(&s.local((x + *px) / 2.0, (z + *pz) / 2.0, f), y, e);
            let (qx, qz) = (x + tau * u, z + tau * v);
            let c = (qx - *px).abs().max((qz - *pz).abs());
            *px = qx; *pz = qz;
            (c, b as usize)
        }).reduce(|| (0.0, 0), |a, b| (a.0.max(b.0), a.1 + b.1));
    }
    (xn, zn, ch, it, bad)
}

/// second derivatives of the 6 local functions
fn second(t: f64, f: &Poly, n: f64) -> [f64; 6] {
    std::array::from_fn(|a| (((20.0 * f[5][a]) * t + 12.0 * f[4][a]) * t + 6.0 * f[3][a]) * t + 2.0 * f[2][a]).map(|v| v * n * n)
}

/// value rows (u, v) of the 36 + 2 functions at one point
fn value_rows<const K: usize>(q: &Local, _: f64, _: f64, r: &mut [[f64; K]; 2]) {
    for a in 0..6 { for b in 0..6 { r[0][6 * a + b] = q.a0[a] * q.b1[b]; r[1][6 * a + b] = -q.a1[a] * q.b0[b]; } }
    if K == 38 { r[0][36] = 1.0; r[1][37] = 1.0; }
}

/// m += sum_p w_p sum_r g_r (row_r row_r^T): points sorted by cell, one dense block per cell, then the scatter
fn add_blocks<const K: usize>(s: &Space, x: &[f64], z: &[f64], w: &[f64], g: [f64; 2], f: &Poly, rows: impl Fn(&Local, f64, f64, &mut [[f64; K]; 2]) + Sync, m: &mut [f64], nd: usize) {
    let n = s.n;
    let id = |t: f64| ((t * n as f64).floor() as i64).rem_euclid(n as i64) as usize;
    let cell: Vec<usize> = x.iter().zip(z).map(|(&x, &z)| id(x) * n + id(z)).collect();
    let mut start = vec![0usize; n * n + 1];
    for &c in &cell { start[c + 1] += 1; }
    let act: Vec<usize> = (0..n * n).filter(|&c| start[c + 1] > 0).collect();
    for c in 0..n * n { start[c + 1] += start[c]; }
    let (mut pos, mut order) = (start.clone(), vec![0usize; x.len()]);
    for (p, &c) in cell.iter().enumerate() { order[pos[c]] = p; pos[c] += 1; }
    let blocks: Vec<([[f64; K]; K], [i64; K])> = act.par_iter().map(|&c| {
        let (mut l, mut col, mut u) = ([[0.0; K]; K], [-1i64; K], [[0.0; K]; 2]);
        if K == 38 { col[36] = (s.off + s.nodes) as i64; col[37] = col[36] + 1; }
        for (h, &p) in order[start[c]..start[c + 1]].iter().enumerate() {
            let q = s.local(x[p], z[p], f);
            rows(&q, x[p], z[p], &mut u);
            let (g0, g1) = (w[p] * g[0], w[p] * g[1]);
            for r in 0..K {
                let (gu, gv) = (g0 * u[0][r], g1 * u[1][r]);
                for t in 0..K { l[r][t] += gu * u[0][t] + gv * u[1][t]; }
            }
            if h == 0 {
                for a in 0..6 { for b in 0..6 { let j = s.node(q.ii[a], q.kk[b]); if j >= 0 { col[6 * a + b] = s.off as i64 + j; } } }
            }
        }
        (l, col)
    }).collect();
    for (l, col) in &blocks {
        for r in 0..K {
            if col[r] < 0 { continue; }
            let row = &mut m[col[r] as usize * nd..(col[r] as usize + 1) * nd];
            for t in 0..K { if col[t] >= 0 { row[col[t] as usize] += l[r][t]; } }
        }
    }
}

fn poly(f: &PyReadonlyArray2<f64>) -> PyResult<Poly> {
    let f = f.as_slice()?;
    if f.len() != 36 { return Err(PyValueError::new_err("F must be 6 x 6")); }
    Ok(std::array::from_fn(|p| std::array::from_fn(|a| f[6 * p + a])))
}
fn space<'a>(lut: &'a PyReadonlyArray2<i64>, off: usize, nc: usize, ndof: usize) -> PyResult<Space<'a>> {
    let (n, l) = (lut.shape()[0], lut.as_slice()?);
    let nodes = l.iter().max().map_or(0, |&m| (m + 1) as usize);
    if l.len() != n * n || !(nc == 0 || nc == 2) || off + nodes + nc > ndof { return Err(PyValueError::new_err("space does not fit")); }
    Ok(Space { lut: l, n, off, nc, nodes })
}
fn same(n: usize, v: &[usize]) -> PyResult<()> { if v.iter().all(|&m| m == n) { Ok(()) } else { Err(PyValueError::new_err("lengths differ")) } }
type A1<'p> = Bound<'p, PyArray1<f64>>;
use numpy::PyUntypedArrayMethods;

#[pyfunction]
#[pyo3(signature = (lut, off, nc, y, x, z, f))]
fn vel<'p>(py: Python<'p>, lut: PyReadonlyArray2<i64>, off: usize, nc: usize, y: PyReadonlyArray1<f64>, x: PyReadonlyArray1<f64>, z: PyReadonlyArray1<f64>, f: PyReadonlyArray2<f64>) -> PyResult<(A1<'p>, A1<'p>, usize)> {
    let (s, y, x, z, f) = (space(&lut, off, nc, y.len())?, y.as_slice()?, x.as_slice()?, z.as_slice()?, poly(&f)?);
    same(x.len(), &[z.len()])?;
    let (u, v, b) = py.detach(|| velocities(&s, y, x, z, &f));
    Ok((u.to_pyarray(py), v.to_pyarray(py), b))
}
#[pyfunction]
fn carry<'p>(py: Python<'p>, lut: PyReadonlyArray2<i64>, off: usize, nc: usize, y: PyReadonlyArray1<f64>, x: PyReadonlyArray1<f64>, z: PyReadonlyArray1<f64>, tau: f64, f: PyReadonlyArray2<f64>, tol: f64, nmax: usize) -> PyResult<(A1<'p>, A1<'p>, f64, usize, usize)> {
    let (s, y, x, z, f) = (space(&lut, off, nc, y.len())?, y.as_slice()?, x.as_slice()?, z.as_slice()?, poly(&f)?);
    same(x.len(), &[z.len()])?;
    let (a, b, ch, it, bad) = py.detach(|| carry_points(&s, y, x, z, tau, &f, tol, nmax));
    Ok((a.to_pyarray(py), b.to_pyarray(py), ch, it, bad))
}
#[pyfunction]
fn assemble(py: Python, lut: PyReadonlyArray2<i64>, off: usize, nc: usize, x: PyReadonlyArray1<f64>, z: PyReadonlyArray1<f64>, w: PyReadonlyArray1<f64>, rho: f64, f: PyReadonlyArray2<f64>, mut m: PyReadwriteArray2<f64>) -> PyResult<()> {
    let nd = m.shape()[0];
    let (s, x, z, w, f, m) = (space(&lut, off, nc, nd)?, x.as_slice()?, z.as_slice()?, w.as_slice()?, poly(&f)?, m.as_slice_mut()?);
    same(x.len(), &[z.len(), w.len()])?;
    same(nd * nd, &[m.len()])?;
    py.detach(|| if nc == 2 { add_blocks::<38>(&s, x, z, w, [rho; 2], &f, value_rows, m, nd) } else { add_blocks::<36>(&s, x, z, w, [rho; 2], &f, value_rows, m, nd) });
    Ok(())
}
/// a += int 2 mu D:D over the points = sum w (4 mu u_x u_x' + mu (u_y + v_x)(u_y + v_x)')
#[pyfunction]
fn viscous(py: Python, lut: PyReadonlyArray2<i64>, off: usize, nc: usize, x: PyReadonlyArray1<f64>, z: PyReadonlyArray1<f64>, w: PyReadonlyArray1<f64>, mu: f64, f: PyReadonlyArray2<f64>, mut m: PyReadwriteArray2<f64>) -> PyResult<()> {
    let nd = m.shape()[0];
    let (s, x, z, w, f, m) = (space(&lut, off, nc, nd)?, x.as_slice()?, z.as_slice()?, w.as_slice()?, poly(&f)?, m.as_slice_mut()?);
    same(x.len(), &[z.len(), w.len()])?;
    same(nd * nd, &[m.len()])?;
    let n = s.n as f64;
    let rows = |q: &Local, x: f64, z: f64, r: &mut [[f64; 36]; 2]| {
        let (a2, b2) = (second(x * n - (x * n).floor(), &f, n), second(z * n - (z * n).floor(), &f, n));
        for a in 0..6 { for b in 0..6 { r[0][6 * a + b] = q.a1[a] * q.b1[b]; r[1][6 * a + b] = q.a0[a] * b2[b] - a2[a] * q.b0[b]; } }
    };
    py.detach(|| add_blocks::<36>(&s, x, z, w, [4.0 * mu, mu], &f, rows, m, nd));
    Ok(())
}
#[pyfunction]
fn load(py: Python, lut: PyReadonlyArray2<i64>, off: usize, nc: usize, x: PyReadonlyArray1<f64>, z: PyReadonlyArray1<f64>, w: PyReadonlyArray1<f64>, rho: f64, tu: PyReadonlyArray1<f64>, tv: PyReadonlyArray1<f64>, y: PyReadonlyArray1<f64>, f: PyReadonlyArray2<f64>, mut r: PyReadwriteArray1<f64>) -> PyResult<()> {
    let (s, x, z, w, tu, tv, y, f, r) = (space(&lut, off, nc, y.len())?, x.as_slice()?, z.as_slice()?, w.as_slice()?, tu.as_slice()?, tv.as_slice()?, y.as_slice()?, poly(&f)?, r.as_slice_mut()?);
    same(x.len(), &[z.len(), w.len(), tu.len(), tv.len()])?;
    same(y.len(), &[r.len()])?;
    py.detach(|| {
        let e = s.constants(y);
        let size = x.len().div_ceil(rayon::current_num_threads()).max(1);
        let parts: Vec<Vec<f64>> = (0..x.len().div_ceil(size)).into_par_iter().map(|t| {
            let mut o = vec![0.0; y.len()];
            for p in t * size..((t + 1) * size).min(x.len()) {
                let l = s.local(x[p], z[p], &f);
                let (u, v, _) = s.velocity(&l, y, e);
                let g = w[p] * rho;
                let (du, dv) = (g * (tu[p] - u), g * (tv[p] - v));
                for a in 0..6 { for b in 0..6 {
                    let j = s.node(l.ii[a], l.kk[b]);
                    if j >= 0 { o[s.off + j as usize] += du * l.a0[a] * l.b1[b] - dv * l.a1[a] * l.b0[b]; }
                } }
                if s.nc == 2 { o[s.off + s.nodes] += du; o[s.off + s.nodes + 1] += dv; }
            }
            o
        }).collect();
        for o in &parts { for (r, o) in r.iter_mut().zip(o) { *r += o; } }
    });
    Ok(())
}
#[pyfunction]
fn threads(n: usize) -> PyResult<()> { rayon::ThreadPoolBuilder::new().num_threads(n).build_global().map_err(|e| PyValueError::new_err(e.to_string())) }

#[pymodule]
fn crest_proto_core(m: &Bound<PyModule>) -> PyResult<()> {
    m.add_function(wrap_pyfunction!(vel, m)?)?;
    m.add_function(wrap_pyfunction!(carry, m)?)?;
    m.add_function(wrap_pyfunction!(assemble, m)?)?;
    m.add_function(wrap_pyfunction!(viscous, m)?)?;
    m.add_function(wrap_pyfunction!(load, m)?)?;
    m.add_function(wrap_pyfunction!(threads, m)?)
}
