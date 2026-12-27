/* The same formulas as T3.vel, T3.flow, theta.one (with fastA.near and the 16-point kernel of fastpy.ev) and Bop.T of crest/step, point by point (quad.py calls it; tool row 6 compares it with the gate's
   own arrays). Differences by intention: every fixed point stops at its own point and not at the slowest one, and the nearest sample is searched among every 4th one first. */
#include <math.h>
#include <complex.h>
#undef I
typedef double complex C; typedef long I;
typedef struct { I n, H, nd, off; const double *Y; const signed char *miss; const I *lut; double ux, uy; } Fld;   /* Y: padded coefficients (n+5)^2, first node -2 */
static double F0[36], F1[36];
void basis(const double *a, const double *b) { for (int i = 0; i < 36; i++) { F0[i] = a[i]; F1[i] = b[i]; } }
static inline void s1(double t, double n, double *a, double *b) {
    double p[6]; p[0] = 1; for (int i = 1; i < 6; i++) p[i] = p[i-1]*t;
    for (int j = 0; j < 6; j++) { double u = 0, v = 0; for (int i = 0; i < 6; i++) { u += p[i]*F0[6*i+j]; v += p[i]*F1[6*i+j]; } a[j] = u; b[j] = v*n; } }
typedef struct { I i, k; double x0[6], x1[6], y0[6], y1[6]; } Loc;
static inline void loc(I n, double x, double y, Loc *l) { double X = x*n, Y = y*n, i = floor(X), k = floor(Y); s1(X - i, n, l->x0, l->x1); s1(Y - k, n, l->y0, l->y1); l->i = (((I)i % n) + n) % n; l->k = (((I)k % n) + n) % n; }
static inline int val(const Fld *f, const Loc *l, double *u, double *v) {
    I W = f->n + 5; double a = 0, b = 0; int bad = 0;
    for (int p = 0; p < 6; p++) { const double *c = f->Y + (l->i + p)*W + l->k; const signed char *m = f->miss + (l->i + p)*W + l->k; double s = 0, t = 0; for (int q = 0; q < 6; q++) { s += c[q]*l->y1[q]; t += c[q]*l->y0[q]; bad |= m[q]; } a += l->x0[p]*s; b -= l->x1[p]*t; }
    *u = a + f->ux; *v = b + f->uy; return bad; }
static inline int vel(const Fld *f, double x, double y, double *u, double *v) { Loc l; loc(f->n, x, y, &l); return val(f, &l, u, v); }
static int flow(const Fld *f, double x, double y, double tau, double *X, double *Y) {
    double a = x, b = y, u, v, ch; int bad = 0; for (int it = 0; it < 60; it++) { bad = vel(f, (x + a)/2, (y + b)/2, &u, &v); double an = x + tau*u, bn = y + tau*v; ch = fmax(fabs(an - a), fabs(bn - b)); a = an; b = bn; if (ch < 8e-16) break; }
    *X = a; *Y = b; return bad; }
static void scat(const Fld *f, const Loc *l, double fu, double fv, double *a) {
    I n = f->n; for (int p = 0; p < 6; p++) { I i = (l->i + p - 2 + n) % n; double s = fu*l->x0[p], t = -fv*l->x1[p]; for (int q = 0; q < 6; q++) { I j = f->lut[i*n + (l->k + q - 2 + n) % n]; if (j >= 0) a[f->off + j] += s*l->y1[q] + t*l->y0[q]; } }
    if (f->H) { a[f->off + f->nd] += fu; a[f->off + f->nd + 1] += fv; } }
/* Theta: one (G, e). z: the n samples; g0, g1, g2: 4n grids of the 0th-2nd derivatives; q0, q1: grids of e' - mean and of its primitive; K: 18 x 16 Chebyshev table */
typedef struct { I n; double W, cc; const C *z, *g0, *g1, *g2, *q0, *q1; const double *K; } Th;
static inline void ker(const Th *t, double p, double *w, I *j0) { I M = 4*t->n; double x = p*M/(2*M_PI), j = floor(x), s = 2*(x - j) - 1, V[18]; V[0] = 1; V[1] = s; for (int q = 2; q < 18; q++) V[q] = 2*s*V[q-1] - V[q-2];
    for (int a = 0; a < 16; a++) w[a] = 0; for (int q = 0; q < 18; q++) for (int a = 0; a < 16; a++) w[a] += V[q]*t->K[16*q + a]; *j0 = (I)j; }
static inline C sum(const Th *t, const C *g, const double *w, I j) { I M = 4*t->n; const double *h = (const double *)g; double a = 0, b = 0; for (int q = 0; q < 16; q++) { I i = (((j + 8 - q) % M) + M) % M; a += w[q]*h[2*i]; b += w[q]*h[2*i+1]; } return a + _Complex_I*b; }
static C push(const Th *t, C z, double *p, int first) {
    double w[16]; I j; if (first) { I n = t->n, b = 0; double m = 1e300; for (I i = 0; i < n; i += 4) { double x = creal(t->z[i]) - creal(z), y = cimag(t->z[i]) - cimag(z), d = x*x + y*y; if (d < m) { m = d; b = i; } }
        I b0 = b; m = 1e300; for (I i = b0 - 8; i <= b0 + 8; i++) { I c = ((i % n) + n) % n; double x = creal(t->z[c]) - creal(z), y = cimag(t->z[c]) - cimag(z), d = x*x + y*y; if (d < m) { m = d; b = c; } } *p = 2*M_PI/n*b; }
    C q, a, b; for (int it = 0; it < 8; it++) { ker(t, *p, w, &j); q = sum(t, t->g0, w, j) - z; a = sum(t, t->g1, w, j); b = sum(t, t->g2, w, j); double na = creal(a)*creal(a) + cimag(a)*cimag(a), d = creal(conj(q)*a)/(na + creal(conj(q)*b)); d = d > .05 ? .05 : d < -.05 ? -.05 : d; *p -= d; if (fabs(d) < 1e-9) break; }
    ker(t, *p, w, &j); q = sum(t, t->g0, w, j); a = sum(t, t->g1, w, j); b = sum(t, t->g2, w, j); double A = cabs(a), W = t->W; C nr = -_Complex_I*t->cc*a/A; double d = creal(conj(nr)*(z - q)), k = t->cc*cimag(conj(a)*b)/(A*A*A); if (fabs(d) >= W) return 0;
    double r = 1 - d*d/(W*W); C g = creal(sum(t, t->q0, w, j))*r*r*r*a/(A*A*(1 + k*d)) + creal(sum(t, t->q1, w, j))*(-6*d/(W*W)*r*r)*nr; return -_Complex_I*g; }
static C one(const Th *t, C x) {
    double m = 1e300; for (I i = 0; i < t->n; i += 4) { double a = creal(t->z[i]) - creal(x), b = cimag(t->z[i]) - cimag(x), d = a*a + b*b; if (d < m) m = d; } if (!(sqrt(m) < 1.2*t->W)) return x;
    C X = x; double p = 0; for (int it = 0; it < 40; it++) { C Y = x + push(t, (x + X)/2, &p, it == 0); double ch = cabs(Y - X); X = Y; if (ch < 1e-15) break; } return X; }
/* returns the weight of the points outside the dofs; a, b: loads; X1 (optional): carried points */
double loads(I np, const double *x, const double *y, const double *w, double rho, double tau, const Fld *f0, const Fld *fm, const Fld *f1, I nt, const Th *t, double *a, double *b, double *X1) {
    /* f0: y_n on S0 ; fm: y_m on Sm ; f1: y_{n+1} on S1 (NULL: stage only) */
    double out = 0;
    for (I i = 0; i < np; i++) { double u0, v0, um, vm, X, Y; int bad = vel(f0, x[i], y[i], &u0, &v0); bad |= flow(f0, x[i], y[i], tau/2, &X, &Y); Loc l; loc(fm->n, X, Y, &l); bad |= val(fm, &l, &um, &vm); double r = rho*w[i]; scat(fm, &l, r*(u0 - um), r*(v0 - vm), a);
        if (f1) { bad |= flow(fm, x[i], y[i], tau, &X, &Y); C z = X + _Complex_I*Y; for (I q = 0; q < nt; q++) z = one(t + q, z); double u, v; loc(f1->n, creal(z), cimag(z), &l); bad |= val(f1, &l, &u, &v); scat(f1, &l, r*(2*um - u0 - u), r*(2*vm - v0 - v), b); if (X1) { X1[2*i] = creal(z); X1[2*i+1] = cimag(z); } }
        if (bad) out += w[i]; }
    return out; }
