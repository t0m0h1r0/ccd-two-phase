"""circle interpolated at unevenly spaced nodes: length excess over the circle of the same area, and the bound of the false velocity sqrt(2 g (L - 2 sqrt(pi A))). No step of the scheme."""
import sys, os, numpy as np
os.environ.setdefault('N', '24'); os.environ.setdefault('NC', '16')
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '../../../crest/step'))
from t4 import pphi, Op, make_c, nodes
from curve import evalz, area_quad
R, g = .26, .1
def interp(z): n = len(z); return np.linalg.solve(np.stack([pphi(np.arange(n)*1.-m, n) for m in range(n)], 1), z)
def Len(c, ng=25): s, W = nodes(len(c), ng); return float(W @ np.abs(evalz(c, s, 1)))
if __name__ == "__main__":
  for d, k in ((0., 1), (.02, 2), (.04, 1), (.04, 2), (.08, 2), (.15, 2)):
      out = []
      for N in (24, 36, 48, 96):
          n = 2*N//3; t = 2*np.pi*np.arange(n)/n; th = t+d/k*np.sin(k*t+.7); c = interp(.5473+.5119j+R*np.exp(1j*th)); L, A = Len(c), area_quad(c); ex = L-2*np.sqrt(np.pi*A); s = np.arange(0, n, 1/64); sp = np.abs(evalz(c, s, 1))*N; r = np.abs(evalz(c, s)-(.5473+.5119j))/R-1
          o = Op(c); gA = np.zeros(2*n)
          for q in (0, 1): gA[q::2] = (o.P*o.W[:, None]*o.Nv[:, q:q+1]).sum(0)
          out.append((N, ex, np.sqrt(max(2*g*ex, 0)), np.abs(r).max(), sp.min(), sp.max()))
      b = [q[2] for q in out]; print('uneven %.2f wave %d' % (d, k)); [print('   N %3d  L excess %.3e  bound |u|_rho %.3e  shape error/R %.2e  spacing/h %.3f..%.3f' % q) for q in out]; print('   slopes of the bound', ['%.2f' % (np.log(b[i]/b[i+1])/np.log(out[i+1][0]/out[i][0])) if min(b[i], b[i+1]) > 0 else '-' for i in range(3)])
