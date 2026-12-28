"""線 10t の差の見込み：線形の固有の形 a = Re(e^{-i pi/4 + s t}) に中点則だけを当てた時の、続く歩の数の差（a の単位の 2 乗平均）。
空間の誤り・床・振幅の 2 乗の分は入らない。s は紙の外から受け取った数（N 計算の読み）で、ここでは確かめない。"""
import numpy as np
t = np.arange(1, 16)/40; p = np.exp(-.25j*np.pi); q = lambda e: np.sqrt(np.mean(e**2))
def a(s, M): z = s*.375/M; return (p*((1 + z/2)/(1 - z/2))**np.rint(t*M/.375)).real
for name, s in (("軽い滴", -3.513 + 9.734j), ("重い滴", -2.572 + 10.969j)):
    ex = (p*np.exp(s*t)).real; r = [a(s, M) for M in (60, 120, 240, 480)]; d = [q(r[i] - r[i + 1]) for i in range(3)]
    print(name, "|s|^3 = %.0f" % abs(s)**3, "誤差(480) = %.2e" % q(r[3] - ex), "Δ1..3 = %.2e %.2e %.2e" % tuple(d), "比 %.3f %.3f" % (d[0]/d[1], d[1]/d[2]), "a の 2 乗平均 %.3f" % q(ex), "Δ3/それ = %.2e" % (d[2]/q(ex)))
