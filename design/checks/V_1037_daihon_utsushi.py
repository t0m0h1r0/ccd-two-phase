"""V の確かめ（#1037 段 2）：台本の写しを作る。始めの速度を、別の一定の速度に替える（設定の問題の場 D.uref は None にして、呼べば止まる）。だから本番の Q・Q_n は作れない。
  utsushi.py 元 先 替え ...    替え＝名（下の表）。名が無ければ一定の速度への替えだけ"""
import os, sys
src = open(sys.argv[1], encoding="utf-8").read()
def kae(a, b, n=1):
    global src; assert src.count(a) == n, (a, src.count(a)); src = src.replace(a, b)
kae("assert T3.TAU == TAU and T3.a == R", "assert T3.TAU == TAU and T3.a == R; D.uref = None; T3.uref = None")
kae("y0 = hajime(D.uref)", "y0 = hajime(lambda x, y, t: (np.full(len(x), 1/np.sqrt(5.)), np.full(len(x), -2/np.sqrt(5.))))")
kae('tooshi(y0, "測りが動いた事", True)', 'tooshi(y0, "測りが動いた事", False)')      # 一定の速度では注 2 が当たり、終わりの行を通らないので
KAE = {"L荷重落ち": ('return dict(q=q, B=B, M=Mg, Gm=Z.T @ Mg @ Z)', 'q.w = {**q.w, "L": 0*q.w["L"]} if p is not None else q.w; return dict(q=q, B=B, M=Mg, Gm=Z.T @ Mg @ Z)'),
       "回しの符号": ("fu[i], fv[i] = t.real*ux + t.imag*uy, t.real*vx + t.imag*vy", "fu[i], fv[i] = t.real*ux + t.imag*vx, t.real*uy + t.imag*vy"),
       "chi落ち": ("+ C.ev(s, 0, FE).real*(-6*d/W**2*r**2)*C.normal(t)", "+ 0*C.ev(s, 0, FE).real*(-6*d/W**2*r**2)*C.normal(t)")}
for k in sys.argv[3:]: kae(*KAE[k])
os.makedirs(os.path.dirname(sys.argv[2])); open(sys.argv[2], "w", encoding="utf-8").write(src); print("写した", sys.argv[3:])
