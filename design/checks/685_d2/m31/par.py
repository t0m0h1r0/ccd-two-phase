import sys;sys.dont_write_bytecode=True;sys.path.insert(0,"EXT_A/scratch-ba")
import numpy as np
from ba import S1
# S1(s,d)[k]: 番号 k-2 の基底の d 階。多項式の当てはめで 3 階を端まで読む
s=(1-np.cos(np.pi*(np.arange(12)+.5)/12))/2
M=12
def end(d,at):  # φ̃^{(d)} の片側の値：セル j の at 側、番号ごと
    V=np.linalg.lstsq(np.vander(s,6),S1(s,0),rcond=None)[0]
    return np.array([np.polyval(np.polyder(V[:,k],d) if d else V[:,k],at) for k in range(6)])
L=lambda d:np.r_[end(d,1.),0]   # 節点の左のセル：番号 -3..2
R=lambda d:np.r_[0,end(d,0.)]   # 右のセル：番号 -2..3
print('連続 0..2 階の跳び',[float(np.abs(R(d)-L(d)).max()) for d in range(3)])
j3=R(3)-L(3); j4=R(4)-L(4); v1=(L(1)+R(1))/2; v0=(L(0)+R(0))/2
print('[φ̃3]*60',np.round(j3*60,8)); print('[φ̃4]',np.abs(j4).max()); print('φ̃1 節点',np.round(v1,6))
def sym(a,b): # Σ_l (a·c)(b·c) の対称な相関
    r=np.convolve(a,b[::-1]);return np.abs(r+r[::-1]).max()/np.abs(np.outer(a,b)).max()
print('奇×偶 (φ̃1,[φ̃3])',sym(v1,j3),' 偶×偶 (φ̃0,[φ̃3])',sym(v0,j3))
