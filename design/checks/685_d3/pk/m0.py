from m import *
# 道具：①界面なし ②格子に平行な界面（1 次元の並びに近い。E-2 の c .13〜.67 と桁が合うか）e=.5
print('no interface',need(Ph((0.,0.),60.,True),(0,0),3,(.002,0)),flush=True)
big=Ph((0.,-1e5+.5),1e5,True); 
print('flat e=.5 normal',need(big,(0,0),3,(0,.002)),flush=True)
print('flat e=.5 tangential',need(big,(0,0),3,(.002,0)),flush=True)
print('flat outer',need(Ph((0.,-1e5+.5),1e5,False),(0,0),3,(0,.002)),flush=True)
