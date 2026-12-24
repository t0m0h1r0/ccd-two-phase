import sys; sys.path[:0]=['../old','../vx','../xt','../pk']
from o3 import places
for nm,ph,ct,d in places(): print(nm,ph.c,ph.r,ph.inn,ct,d)
