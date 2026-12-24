import numpy as np
from math import comb
# セル [0,1] の多項式をそのまま外へ延ばす（切り捨て冪の有無を t=.5 で決める）
def Bext(tt):
    tt=np.asarray(tt,float); s=np.zeros((len(tt),6)); d=np.zeros((len(tt),6))
    for a in range(6):
        for k in range(7):
            if .5-(a-2)+3-k>0:
                y=tt-(a-2)+3-k; g=(-1)**k*comb(6,k); s[:,a]+=g*(y**5/120+y**3/360); d[:,a]+=g*(y**4/24+y**2/120)
    return s,d
