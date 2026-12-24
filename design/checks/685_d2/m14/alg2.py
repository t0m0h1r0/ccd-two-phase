import re
s=open("alg.py").read().split("# A2")[1].split('P1,G1=')[0].replace('print("weights",w)','pass')
import sympy as sp, math
x=sp.symbols("x"); exec(s)
import numpy as np
for D in (sp.Rational(1,20),sp.Rational(1,40)):
    P1,G1=mats(lambda c,q:D); E=G0-G1
    s2=[1,-2,1]; H=sp.zeros(n,n)      # int s''^2 : s'' piece values of B are (1,-2,1)
    for i in range(n):
        for j in range(n): H[i,j]=sum((s2[(c-i)%n] if (c-i)%n<3 else 0)*(s2[(c-j)%n] if (c-j)%n<3 else 0) for c in range(n))
    print("D",D,"G+-G- == -(D^4/4) int s''^2 + r, max|r|/D^5:",max(abs(v) for v in (E+D**4/4*H))/D**5)
Dc=[sp.Rational(1,20),sp.Rational(1,40),0,0]; P2,G2=mats(lambda c,q:Dc[c]); print("nonuniform eig(G+-G-)",np.linalg.eigvalsh(np.array(G0-G2,float)), "dP",list(P0-P2))
