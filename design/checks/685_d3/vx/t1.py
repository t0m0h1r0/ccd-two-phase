# tool rows without mu: area and fold removal for the one new thing, form (I); zero jump -> both forms agree
import o5; from o5 import *
C=cfg(); print([(c[0],c[2],c[3]) for c in C])
nm,ph,ct,d=C[0]
for c,l in ((0.,'no jump'),((2*np.pi/24)**2,'fold')):
  for K in ((0,10),(2,10),(3,10)):
    for F in (False,True):
        o5.CUTF=F; r=rules(ph,K,.075,d,c); print(l,K,'IA'[not F] if 0 else ('I' if F else 'A'),'area-1 %.1e %.1e eps %.1e pts %d'%(r[0][2].sum()-1,r[1][2].sum()-1,epK(r[0],r[1],K),len(r[0][0])))
