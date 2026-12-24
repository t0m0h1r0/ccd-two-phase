import o6; from o6 import *
nm,ph,ct,d=cfg()[0]; D=.075; c=(2*np.pi/24)**2
print(nm,'c',ph.c)
for K in ((0,19),(1,19),(2,19),(3,19),(4,19),(-1,19),(-2,19),(-3,19),(0,20),(1,20)):
    o=[]
    for F in(False,True):
        o6.CUTF=F
        try: w=run_old(ph,ct,4,d,D,c,sel=[K])[1]['eta']['worst']; o.append((float(w[2]),float(w[4]),float(w[8]),float(w[9])))
        except Exception as e: o.append(None)
    if o[0] is None: print(K,'none'); continue
    o6.CUTF=False; r=rules(ph,K,D,d,c); tr=Gen(D,d[0],d[1],c); y0=tr.inv(r[0][0],r[0][1]); up=(y0-np.floor(y0))>1-D/2
    ys=np.sqrt(ph.r**2-(np.array([K[0],K[0]+1])-ph.c[0])**2)+ph.c[1]
    print(K,'area %.3f top y %.3f..%.3f'%(o[0][3],*ys),'C2 %.1e | A eps %.1e mu %.1e mu/(C2 eps) %.1e | I eps %.1e mu %.1e | fold image at y=%.4f'%(o[0][1],o[0][2],o[0][0],o[0][0]/o[0][1]/o[0][2],o[1][2],o[1][0],K[1]+D/2),flush=True)
