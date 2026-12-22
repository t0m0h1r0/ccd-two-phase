import numpy as np
exec(open(__file__.replace('482_cut_piece_sens', '482_cut_piece_impulse')).read().split('for R,cx,cy in')[0])
N=16
for d in (0.3,0.03,0.003,0.0003):
    R=(4+d)/N; A,cols=build(N,R,0.5+1e-7,0.5+2e-7,"S1S2",tang=True)
    # 長さ（面の切れ端・弧）
    U,s,Vt=np.linalg.svd(A,full_matrices=False); k=int((s>1e-11*s[0]).sum())
    P=(Vt[:k].T/s[:k])@U[:,:k].T
    trac=np.linalg.norm(P,axis=1)                       # 単位長さあたりの力積の感度（残り/‖v‖ の 2 乗和が 1）
    imp=trac*np.linalg.norm(A,axis=0)
    kinds={}
    for key,c in cols.items():
        kind='face' if key[0][0] in ('x','y') else key[0]
        kinds.setdefault(kind,[]).append(c)
    print(f"delta={d}: "+"  ".join(f"{kk}: traction {trac[v].max():.1e} weighted {imp[v].max():.1e}" for kk,v in kinds.items()))
