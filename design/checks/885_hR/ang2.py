import io,contextlib
exec(open('ang.py').read().split("if __name__")[0])
def tj(e):
    d=Dir(e);p,q=e
    return [-q*j[0]+p*j[1] for j in d.js for r in d.rows(j,frozenset())]
ws=np.concatenate([[.006,.008],np.linspace(.01,1/(2*S2),700)])
for e in((1,1),(-1,-1)):
    red,rows=prep(e); lv=tj(e); print(e,'行の節点の段',lv)
    for name,sel in(('全部の行',rows),('段 -5,-6 の行だけ',[r for r,l in zip(rows,lv) if l>=-6])):
        R=[]
        for w in ws:
            A,T=mats(w,red,sel); U=np.linalg.svd(T,full_matrices=False)[0]
            sv=np.linalg.svd(A,compute_uv=False); qa=np.linalg.qr(A)[0]
            R.append((w,sv[-1],sv[0],np.linalg.svd(U.conj().T @ qa,compute_uv=False)[0],np.linalg.svd(A-U @ (U.conj().T @ A),compute_uv=False)[-1]))
        R=np.array(R)
        for O in(.2132,.25,.3,.3536):
            q=R[:,0]<=O
            print(' ',name,'|w|<=%.4f s0 %.4f 上 %.4f 余弦 %.4f 下限 %.4f (w=%.3f)'%(O,R[q,1].min(),R[q,2].max(),R[q,3].max(),R[q,4].min(),R[q][R[q,4].argmin(),0]))
        print(R[:4,:])
