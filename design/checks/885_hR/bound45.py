import io,contextlib
exec(open('ang.py').read().split("if __name__")[0])
red,rows=prep((1,1)); Om=1/(2*S2)
ws=np.concatenate([[.006,.008],np.linspace(.01,Om,350)])
C=[];S=[];up=0
for w in ws:
    A,T=mats(w,red,rows); U=np.linalg.svd(T,full_matrices=False)[0]
    C.append(np.linalg.svd(A-U @ (U.conj().T @ A),compute_uv=False)[-1]); S.append(np.linalg.svd(A,compute_uv=False)[-1])
# 高い周波数の折り返しも入れた ‖A‖ の上
hi=0
for w in np.linspace(-Om,Om,41):
    s=0
    for k in range(-6,7):
        if k: s+=np.linalg.norm(mats(w+k/S2,red,rows)[0],2)**2
    hi=max(hi,s**.5)
print('‖A‖（|w|>.3536 の分）',hi)
sy=lambda z,n: np.sinc(z)**(n+1)*(1-(2*np.sin(np.pi*z))**2/60)
k=np.arange(-30,31); best=(9,);b2=(9,)
for r in np.linspace(2.346,3.066,73):
    for th in np.linspace(0,.5,201):
        w=np.abs(th+k)/r; lo=w<=Om
        for n in(4,5):
            v=sy(th+k,n)**2; v/=v.sum()
            for nm,X in(('T',C),('s',S)):
                x=(np.interp(w[lo],ws,X)**2*v[lo]).sum()**.5
                eta=v[~lo].sum()**.5
                val=x-hi*eta
                if nm=='T': best=min(best,(val,r,th,n,x,eta))
                else: b2=min(b2,(val,r,th,n,x,eta))
print('足した下限（折り返し込み）',best); print('跡だけの下限',b2)
