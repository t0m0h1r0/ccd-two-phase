s=open('pr3.py').read()
s=s.replace("if os.environ.get('LOC'):","""if os.environ.get('RX') and ph=='H':
            e=u-A@(cf*kr*np.sign(k)); n_=len(X); j0=round(c.imag.mean()*N); i0=int(np.floor(c.real.max()*N))
            print('右端の割合 %.3f'%(c.real.max()*N-i0), 'NC',NC)
            for j in range(j0-3,j0+4):
                for ii_ in (i0-1,i0):
                    m=(np.floor(X*N)==ii_)&(np.floor(Y*N)==j)
                    if m.any():
                        ee=np.hypot(e[:n_][m],e[n_:][m])*N**5; print('  セル',ii_-i0,j-j0,'面積 %.2e 最大|e|N^5 %.3f 二乗和の根N^6 %.3f'%(q[m].sum()*N*N,ee.max(),(q[m]@ee**2)**.5*N),end=';')
            print()
            for j in range(j0-2,j0+3):
                r=[]
                for p in range(-4,3):
                    t=((i0+p)%N,j%N)
                    if t in S.ext_rows['H'][1]: r.append((p,'外',int(round(sum(abs(v) for _,v in S.ext_rows['H'][1][t]))),sorted({(a[0]-i0) for a,_ in S.ext_rows['H'][1][t]})[:1], sorted({a[1]-j0 for a,_ in S.ext_rows['H'][1][t]})))
                    elif t in S.nodes['H']: r.append((p,'内'))
                print('  行',j-j0,r)
        if os.environ.get('LOC'):""",1)
open('pr4.py','w').write(s)
