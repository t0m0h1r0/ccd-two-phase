from c10 import *
for N in (8,24):
    R=.2513
    for s in (1e-1,1e-2,1e-4,1e-6):
        o=[];bad=0
        for sg in (s,1-s):
            for t in (.05,.5,.95):
                for up in (1,0):
                    e=(round(.69*N)+t)/N;c=np.array([(round(.44*N)+sg)/N,e-R]) if up else np.array([(round(.44*N)+sg)/N,1-e+R])
                    r=supall(N,c,R);bad+=r[2];o.append(r[0])
        print('N',N,'s/h %g'%s,'最大 %.2f'%max(o),'裏返り',bad,flush=True)
