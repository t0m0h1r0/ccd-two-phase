import numpy as np
rng=np.random.default_rng(6);m=[0,0,0];ct=[]
for _ in range(300):
    n=40;w=10**rng.uniform(-1.5,1.5,n);ip=lambda a,b:float(a @ (w*b))
    def proj():
        B=rng.normal(size=(n,15));return B @ np.linalg.solve(B.T @ (w[:,None]*B),B.T*w)
    Pn,Pm,P=proj(),proj(),proj();R=lambda:rng.normal(size=n)
    cm,yn,ym=Pm @ R(),Pn @ R(),Pm @ R();cn,c1,g,c=R(),R(),R()*.3,R()*.1
    rp=2*cm-cn-c1-g;em=ym-cm;un=yn-cn;x=2*em-un;yp=P @ (2*ym-yn+c);u1=yp-c1
    G1=c1-P @ c1;G0=cn-Pn @ cn;en=Pn @ un;q=x+rp+c;z=q-P @ q-G1
    s=ip(q,q)+ip(z,z)+ip(G1,G1)+ip(G0,G0)
    m[0]=max(m[0],abs(ip(u1,u1)-(ip(q,q)-ip(z,z)-2*ip(z,G1)+2*ip(P @ q,P @ g)+ip(P @ g,P @ g)))/s)
    f=lambda k:-2*ip(2*em-en+rp+k*c,G1)+ip(G1,G1)-ip(G0,G0)+ip(G1-G0,G1-G0)
    m[1]=max(m[1],abs(-2*ip(z,G1)-f(1))/s);ct.append(abs(-2*ip(z,G1)-f(0))/s)
    d=2*ym-yn+c-yp-g-(2*em-un-u1+rp+c);m[2]=max(m[2],np.abs(d).max()/np.abs(yp).max())
print(m,'control',np.median(ct))
