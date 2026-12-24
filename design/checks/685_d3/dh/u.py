# 設定の式だけ（走りの値は読まない）。界面の上の厳密な速さと、線に入る N
import numpy as np
from math import ceil
K=2*np.pi; nu=.01
L45=(1/(16*2.8e4))**(1/3); LV=(1/(16*1.5e6))**(1/3); print("lines",L45,LV,"x16^(1/3)",16**(1/3)*L45,16**(1/3)*LV)
def flow(c,R,T,name):
    # 界面の点を厳密な流れで T まで運び、|u|、|u.n|、|u.t|、法線が45度±5度の所の|u.n|の最大
    n=4096; th=2*np.pi*np.arange(n)/n; z=np.array([c[0]+R*np.cos(th),c[1]+R*np.sin(th)]); amp=lambda t:np.exp(-2*nu*K*K*t)
    u=lambda z,t: amp(t)*np.array([np.sin(K*z[0])*np.cos(K*z[1]),-np.cos(K*z[0])*np.sin(K*z[1])])
    S=400; dt=T/S; o=[]
    for k in range(S+1):
        t=k*dt; f=np.fft.fftfreq(n,1/n); w=z[0]+1j*z[1]; d=np.fft.ifft(1j*f*np.fft.fft(w)); nn=-1j*d/abs(d); v=u(z,t); vc=v[0]+1j*v[1]
        un=abs((vc*np.conj(nn)).real); ut=abs((vc*np.conj(nn)).imag); a=np.degrees(np.angle(nn))%90; s=abs(a-45)<5
        ax=np.minimum(a,90-a)<5
        o.append([abs(vc).max(),un.max(),ut.max(),un[s].max(),ut[ax].max(),np.sqrt((abs(vc)**2*abs(d)).sum()/abs(d).sum())])
        k1=u(z,t);k2=u(z+dt/2*k1,t+dt/2);k3=u(z+dt/2*k2,t+dt/2);k4=u(z+dt*k3,t+dt); z=z+dt/6*(k1+2*k2+2*k3+k4)
    o=np.array(o); print(name,"t=0",o[0].round(3),"max",o.max(0).round(3)); return o.max(0)
print("cols |u|max |un| |ut| |un|at45 |ut|at axis rms")
U={"T":flow((.6,.55),.25,.1,"seriesT"),"A":flow((.5473,.5119),.26,.075,"theoremA")}
print("known: uniform check |u|=1 at (.75,.5):",abs(np.sin(K*.75)*np.cos(K*.5)))
for N in (24,36,48,60,72,96,128):
    tau=1.8/N**2; a=np.hypot(.8+30*tau/2,-.6)
    print(N,"D/h per U=1 %.4f"%(1.8/N),"x45 %.1f xV %.1f"%(1.8/N/L45,1.8/N/LV),*["%s %.4f"%(k,1.8/N*v[0]) for k,v in U.items()],"A1/A3 U %.3f D/h %.4f"%(a,1.8/N*a))
for nm,Uu in (("T",U["T"][0]),("A",U["A"][0]),("A0",1.)):
    print(nm,"N45",1.8*Uu/L45,"NV",1.8*Uu/LV,"ideal x2.52",1.8*Uu/L45/2.52,1.8*Uu/LV/2.52,"0092",1.8*Uu/.0092)
print("refined 45 by un at 45:",1.8*U["T"][3]/L45,1.8*U["A"][3]/L45,"V by ut at axis",1.8*U["T"][4]/LV,1.8*U["A"][4]/LV)
