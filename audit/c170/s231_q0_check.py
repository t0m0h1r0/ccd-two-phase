# C：Q0（G 7836457518）の E3b・E4 の独立の再計算（周期のグラフ y=A sin(2πx)・列の高さ H＝厳密な列の平均・F₆H→点の値）
import numpy as np
def ops(N):
    th=2*np.pi*np.arange(N)/N; cc=np.cos(th); ss=np.sin(th); qq=2*cc**2+20*cc+23
    d1=1j*9*ss*(cc+4)/qq; d2=-3*(1-cc)*(19+11*cc)/qq; R=np.sqrt(15)*(1-cc)**2/qq
    F=lambda s,x: np.real(np.fft.ifft(s*np.fft.fft(x)))
    return cc,d1,d2,R,F
def run(N,A,ph,y0=0.0):
    h=1.0/N; x=np.arange(N)*h
    cc,d1,d2,R,F=ops(N)
    kk=2*np.pi
    H=y0+A*np.sin(kk*x+ph)*np.sin(kk*h/2)/(kk*h/2)          # 列の平均（厳密）
    L=2-2*cc                                                   # −Δ の記号
    f6=1+L/24+3*L**2/640
    f=F(f6,H)
    fe=y0+A*np.sin(kk*x+ph)
    kex=-A*kk**2*np.sin(kk*x+ph)/(1+(A*kk*np.cos(kk*x+ph))**2)**1.5
    D1f=F(d1/h,f); D2f=F(d2/h**2,f); Rf=F(R/h,f)
    # E3b
    k3=D2f/(1+D1f**2)**1.5
    p=D1f+Rf; m=D1f-Rf; g=lambda s:s/np.sqrt(1+s*s)
    a=(g(p)+g(m))/2; b=(g(p)-g(m))/2
    k4=F(d1/h,a)-F(R/h,b)
    # E3a（H をそのまま）
    D1H=F(d1/h,H); D2H=F(d2/h**2,H); k3a=D2H/(1+D1H**2)**1.5
    s=np.abs(kex).max()
    return [np.abs(k-kex).max()/s for k in (k3a,k3,k4)], np.abs(f-fe).max()
for A in (0.1,0.3):
    print("A=%.1f（位相 0）：N, E3a, E3b, E4, ‖F₆H−f‖∞"%A)
    prev=None
    for N in (16,32,64,128):
        e,pe=run(N,A,0.0)
        sl="" if prev is None else "  傾き "+" ".join("%.2f"%np.log2(p/q) if p>0 and q>0 else "-" for p,q in zip(prev,e))
        print("  N=%3d  %.3e  %.3e  %.3e  %.2e%s"%(N,e[0],e[1],e[2],pe,sl)); prev=e
