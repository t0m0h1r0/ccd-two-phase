# value table of a stage (TABLE.md c8a4f2a3), no reading
import json, sys
D=sys.argv[1]; N=int(sys.argv[2]); pi=sys.argv[3] if len(sys.argv)>3 else '0'; h=1/N; tau=1.8*h*h; h15=h**1.5; pw=dict(inner=h**3,band=h**2.5,vertex=h**2); L=lambda n: json.load(open(f'{D}/{n}.json')); suf='' if pi=='0' else f'_4_{pi}'
R={**{str(j):L(f'row_{N}_{j}{suf}') for j in range(8)}, 'twin':L(f'row_{N}_twin{suf}')}
R['real']=L(f'real_{N}_2{suf}')
print(f'N={N} tau={tau:.4g} 10tau={10*tau:.4g} h1.5={h15:.4g}')
print('row | g_kou | g_otsu | e | e+th0 | Sth0 | Shat | e+Shat | m(all) place K muh | m over K with muh>1e-4 | muh inner/band/vertex | g_now g_cut g_hei gJ | Sth(full list)')
def m8(r,f=0.):
    b=[(v[2]/pw[v[0]],v[0],K,v[2]) for K,v in r['Kall'].items() if v[2]>f]; return max(b) if b else (0,'-','-',0)
for j,r in R.items():
    a,b=m8(r),m8(r,1e-4); print(j,'| %.4g | %.4g | %.4g | %.4g | %.3g | %.4g | %.4g | %.4g %s %s %.3g | %.4g | %s | %.3g %.3g %.3g %.3g | %.4g'%(r['g'],r['g_otsu'],r['e'],r['e']+r['Sth0'],r['Sth0'],r['Shat'],r['e']+r['Shat'],*a,b[0],'/'.join('%.3g'%r['muh_reg'].get(k,0) for k in('inner','band','vertex')),r['g_now'],r['g_cut'],r['g_hei'],r['gJ'],r['Sth']))
J=[R[str(j)] for j in range(8)]; mean=lambda k: sum(max(r[k],0) for r in J)/8; mx=lambda k:max(max(r[k],0) for r in J)
print('kou  mean %.4g (/tau %.4g) max %.4g near %.4g (/h1.5 %.4g)'%(mean('g'),mean('g')/tau,mx('g'),max(r['e'] for r in J),max(r['e'] for r in J)/h15))
print('otsu mean %.4g (/tau %.4g) max %.4g near %.4g (/h1.5 %.4g) th0 %.3g'%(mean('g_otsu'),mean('g_otsu')/tau,mx('g_otsu'),max(r['e']+r['Sth0'] for r in J),max(r['e']+r['Sth0'] for r in J)/h15,max(r['Sth0'] for r in J)))
print('hei  Shat %.4g th0 %.3g near %.4g (/h1.5 %.4g) m %.4g (over muh>1e-4: %.4g)'%(max(r['Shat'] for r in J),max(r['Sth0'] for r in J),max(r['e']+r['Shat'] for r in J),max(r['e']+r['Shat'] for r in J)/h15,max(m8(r)[0] for r in J),max(m8(r,1e-4)[0] for r in J)))
w=max(J,key=lambda r:r['Shat']); print('worst Shat row',w['j'],{K:{z:float('%.3g'%v[z]) for z in('mu','m1','m2','muh','h1','h2','ep','et','kap','C2')} for K,v in w['worst'].items()}); print('where',{K:[float('%.3g'%x) for x in v] for K,v in max(J,key=lambda r:r['g'])['where'].items()})
