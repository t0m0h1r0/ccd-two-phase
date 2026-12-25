# readability gate of TABLE.md c8a4f2a3 : tool quantities, order, the 20 % comparison, W = 5. Prints no value of kou/otsu/hei.
import json, math, sys, os
D=sys.argv[1]; N=int(sys.argv[2]); pi=sys.argv[3] if len(sys.argv)>3 else '0'; sf='' if pi=='0' else f'_4_{pi}'; L=lambda n: json.load(open(f'{D}/{n}.json')); J=[str(j) for j in range(8)]; rows={**{j:L(f'row_{N}_{j}{sf}') for j in J},'twin':L(f'row_{N}_twin{sf}'),'real':L(f'real_{N}_2{sf}')}
if N==24 and pi=='0': rows['W5']=L('row_24_2_5')
ref=dict(zip(J,(.080,1.5,3.9,.071,.071,.071,.071,.071))); ok=True
def fin(x): return all(map(fin,x.values())) if isinstance(x,dict) else all(map(fin,x)) if isinstance(x,(list,tuple)) else (not isinstance(x,float) or math.isfinite(x))
for j,r in rows.items():
    key={k:r[k] for k in r if k not in('U1','U1J')}; Sab=r['S3']*r['S3big']; muv=max(v[2]-v[1]-1e-4-1e-6*v[1] for v in r['Kall'].values())
    t=dict(finite=fin(key),S3=Sab<=max(1e-12,1e-10*r['S3big']),mom=max(r['mom'],r['mom1'])<=1e-9,otsu=r['g_otsu']-r['g']<=1e-9,cut=r['g_cut']-r['g']<=1e-9,muh=muv<=0,bad=r['meta']['bad']==0 and r['meta']['neg']==0,lim=r['sec']<1800 and r['GB']<8)
    if N==24 and pi=='0' and j in ref: t['d3']=abs(r['d3']['theta']/ref[j]-1)<=.2
    ok&=all(t.values()); print(j,'OK' if all(t.values()) else 'NG '+','.join(k for k,v in t.items() if not v),'| S3abs %.1e max term %.1e one %.1e mom %.1e | T1 %.1e smin %.1e gap %.1e/%.1e/%.1e | %.0fs %.2fGB K%d'%(Sab,r['S3big'],r['one'],max(r['mom'],r['mom1']),r['meta']['T1'],r['smin'],*r['gap'],r['sec'],r['GB'],r['nK']),'| list of D3: theta %.4g theta0 %.2g worst %s mu %.3g eps %.2e C2 %.2e K%d'%tuple(r['d3'][k] for k in('theta','theta0','worst','mu','eps','C2','nK')))
if N==24 and pi=='0': d=rows['W5']['g']-rows['2']['g']; print('W5 - W4 of g >= -1e-9:',d>=-1e-9); ok&=d>=-1e-9
print('READABLE' if ok else 'NOT READABLE')
