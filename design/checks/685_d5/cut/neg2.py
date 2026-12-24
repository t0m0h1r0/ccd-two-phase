exec(open('t.py').read().split('import time,sys')[0].replace('0,1,300)','0,1,NS)'))
for it in range(15): V,H,arc=config()
for NS in(300,3000):
    r=run(V,H,arc);print(NS,'pieces',r[0],'neg',r[6],'Jmin %.1e area %.1e low %.1e'%(r[3],r[1]-1,r[2]-under(arc)))
