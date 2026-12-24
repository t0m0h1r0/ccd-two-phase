import re,difflib
a=open('handover/post/p16.md').read().split('# ② 査読')[0]; b=open('scratch/187s.md').read()+open('scratch/186s.md').read()
n=lambda s:re.sub(r'[\s*>`|]','',s)
B=n(b)
for s in re.split(r'(?<=[。])|\n',a):
    t=n(s)
    if len(t)<8 or t in B: continue
    m=difflib.SequenceMatcher(None,B,t,autojunk=False).find_longest_match(0,len(B),0,len(t)); print(m.size,len(t),s.strip()[:330]); i=m.a-m.b; print('   ->',B[max(0,i):i+len(t)+25][:330])
