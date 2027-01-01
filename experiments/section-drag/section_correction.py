"""Measured over simulated drag by Reynolds number, from wind-tunnel sections only (cl 0.2-0.8,
one value per section, geometric mean), applied to a set of polars.
usage: section_correction.py <polars.csv> <out.csv> <without 40k: 0|1> <measured.csv=polars.csv>..."""
import csv,collections,sys
import numpy as np
def load(f):
    d=collections.defaultdict(list)
    for r in csv.DictReader(open(f)): d[r['section'],round(float(r['re']),-3)].append((float(r['alpha']),float(r['cl']),float(r['cd'])))
    return d
K=collections.defaultdict(list)
for a in sys.argv[4:]:
    m,p=a.split('='); M,P=load(m),load(p); NOM=sorted({k[1] for k in P}); per=collections.defaultdict(list)
    for (s,r),q in M.items():
        R=min(NOM,key=lambda x:abs(x/r-1))
        if abs(R/r-1)>.06 or (s,R) not in P: continue
        a=np.array(sorted(P[s,R])); a=a[:np.argmax(a[:,1])+1]; i=np.argsort(a[:,1])
        per[s,R]+=[np.log(cd*(r/R)**.5/np.interp(cl,a[i,1],a[i,2])) for _,cl,cd in q if .2<=cl<=.8]
    for (s,R),v in per.items():
        if len(v)>=2: K[R].append(np.mean(v))
if sys.argv[3]=='1': K={k:v for k,v in K.items() if k>5e4}
R=sorted(K); f=[np.mean(K[r]) for r in R]
print('measured/simulated:',' '.join(f'{r/1e3:.0f}k {np.exp(x):.2f}±{np.std(K[r])/max(len(K[r])-1,1)**.5:.2f} (n={len(K[r])})' for r,x in zip(R,f)))
with open(sys.argv[2],'w') as o:
    o.write('section,re,alpha,cl,cd\n')
    for q in csv.DictReader(open(sys.argv[1])): o.write(f"{q['section']},{q['re']},{q['alpha']},{q['cl']},{float(q['cd'])*np.exp(np.interp(np.log(float(q['re'])),np.log(R),f))}\n")
