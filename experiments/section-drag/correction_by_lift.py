"""Measured over simulated drag from wind-tunnel sections, by Reynolds number and by lift, applied to polars.
Each section counts once at each Reynolds number and lift band.  Constant outside the measured range.
usage: correction_by_lift.py <polars in> <out prefix> <measured.csv=polars.csv>...
Writes <prefix>_re.csv (Reynolds number only) and <prefix>_cl.csv (and lift)."""
import csv,collections,sys
import numpy as np
def load(f):
    d=collections.defaultdict(list)
    for r in csv.DictReader(open(f)): d[r['section'],round(float(r['re']),-3)].append((float(r['alpha']),float(r['cl']),float(r['cd'])))
    return d
NODE=np.array([40e3,60e3,80e3,100e3,150e3,200e3,300e3]); BAND=[(0,.2),(.2,.4),(.4,.6),(.6,.8),(.8,1.)]; MID=[.1,.3,.5,.7,.9]
K=collections.defaultdict(list)
for a in sys.argv[3:]:
    m,p=a.split('='); M,P=load(m),load(p); NOM=sorted({k[1] for k in P}); per=collections.defaultdict(list)
    for (s,r),q in M.items():
        R=min(NOM,key=lambda x:abs(x/r-1)); n=NODE[np.argmin(abs(NODE/r-1))]
        if abs(R/r-1)>.07 or abs(n/r-1)>.07 or (s,R) not in P: continue
        a=np.array(sorted(P[s,R])); a=a[:np.argmax(a[:,1])+1]; i=np.argsort(a[:,1]); a=a[i]
        for _,cl,cd in q:
            if not a[0,1]<=cl<=a[-1,1]: continue
            v=np.log(cd*(r/R)**.5/np.interp(cl,a[:,1],a[:,2]))
            for b,(l,h) in enumerate(BAND):
                if l<=cl<h: per[s,n,b].append(v)
            if .2<=cl<=.8: per[s,n,'all'].append(v)
    for (s,n,b),v in per.items(): K[n,b].append(np.mean(v))
T=np.array([[np.mean(K[n,b]) for b in range(5)] for n in NODE]); A=np.array([np.mean(K[n,'all']) for n in NODE])
print('measured/simulated drag (sections)\n   Re   lift 0.2-0.8      '+'  '.join(f'{l}-{h}'.rjust(13) for l,h in BAND))
for i,n in enumerate(NODE):
    c=lambda b: f'{np.exp(np.mean(K[n,b])):.2f}±{np.std(K[n,b],ddof=1)/len(K[n,b])**.5:.2f} ({len(K[n,b])})'
    print(f'{n/1e3:4.0f}k  {c("all")}   '+'  '.join(c(b).rjust(13) for b in range(5)))
for suf in('re','cl'):
    with open(f'{sys.argv[2]}_{suf}.csv','w') as o:
        o.write('section,re,alpha,cl,cd\n')
        for q in csv.DictReader(open(sys.argv[1])):
            x=np.log(float(q['re'])); f=np.interp(x,np.log(NODE),A) if suf=='re' else np.interp(float(q['cl']),MID,[np.interp(x,np.log(NODE),T[:,b]) for b in range(5)])
            o.write(f"{q['section']},{q['re']},{q['alpha']},{q['cl']},{float(q['cd'])*np.exp(f)}\n")
