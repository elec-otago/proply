"""Simulated over measured drag by Reynolds number, one value per section (geometric mean over
lift 0.2-0.8), with the standard error between sections.
usage: more_compare.py [-x section,section,...: leave out] <measured.csv>... -- <name=polars.csv>..."""
import sys,csv,collections
import numpy as np
DROP=set()
if sys.argv[1]=='-x': DROP=set(sys.argv[2].split(',')); del sys.argv[1:3]
k=sys.argv.index('--'); F=sys.argv[1:k]; P=dict(a.split('=') for a in sys.argv[k+1:])
def load(f):
    d=collections.defaultdict(list)
    for r in csv.DictReader(open(f)):
        if r['section'] not in DROP: d[r['section'],float(r['re'])].append((float(r['alpha']),float(r['cl']),float(r['cd'])))
    return d
P={n:load(f) for n,f in P.items()}; NOM=[40e3,60e3,80e3,100e3,150e3,200e3,300e3]
for f in F:
    M=load(f); print(f.split('/')[-1],' sim/measured: mean ± s.e. [spread] (sections; share of points covered)')
    for R in NOM:
        line=f'{R/1e3:5.0f}k'
        for n,p in P.items():
            per=collections.defaultdict(list); tot=0; hi=collections.defaultdict(list)
            for (s,r),q in M.items():
                if abs(r/R-1)>.07 or not p.get((s,R)): continue
                a=np.array(sorted(p[s,R])); a=a[:np.argmax(a[:,1])+1]; i=np.argsort(a[:,1]); a=a[i]
                for _,cl,cd in q:
                    if .2<=cl<=.8:
                        tot+=1
                        if a[0,1]<=cl<=a[-1,1]: v=np.log(np.interp(cl,a[:,1],a[:,2])/(cd*(r/R)**.5)); per[s].append(v); hi[cl>.5].append(v)
            v=np.array([np.mean(x) for x in per.values() if len(x)>=3]); m=sum(map(len,per.values()))
            if len(v)>1: line+=f'  {n}: {np.exp(v.mean()):.2f} ±{v.std(ddof=1)/len(v)**.5:.2f} [{v.std(ddof=1):.2f}] ({len(v)}; {m/tot:.0%}) cl<.5 {np.exp(np.mean(hi[False])):.2f} >.5 {np.exp(np.mean(hi[True])):.2f}'
        if ':' in line: print(line)
