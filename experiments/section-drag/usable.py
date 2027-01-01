"""Usability of the optimizer's sections per N_crit, by proply's own rule, with retries.
usage: usable.py <simulator.rs> <keys.csv> <dir with opt5.csv, opt7.csv...>"""
import csv,collections,sys,re
import numpy as np
src=open(sys.argv[1]).read()
print(*[l for l in src.split('\n') if re.match(r'const COVER',l)],sep='\n')
keys=[tuple(map(float,l.split(','))) for l in open(sys.argv[2])]
P={}
for n in(5,7,8,9):
    d=collections.defaultdict(list)
    for r in csv.DictReader(open(f'{sys.argv[3]}/opt{n}.csv')): d[tuple(float(r[x]) for x in('m','p','t','re'))].append((float(r['alpha']),float(r['cl']),float(r['cd'])))
    P[n]=d
def usable(p,lo,hi,gap):
    a=np.array(sorted(x[0] for x in p)); 
    if len(a)<=20: return False
    w=a[(a>=lo-1e-6)&(a<=hi+1e-6)]; return np.max(np.diff(np.r_[lo,w,hi]))<=gap+1e-6
g=lambda n:float(re.search(rf'const {n}: f64 = (-?[\d.]+)',src)[1])
LO,HI,GAP=g('COVER_LO'),g('COVER_HI'),g('COVER_MAX_GAP')
if abs(HI)<1.5: pass
for lab,f in [('all',lambda k:True)]+[(f't {a}-{b}%',lambda k,a=a,b=b:a<=k[2]*100+1e-6<b) for a,b in((0,5),(5,8),(8,12),(12,17))]+[(f'Re {r}k',lambda k,r=r:round(k[3]/1e3)==r) for r in(30,37,47,58,73,91)]:
    K=[k for k in keys if f(k)]
    print(f'{lab:10} n={len(K):3} unusable:',*[f'N{n} {sum(not usable(P[n].get(k,[]),LO,HI,GAP) for k in K):3}' for n in P],'  median angles',*[f'{np.median([len(P[n].get(k,[])) for k in K]):.0f}' for n in P])
# how much would designs see? best L/D and drag at cl .5 relative to N5
for n in(7,8,9):
    a=[];b=[];c=[]
    for k in keys:
        v=[]
        for q in(5,n):
            p=np.array(sorted(P[q].get(k,[])))
            if len(p)<20: break
            s=p[(p[:,0]>-4)&(p[:,0]<12)]; i=np.argsort(s[:,1]); v.append((np.interp(.5,s[i,1],s[i,2]),np.max(s[:,1]/s[:,2]),p[:,1].max()))
        if len(v)==2: a.append(v[1][0]/v[0][0]); b.append(v[1][1]/v[0][1]); c.append(v[1][2]/v[0][2])
    print(f'N{n}/N5 medians: cd at cl .5 {np.median(a):.2f}, best L/D {np.median(b):.2f}, cl max {np.median(c):.2f}  (n={len(a)})')
