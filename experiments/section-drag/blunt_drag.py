"""Drag of blunt over closed sections (names ending in b and c).  usage: blunt_drag.py <polars.csv>"""
import csv,collections,sys
import numpy as np
D=collections.defaultdict(list)
for r in csv.DictReader(open(sys.argv[1])): D[r['section'],round(float(r['re']))].append((float(r['alpha']),float(r['cl']),float(r['cd'])))
R=sorted({k[1] for k in D}); 
def cd(k,cl):
    a=np.array(sorted(D.get(k,[])))
    if len(a)<8: return np.nan
    a=a[(a[:,0]>-4)]; a=a[:np.argmax(a[:,1])+1]; i=np.argsort(a[:,1]); return np.interp(cl,a[i,1],a[i,2],left=np.nan,right=np.nan)
print('blunt/closed cd at cl .3 .5 .7, and angles solved closed/blunt'); print(' '*9,*[f'{r:>19}' for r in R])
for s in sorted({k[0][:-1] for k in D}):
    if not any(k[0]==s+'b' for k in D): continue
    print(f'{s:9}',*[' '.join(f'{cd((s+"b",r),c)/cd((s+"c",r),c):4.2f}' for c in(.3,.5,.7))+f' {len(D.get((s+"c",r),[])):2}/{len(D.get((s+"b",r),[])):2}' for r in R])
