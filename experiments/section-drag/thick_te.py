"""SoarTech 8's models with a wedge added to the upper side at the trailing edge (figs. 5.1-5.3).
usage: thick_te.py make <outlines> <out dir>  |  thick_te.py compare <st8.csv> <te.csv> <polars.csv>
E374's wedge is labelled .35 in long but drawn 0.7 in; both are made."""
import sys,csv,collections
import numpy as np
T={'P_DAE51':[('',.101,1.70)],'P_E374':[('',.086,.70),('short',.086,.35)],'P_SD6080':[('',.087,3.78)]}     # gap, length, inches; 12 in chord
if sys.argv[1]=='make':
    I,O=sys.argv[2:]
    for n,v in T.items():
        p=np.loadtxt(f'{I}/{n}.dat',skiprows=1); i=np.argmin(p[:,0]); open(f'{O}/{n}.dat','w').write(open(f'{I}/{n}.dat').read())
        for s,g,l in v:
            q=p.copy(); q[:i,1]+=g/12*np.clip(1-(1-q[:i,0])/(l/12),0,1); open(f'{O}/{n}_thick{s}.dat','w').write(n+'\n'+'\n'.join(f'{a:.7f} {b:.7f}' for a,b in q)+'\n')
    sys.exit()
def load(f):
    d=collections.defaultdict(list)
    for r in csv.DictReader(open(f)): d[r['section'],float(r['re'])].append((float(r['alpha']),float(r['cl']),float(r['cd'])))
    return d
M,K,S=map(load,sys.argv[2:]); CL=np.arange(.3,.81,.05)
def at(pol,f=1):
    a=np.array(sorted(pol)); a=a[:np.argmax(a[:,1])+1]; i=np.argsort(a[:,1]); return np.interp(CL,a[i,1],a[i,2]*f,left=np.nan,right=np.nan)
def near(D,n,re): r=min((r for m,r in D if m==n),key=lambda x:abs(x/re-1)); return r,at(D[n,r],(r/re)**.5)
print('added drag, counts of 0.0001, mean over lift 0.3-0.8 (share of the thin model)'); tot=[]
for n,re in sorted((n,round(r,-4)) for n,r in K):
    r0,a=near(M,n,re); r1,b=near(K,n,re); c=at(S[n,re]); g=T[n][0][1]/12; hoerner=.135*g/(c/g)**(1/3); row=[np.nanmean(b-a),np.nanmean(at(S[n+'_thick',re])-c),np.nanmean(hoerner)]
    tot.append([row[0]/np.nanmean(a),row[1]/np.nanmean(c),row[2]/np.nanmean(c)]); extra=f"  short wedge {1e4*np.nanmean(at(S[n+'_thickshort',re])-c):.1f}" if n=='P_E374' else ''
    print(f'{n:9} {re/1e3:4.0f}k (ran at {r0/1e3:.0f}k, {r1/1e3:.0f}k)  '+'  '.join(f'{k} {1e4*x:5.1f} ({100*y:+.0f}%)' for k,x,y in zip(('measured','simulated','Hoerner'),row,tot[-1]))+extra)
t=np.array(tot)*100; print('mean %',' '.join(f'{x:+.1f}±{s:.1f}' for x,s in zip(t.mean(0),t.std(0,ddof=1)/len(t)**.5)))
