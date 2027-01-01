"""Power missing from the prediction for the 5 in and 9 in DA4002 (and 9 in DA4022) in
forward flight, pitch trimmed to the measured thrust; all runs solved at once.
Annuli + Prandtl, as proply-rs/src/lift_line.rs.
usage: twin_power.py <9 in dir> <5 in dir> <name=section polars.csv>..."""
import sys,glob,re,csv,collections
import numpy as np
D9,D5=sys.argv[1:3]; M=24; e=np.linspace(.2,1,M+1); RR=(e[1:]+e[:-1])/2; DR=np.diff(e); AL=np.radians(np.arange(-10,25.01,.25))
def polar(f):
    d=collections.defaultdict(dict)
    for r in csv.DictReader(open(f)): d[float(r['re'])][float(r['alpha'])]=(float(r['cl']),float(r['cd']))
    R=sorted(d); L=[];C=[]
    for r in R:
        a=np.array(sorted(d[r])); v=np.array([d[r][x] for x in a]); a=np.radians(a)
        # past the last solution, blend into the flat plate over 15 deg, as proply does
        x=np.clip(np.maximum(AL-a[-1],a[0]-AL)/np.radians(15),0,1); w=x*x*(3-2*x)
        L.append((1-w)*np.interp(AL,a,v[:,0])+w*2*np.pi*AL); C.append((1-w)*np.interp(AL,a,v[:,1])+w*1.28*abs(np.sin(AL)))
    return np.log(R),np.array(L),np.array(C)
def look(p,re_,al):
    lr,L,C=p; x=np.clip(np.log(np.maximum(re_,1)),lr[0],lr[-1]); i=np.clip(np.searchsorted(lr,x)-1,0,len(lr)-2); w=(x-lr[i])/(lr[i+1]-lr[i])
    y=np.clip((al-AL[0])/(AL[1]-AL[0]),0,len(AL)-1.001); j=y.astype(int); u=y-j
    f=lambda T:(1-w)*((1-u)*T[i,j]+u*T[i,j+1])+w*((1-u)*T[i+1,j]+u*T[i+1,j+1]); return f(L),f(C)
def solve(p,B,c,beta,mu,ret,fac=1.,it=700):
    ui=np.full(c.shape,.05); vi=np.zeros(c.shape); B=B[:,None]; mu=mu[:,None]; ret=ret[:,None]
    for n in range(it):
        U=mu+ui; V=RR-vi; W=np.hypot(U,V); ph=np.arctan2(U,V); cl,cd=look(p,ret*W*c,beta-ph); G=.5*W*c*cl
        F=np.maximum(2/np.pi*np.arccos(np.exp(-B/2*(1-RR)/(RR*np.maximum(abs(np.sin(ph)),1e-3)))),.02); q=B*G*V/(4*np.pi*RR*F)
        un=-mu/2+np.sqrt(np.maximum(mu*mu/4+q,0)); vn=B*G/(4*np.pi*RR*F); ui+=.05*(un-ui); vi+=.05*(vn-vi)
    cd=cd*fac; k=B*.5*W**2*c*DR; return (k*(cl*np.cos(ph)-cd*np.sin(ph))).sum(1)*np.pi**2/4,(k*(cl*np.sin(ph)+cd*np.cos(ph))*RR).sum(1)*np.pi**3/4
C=[]
for D in (D9,D5):
    for f in sorted(glob.glob(f'{D}/da40*_*.txt')):
        m=re.match(r'.*/(da40\d\d_([59])x[\d.]+)(?:_([34])b)?_\d+\w\w_(\d{4})\.txt',f)
        if not m: continue
        a=np.array([[float(x) for x in l.split()] for l in open(f) if re.match(r'\s*[-\d.]',l)])
        for x in(.9,.6,.3):
            r=a[np.argmin(abs(a[:,1]-x*a[:,1].max()))]; C.append((m[1],int(m[3] or 2),int(m[4]),*r[:3],.1143 if m[2]=='9' else .0635,D))
t=[np.loadtxt(f'{c[7]}/{c[0]}_geom.txt',skiprows=1) for c in C]
ch=np.array([np.interp(RR,g[:,0],g[:,1]) for g in t]); be=np.array([np.arctan(np.interp(RR,g[:,0],g[:,0]*np.tan(np.radians(g[:,2])))/RR) for g in t])
B,rpm,J,CT,CP,RAD=(np.array([c[i] for c in C],float) for i in(1,2,3,4,5,6)); ret=rpm*2*np.pi/60*RAD**2/15.11e-6; re75=ret*.75*np.array([np.interp(.75,RR,x) for x in ch]); vt=rpm*2*np.pi/60*RAD
name=np.array([f'{c[0]} B{c[1]}' for c in C]); out={}
for a in sys.argv[3:]:
    k,f=a.split('='); p=polar(f); lo=np.full(len(C),-5.); hi=np.full(len(C),4.); y=lambda x,**q:solve(p,B,ch,be+np.radians(x)[:,None],J/np.pi,ret,**q)
    ok=(y(lo)[0]<CT)&(y(hi)[0]>CT)
    for _ in range(10): m=(lo+hi)/2; u=y(m)[0]>CT; hi=np.where(u,m,hi); lo=np.where(u,lo,m)
    Q=y(hi); Q0=y(hi,fac=1e-6); ok&=abs(Q[0]-CT)<.02*CT; out[k]=(ok,hi,(CP-Q[1])/CP,(CP-Q[1])/(Q[1]-Q0[1]))
import os
if os.environ.get('OUT'): np.savez(os.environ['OUT'],name=name,re=re75,vt=vt,rpm=rpm,RAD=RAD,J=J,CT=CT,CP=CP,**{f'{k}_{i}':v for k,o in out.items() for i,v in enumerate(o)})
if __name__=='__main__' and not os.environ.get('OUT'):
    S=[('5 in 4000',5,4e3),('5 in 5000',5,5e3),('5 in 6000',5,6e3),('9 in 2000',9,2e3),('9 in 3000',9,3e3),('9 in 4000',9,4e3),('9 in 5000',9,5e3)]; n9=RAD>.1; da2=np.array(['4002' in x for x in name])
    for which,title in((2,'missing share of measured power'),(3,'missing / computed profile power'),(1,'pitch trim, deg')):
        print(f'\nDA4002, {title}: mean (spread, runs)'); print(f"{'':10}{'Re':>7}{'tip m/s':>8}"+''.join(f'{k:>20}' for k in out))
        for s,d,r in S:
            k=(n9==(d==9))&(abs(rpm-r)<150)&da2; print(f'{s:10}{re75[k].mean():7.0f}{vt[k].mean():8.0f}'+''.join(f'{np.mean(o[which][k&o[0]]):+12.2f} ({np.std(o[which][k&o[0]]):.2f},{(k&o[0]).sum()})' for o in out.values()))
    print('\nerror in power (share) fitted as a + b ln(Re/30k) + c ln(tip speed/40) + d (9 in: 0, 5 in: 1), DA4002')
    for k,o in out.items():
        q=o[0]&da2; 
        for lab,X in(('Re',[np.log(re75/3e4)]),('speed',[np.log(vt/40)]),('Re+speed',[np.log(re75/3e4),np.log(vt/40)]),('Re+size',[np.log(re75/3e4),(~n9)*1.]),('speed+size',[np.log(vt/40),(~n9)*1.])):
            A=np.c_[np.ones(q.sum()),np.array(X).T[q]]; s,*_=np.linalg.lstsq(A,o[2][q],rcond=None); print(f'  {k} {lab:11} rms left {np.std(o[2][q]-A@s):.3f}  ',np.round(s,3))
    print('\nall propellers, overall mean power error, and by blade')
    for k,o in out.items(): print(f'  {k} mean {100*np.mean(-o[2][o[0]]):+.1f}% abs {100*np.mean(abs(o[2][o[0]])):.1f}% n={o[0].sum()}/{len(C)}  '+'  '.join(f'{n[2:]}:{-100*np.mean(o[2][o[0]&(name==n)]):+.0f}' for n in sorted(set(name))))
