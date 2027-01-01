"""Forward-flight power at the measured thrust for every UIUC propeller of known section:
DA4002, DA4022 (SDA1075), DA4052 (SDA1045-1075-1100 along the span) and NR640 (Clark Y of
varying thickness), 5 and 9 in.  Annuli + Prandtl, as proply-rs/src/lift_line.rs; pitch
trimmed to the thrust; all runs solved at once.
usage: known_sections.py <c|b: closed or blunt edges> <polars.csv> <out.npz> <data dir>..."""
import sys,glob,re,csv,collections
import numpy as np
EDGE,POL,OUT=sys.argv[1:4]; DIRS=sys.argv[4:]; M=24; e=np.linspace(.2,1,M+1); RR=(e[1:]+e[:-1])/2; DR=np.diff(e); AL=np.radians(np.arange(-10,25.01,.25))
d=collections.defaultdict(lambda: collections.defaultdict(dict))
for r in csv.DictReader(open(POL)): d[r['section']][round(float(r['re']))][float(r['alpha'])]=(float(r['cl']),float(r['cd']))
def table(sec):
    q=d[sec]; L=[];C=[]
    for r in sorted(q):
        a=np.array(sorted(q[r])); v=np.array([q[r][x] for x in a]); a=np.radians(a)
        x=np.clip(np.maximum(AL-a[-1],a[0]-AL)/np.radians(15),0,1); w=x*x*(3-2*x)   # flat plate past the sweep, as proply
        L.append((1-w)*np.interp(AL,a,v[:,0])+w*2*np.pi*AL); C.append((1-w)*np.interp(AL,a,v[:,1])+w*1.28*abs(np.sin(AL)))
    return np.array(L),np.array(C)
CYT=[8,9,10,12,15,20,27]; NAMES=['SDA1045','SDA1075','SDA1100']+[f'CY{t:02d}' for t in CYT]
TT=[table(n+(EDGE if n+EDGE in d else 'c')) for n in NAMES]; LT=np.array([t[0] for t in TT]); CDT=np.array([t[1] for t in TT]); LR=np.log(sorted(d['SDA1075c']))
def sections(prop):
    "for each station: first section, second section, weight of the second"
    if prop.startswith('da40') and '4052' not in prop: return np.full(M,1),np.full(M,1),np.zeros(M)
    if '4052' in prop: x=np.interp(RR,[.45,.75,1.],[0,1,2]); i=np.minimum(x.astype(int),1); return i,i+1,x-i
    t=np.array([l.split() for l in open([q for D in DIRS for q in glob.glob(f'{D}/nr640_thick.txt')][0]).read().split('\n')[1:] if l.strip()],float)
    x=np.interp(100*np.interp(RR,t[:,0],t[:,1]),CYT,np.arange(len(CYT))); i=np.minimum(x.astype(int),len(CYT)-2); return i+3,i+4,x-i
def look(p,re_,al):
    s0,s1,ws=p; x=np.clip(np.log(np.maximum(re_,1)),LR[0],LR[-1]); i=np.clip(np.searchsorted(LR,x)-1,0,len(LR)-2); w=(x-LR[i])/(LR[i+1]-LR[i])
    y=np.clip((al-AL[0])/(AL[1]-AL[0]),0,len(AL)-1.001); j=y.astype(int); u=y-j
    f=lambda T,s:(1-w)*((1-u)*T[s,i,j]+u*T[s,i,j+1])+w*((1-u)*T[s,i+1,j]+u*T[s,i+1,j+1]); g=lambda T:(1-ws)*f(T,s0)+ws*f(T,s1); return g(LT),g(CDT)
def solve(p,B,c,beta,mu,ret,fac=1.,it=450):
    ui=np.full(c.shape,.05); vi=np.zeros(c.shape); B=B[:,None]; mu=mu[:,None]; ret=ret[:,None]
    for n in range(it):
        U=mu+ui; V=RR-vi; W=np.hypot(U,V); ph=np.arctan2(U,V); cl,cd=look(p,ret*W*c,beta-ph); G=.5*W*c*cl
        F=np.maximum(2/np.pi*np.arccos(np.exp(-B/2*(1-RR)/(RR*np.maximum(abs(np.sin(ph)),1e-3)))),.02); q=B*G*V/(4*np.pi*RR*F)
        un=-mu/2+np.sqrt(np.maximum(mu*mu/4+q,0)); vn=B*G/(4*np.pi*RR*F); ui+=.05*(un-ui); vi+=.05*(vn-vi)
    cd=cd*fac; k=B*.5*W**2*c*DR; return (k*(cl*np.cos(ph)-cd*np.sin(ph))).sum(1)*np.pi**2/4,(k*(cl*np.sin(ph)+cd*np.cos(ph))*RR).sum(1)*np.pi**3/4
C=[]; PITCH={'1.58':-10,'2.65':-5,'3.75':0,'4.92':5,'2.85':-10,'4.76':-5,'6.75':0,'8.95':5}
def geometry(D,g):
    f=f'{D}/{g}_geom.txt'
    if os.path.exists(f): return np.loadtxt(f,skiprows=1)
    # only one pitch was measured; the others are the same blades turned in the hub
    base,turn=(g[:-5]+'15deg',5) if g.startswith('nr') else (re.sub('x.*','x3.75' if '_5x' in g else 'x6.75',g),PITCH[g.split('x')[1]])
    t=np.loadtxt(f'{D}/{base}_geom.txt',skiprows=1); t[:,2]+=turn; return t
import os
for D in DIRS:
    for f in sorted(glob.glob(f'{D}/*.txt')):
        m=re.match(r'.*/((?:da40\d\d_([59])x[\d.]+)|(?:nr640_([59])_\d\ddeg))(?:_([34])b)?_\d+\w\w_(\d{4,5})\.txt',f)
        if not m: continue
        a=np.array([[float(x) for x in l.split()] for l in open(f) if re.match(r'\s*[-\d.]',l)]); big=(m[2] or m[3])=='9'
        for x in(.9,.6,.3):
            r=a[np.argmin(abs(a[:,1]-x*a[:,1].max()))]; C.append((m[1],int(m[4] or 2),int(m[5]),*r[:3],.1143 if big else .0635,D))
C=list(dict.fromkeys((c[:7]+(c[7],)) for c in C)); seen=set(); C=[c for c in C if not (c[:6] in seen or seen.add(c[:6]))]
t=[geometry(c[7],c[0]) for c in C]; S=[sections(c[0]) for c in C]; SEC=(np.array([s[0] for s in S]),np.array([s[1] for s in S]),np.array([s[2] for s in S]))
ch=np.array([np.interp(RR,g[:,0],g[:,1]) for g in t]); be=np.array([np.arctan(np.interp(RR,g[:,0],g[:,0]*np.tan(np.radians(g[:,2])))/RR) for g in t])
B,rpm,J,CT,CP,RAD=(np.array([c[i] for c in C],float) for i in(1,2,3,4,5,6)); ret=rpm*2*np.pi/60*RAD**2/15.11e-6; re75=ret*.75*np.array([np.interp(.75,RR,x) for x in ch]); vt=rpm*2*np.pi/60*RAD
name=np.array([f'{c[0]} B{c[1]}' for c in C])
if __name__=='__main__':
    lo=np.full(len(C),-5.); hi=np.full(len(C),5.); y=lambda x,**q:solve(SEC,B,ch,be+np.radians(x)[:,None],J/np.pi,ret,**q)
    ok=(y(lo)[0]<CT)&(y(hi)[0]>CT)
    for _ in range(9): m=(lo+hi)/2; u=y(m)[0]>CT; hi=np.where(u,m,hi); lo=np.where(u,lo,m)
    Q=y(hi); Q0=y(hi,fac=1e-6); ok&=abs(Q[0]-CT)<.02*CT; sig=B*ch.mean(1)/np.pi
    np.savez(OUT,name=name,B=B,re=re75,vt=vt,rpm=rpm,RAD=RAD,J=J,CT=CT,CP=CP,sigma=sig,ok=ok,trim=hi,share=(CP-Q[1])/CP,ratio=(CP-Q[1])/(Q[1]-Q0[1]))
    print(EDGE,len(C),'cases',ok.sum(),'solved')
