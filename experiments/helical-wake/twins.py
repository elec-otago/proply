"""Model-free: the 5 in and 9 in DA4002 have the same shape.  If only the Reynolds number
matters, CP at the same J (or CT at rest) is the same at the same Reynolds number.
usage: twins.py <9 in dir> <5 in dir>"""
import sys,glob,re
import numpy as np
D9,D5=sys.argv[1:]; twins=[('5x1.58','9x2.85'),('5x2.65','9x4.76'),('5x3.75','9x6.75'),('5x4.92','9x8.95')]
c75={}
def geom(D,g): return np.loadtxt(f'{D}/da4002_{g}_geom.txt',skiprows=1)
def Re(g,c,rpm): R=.0635 if g[0]=='5' else .1143; return rpm*2*np.pi/60*R*.75*c*R/15.11e-6
print('geometry: chord and twist, 5 in less 9 in, at .3 .5 .75 .9 R')
for a,b in twins:
    A,B=geom(D5,a),geom(D9,b); x=[.3,.5,.75,.9]; f=lambda G,i:np.interp(x,G[:,0],G[:,i])
    print(f'  {a:7}{b:7}',np.round(f(A,1)-f(B,1),4),np.round(f(A,2)-f(B,2),2)); c75[a]=f(A,1)[2]; c75[b]=f(B,1)[2]
print('at rest: CT, CP and figure of merit by Re at .75 R (interpolated in log Re)')
for a,b in twins:
    S={}
    for g,D in((a,D5),(b,D9)):
        f=[f for f in glob.glob(f'{D}/da4002_{g}_static_*')][0]; d=np.loadtxt(f,skiprows=1); S[g]=(np.log(Re(g,c75[g],d[:,0])),d)
    lo=max(S[a][0][0],S[b][0][0]); hi=min(S[a][0][-1],S[b][0][-1]); r=np.linspace(lo,hi,4)
    for q in r:
        v=[[np.interp(q,S[g][0],S[g][1][:,i]) for i in(0,1,2)] for g in(a,b)]; fm=[x[1]**1.5/x[2]*(2/np.pi)**.5 for x in v]
        print(f'  {a:7}{b:7} Re {np.exp(q):6.0f}  rpm {v[0][0]:5.0f}/{v[1][0]:5.0f}  CT {v[0][1]:.4f}/{v[1][1]:.4f} ({v[0][1]/v[1][1]-1:+.1%})  CP {v[0][2]:.4f}/{v[1][2]:.4f} ({v[0][2]/v[1][2]-1:+.1%})  FM {fm[0]:.3f}/{fm[1]:.3f}')
print('forward flight: runs within 25% in Re; 5 in less 9 in at the same CT')
for a,b in twins:
    F=lambda g,D:[(int(f[-8:-4]),np.array([[float(x) for x in l.split()] for l in open(f) if re.match(r'\s*[-\d.]',l)])) for f in sorted(glob.glob(f'{D}/da4002_{g}_*_[0-9]*.txt')) if 'static' not in f]
    for n,x in F(a,D5):
        for m,y in F(b,D9):
            p,q=Re(a,c75[a],n),Re(b,c75[b],m)
            if abs(np.log(p/q))>.25: continue
            o=[]
            for J in np.linspace(max(x[0,0],y[0,0]),min(x[x[:,1]>.01][-1,0],y[y[:,1]>.01][-1,0]),4):
                u=[np.interp(J,z[:,0],z[:,i]) for z in(x,y) for i in(1,2)]; o.append(f'J {J:.2f} CT {u[0]:.4f}/{u[2]:.4f} CP {u[1]:.4f}/{u[3]:.4f} ({u[1]/u[3]-1:+.0%}) eta {J*u[0]/u[1]:.2f}/{J*u[2]/u[3]:.2f}')
            print(f'  {a} {n} rpm Re {p:.0f} | {b} {m} rpm Re {q:.0f}'); [print('     ',s) for s in o]
