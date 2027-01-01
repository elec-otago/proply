"""Closed and blunt outlines, and Clark Y of several thicknesses (camber kept, as XFOIL's TSET).
usage: blunt_outlines.py <raw outline dir> <clark y outline> <out dir>"""
import sys,os
import numpy as np
I,CY,O=sys.argv[1:]; N=42; x=(1-np.cos(np.linspace(0,np.pi,N)))/2
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
def spline(s,p,t):
    h=np.diff(s); n=len(s); A=np.eye(n); b=np.zeros_like(p); i=np.arange(1,n-1); A[i,i-1],A[i,i],A[i,i+1]=h[:-1],2*(h[:-1]+h[1:]),h[1:]
    d=np.diff(p,axis=0)/h[:,None]; b[1:-1]=6*np.diff(d,axis=0); M=np.linalg.solve(A,b); k=np.clip(np.searchsorted(s,t,'right')-1,0,n-2); H=h[k][:,None]; u=(t-s[k])[:,None]; v=H-u
    return (M[k]*v**3+M[k+1]*u**3)/(6*H)+(p[k]/H-M[k]*H/6)*v+(p[k+1]/H-M[k+1]*H/6)*u
def sides(f):
    p=np.loadtxt(f); p=p[np.r_[True,np.any(np.abs(np.diff(p,axis=0))>1e-7,axis=1)]]; s=np.r_[0,np.cumsum(np.hypot(*np.diff(p,axis=0).T))]; q=spline(s,p,np.linspace(0,s[-1],20001)); i=np.argmin(q[:,0]); q=q-q[i]; q[:,1]-=0; c=(q[0,0]+q[-1,0])/2; q=q/c
    up,lo=q[:i+1][::-1],q[i:]; g=lambda a:np.interp(x,a[:,0]/a[-1,0],a[:,1]); return g(up),g(lo)
def save(n,u,l): open(f'{O}/{n}.dat','w').write(n+'\n'+'\n'.join(f'{a:.7f} {b:.7f}' for a,b in np.r_[np.c_[x,u][::-1],np.c_[x,l][1:]])+'\n')
def te(u,l,gap): # trailing edge set to `gap`, moved linearly along the chord
    d=(gap-(u[-1]-l[-1]))/2; return u+d*x,l-d*x
for n in('SDA1045','SDA1075','SDA1100'):
    u,l=sides(f'{I}/{n}.dat'); print(n,'t',round((u-l).max(),4),'te',round(u[-1]-l[-1],5)); save(n+'c',*te(u,l,0)); save(n+'b',u,l)
u,l=sides(CY); cam,h=(u+l)/2,(u-l)/2; t0=2*h.max(); print('Clark Y t',round(t0,4),'te',2*h[-1])
for t in(8,9,10,12,15,20,27):
    k=t/100/t0; a=te(cam+h*k,cam-h*k,0); save(f'CY{t:02d}c',*a)
    if t<=15: save(f'CY{t:02d}b',*te(*a,.01))
