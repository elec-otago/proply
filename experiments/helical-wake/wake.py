"""Hover wake models on one blade-element solver: what do tip loss and contraction change?
 bemt   independent annuli (many blades)
 prandtl  same with Prandtl's F on axial and swirl momentum
 helix  B discrete helical vortices per edge, no contraction
 contract  same, tip path of Landgrebe; inner edges shrink in proportion
"""
import numpy as np
R=1.0
def edges(m,r0=0.2): e=np.linspace(r0,1,m+1); return e,0.5*(e[1:]+e[:-1])
def seg(P,A,B_,core):
    "velocity at points P (n,3) of unit segments A->B (k,3): (n,k,3)"
    r1=P[:,None]-A[None]; r2=P[:,None]-B_[None]; l=(B_-A)[None]
    c=np.cross(r1,r2); n1=np.linalg.norm(r1,axis=2); n2=np.linalg.norm(r2,axis=2)
    c2=(c**2).sum(2)+core**2*(l**2).sum(2)
    return c*((l*(r1/n1[...,None]-r2/n2[...,None])).sum(2)/c2/(4*np.pi))[...,None]
def path(a,kind,lam,ct,sig,B,psi,twist=-10.,A=0.78,contract_inner=True):
    """radius and depth of a filament from edge a (fraction of R) at wake age psi.
    lam: axial transport speed at the disc / tip speed"""
    if kind=='helix': return np.full_like(psi,a), lam*psi
    g=0.145+27*ct; s=A+(1-A)*np.exp(-g*psi)
    k1=0.25*(ct/sig-0.001*twist*0); k2=1.41*np.sqrt(ct/2); pb=2*np.pi/B
    ztip=np.where(psi<pb,k1*psi,k1*pb+k2*(psi-pb))
    # inner sheets: carried by the stream inside the wake, which speeds up as it narrows
    dz=lam/s**2; zin=np.concatenate([[0],np.cumsum(0.5*(dz[1:]+dz[:-1])*np.diff(psi))])
    w=np.clip((a-0.85)/0.15,0,1)     # outer 15%: rolls up into the tip vortex
    return a*s,(1-w)*zin+w*ztip
def matrices(m,B,kind,lam,ct,sig,core=0.01,zmax=8.,**k):
    e,r=edges(m,k.pop('r0',0.2)); turns=np.clip(zmax/(2*np.pi*max(lam,1e-3)),4,60)
    near=np.linspace(0,4*np.pi,97); far=np.arange(4*np.pi+np.pi/8,2*np.pi*turns,np.pi/8)
    psi=np.concatenate([near,far]); P=np.stack([r,0*r,0*r],1); V=np.zeros((m,m+1,3))
    for j,a in enumerate(e):
        rr,z=path(a,kind,lam,ct,sig,B,psi,**k)
        for b in range(B):
            t=2*np.pi*b/B-psi           # the wake lags the blade, which turns towards +y
            Q=np.stack([rr*np.cos(t),rr*np.sin(t),-z],1)
            V[:,j]+=seg(P,Q[:-1],Q[1:],core).sum(1)
    # trailing strength at edge j: G[j-1]-G[j] leaves the blade
    K=V[:,1:]-V[:,:-1]                  # velocity per unit bound circulation of station j
    return e,r,-K[:,:,2],K[:,:,1]       # downwash, swirl along the rotation
def polar(csv):
    d=np.genfromtxt(csv,delimiter=',',names=True); re=np.unique(d['re']); n=len(re)
    al=d['alpha'].reshape(n,-1)[0]; return np.log(re),al,d['cl'].reshape(n,-1),d['cd'].reshape(n,-1)
def look(pol,re,al):
    lr,a,cl,cd=pol; x=np.clip(np.log(np.maximum(re,1)),lr[0],lr[-1]); i=np.clip(np.searchsorted(lr,x)-1,0,len(lr)-2); w=(x-lr[i])/(lr[i+1]-lr[i])
    f=lambda T: np.array([(1-w[k])*np.interp(al[k],a,T[i[k]])+w[k]*np.interp(al[k],a,T[i[k]+1]) for k in range(len(al))])
    return f(cl),f(cd)
def solve(kind,B,c,beta,re_tip,pol,m=24,r0=0.2,its=14,**k):
    """chord c(r)/R, pitch beta(r). Returns CT, CP (propeller definitions), r, downwash, circulation."""
    e,r=edges(m,r0); dr=np.diff(e); c=c(r); beta=beta(r); sig=B*np.mean(c)/np.pi
    ct=0.01; G=0.02*np.ones(m)*(1-r)**.5
    def loads(ui,vi):
        U=ui; V=r-vi; W=np.hypot(U,V); ph=np.arctan2(U,V); cl,cd=look(pol,re_tip*W*c/0.18,beta-ph); return W,ph,cl,cd
    ui=np.full(m,.07); vi=np.zeros(m)
    for it in range(its if kind not in('bemt','prandtl','today') else 1):
        if kind in('helix','contract'): _,_,Ku,Kv=matrices(m,B,kind,np.sqrt(ct/2),ct,sig,r0=r0,**k)
        for n in range(400):
            W,ph,cl,cd=loads(ui,vi); G=0.5*W*c*cl
            if kind in('helix','contract'): un,vn=Ku@G,Kv@G
            else:
                F=1. if kind=='bemt' else np.maximum(2/np.pi*np.arccos(np.exp(-B/2*(1-r)/(r*np.maximum(np.abs(np.sin(ph)),1e-3)))),.02)
                # annulus: dT = 4 pi r F u^2, with dT = B G V
                un=np.sqrt(np.maximum(B*G*(r-vi)/(4*np.pi*r*F),0)); vn=B*G/(4*np.pi*r*F)
            ui+=.06*(un-ui); vi+=.06*(vn-vi)
            if np.max(abs(un-ui))<1e-6: break
        dT=B*0.5*W**2*c*(cl*np.cos(ph)-cd*np.sin(ph))*dr; dQ=B*0.5*W**2*c*(cl*np.sin(ph)+cd*np.cos(ph))*r*dr
        new=max(dT.sum()/np.pi,1e-4)
        if abs(new-ct)<1e-5: ct=new;break
        ct=.5*ct+.5*new
    T,Q=dT.sum(),dQ.sum()
    dTi=B*G*(r-vi)*dr; ideal=dTi.sum(); mom=np.sum(4*np.pi*r*ui**2*dr)
    return dict(CT=T*np.pi**2/4,CP=Q*np.pi**3/4,r=r,u=ui.copy(),G=G,conv=n<399,kappa=np.sum(dTi*ui)/(ideal*np.sqrt(ideal/2/np.pi)))
if __name__=='__main__':
    # Check: prescribed circulation. Many blades on a rigid wake must give momentum theory.
    m=24; e,r=edges(m)
    for B in(2,3,4,30):
        for lam in(.05,.1):
            _,_,Ku,Kv=matrices(m,B,'helix',lam,.01,.1); G=np.ones(m)*4*np.pi*lam**2/B
            u=Ku@G; print('B',B,'lam',lam,'u/u_momentum at r=.5 %.3f .75 %.3f .9 %.3f mean %.3f'%(*(np.interp([.5,.75,.9],r,u)/lam),np.sum(u*r)/np.sum(r)/lam))
