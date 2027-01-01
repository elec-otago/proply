"""proply's NACA sections (Naca4::get_shape_points) with a trailing-edge gap.  usage: blunt_naca.py <out dir>"""
import sys
import numpy as np
def sec(m,p,t,te,n=42):
    n5=5*n; b=np.linspace(0,np.pi,n5); x=(1-np.cos(b))/2; yt=5*t*(.2969*x**.5-.126*x-.3516*x**2+.2843*x**3-.1036*x**4)+te/2*np.arange(n5)/(n5-1)
    yc=np.where(x>p,m/(1-p)**2*(1-2*p+2*p*x-x*x),m/p**2*(2*p*x-x*x)); th=np.arctan(np.where(x>p,2*m*(p-x)/(1-p)**2,2*m*(p-x)/p**2))
    u=np.c_[x-yt*np.sin(th),yc+yt*np.cos(th)][::5]; l=np.c_[x+yt*np.sin(th),yc-yt*np.cos(th)][::5]
    # both sides end at the same x, the gap kept
    mid=(u[-1]+l[-1])/2; g=np.hypot(*(u[-1]-l[-1]))/2
    for s,e in((u,mid+[0,g]),(l,mid-[0,g])): s+=(s[:,:1]/s[-1,0])*(e-s[-1])
    return np.r_[u[::-1],l[1:]]
if __name__=='__main__':
    for m,t in((0,6),(0,8),(0,12),(2,8),(4,6),(4,8),(4,12)):
        for te in(0,1,2,4,6,8,12):
            if te>t: continue
            n=f'N{m}4{t:02d}_{te:02d}'; open(f'{sys.argv[1]}/{n}.dat','w').write(n+'\n'+'\n'.join('%.7f %.7f'%tuple(q) for q in sec(m/100,.4,t/100,te/100))+'\n')
