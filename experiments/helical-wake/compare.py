import sys; from wake import *; from multiprocessing import Pool
import os; U=os.environ['UIUC']+'/'
cases=[('da4002_9x2.85',2,'da4002_9x2.85_static_1115ga'),('da4002_9x4.76',2,'da4002_9x4.76_static_1120ga'),('da4002_9x6.75',2,'da4002_9x6.75_static_1107rd'),('da4022_9x6.75',2,'da4022_9x6.75_static_0767rd'),('da4022_9x6.75',3,'da4022_9x6.75_3b_static_0749md'),('da4022_9x6.75',4,'da4022_9x6.75_4b_static_1086ga')]
kinds=['bemt','prandtl','helix','contract']
def run(a):
    (geom,B,stat),kind,dtw,kw=a; g=np.loadtxt(U+geom+'_geom.txt',skiprows=1); d=np.loadtxt(U+stat+'.txt',skiprows=1)[-1]
    gp=lambda r:np.interp(r,g[:,0],g[:,0]*np.tan(np.radians(g[:,2])))      # geometric pitch, held beyond the data
    om=d[0]*2*np.pi/60; rad=.1143
    o=solve(kind,B,lambda r:np.interp(r,g[:,0],g[:,1]),lambda r:np.arctan(gp(r)/r)+np.radians(dtw),om*rad*.18*rad/15.11e-6,polar(os.environ['POLARS']),**kw)
    return 100*(o['CT']/d[1]-1),100*(o['CP']/d[2]-1),o['kappa'],o['conv'],d
if __name__=='__main__':
    dtw=float(sys.argv[1]) if len(sys.argv)>1 else 0.
    J=[(c,k,dtw,{}) for c in cases for k in kinds]
    with Pool(4) as p: R_=p.map(run,J,chunksize=1)
    print('error in CT / CP, % (induced-power factor)'); print(f"{'':22}"+''.join(f'{k:>20}' for k in kinds)); T=np.zeros((len(kinds),2))
    for i,c in enumerate(cases):
        row=R_[i*len(kinds):(i+1)*len(kinds)]; T+=[[abs(x[0]),abs(x[1])] for x in row]
        print(f'{c[0]:16} B={c[1]}  '+''.join(f"{x[0]:+7.1f}/{x[1]:+5.1f} ({x[2]:.2f}){'' if x[3] else '!'}" for x in row))
    print('mean |error|           '+''.join(f'{t[0]:8.1f}/{t[1]:5.1f}       ' for t in T/len(cases)))
