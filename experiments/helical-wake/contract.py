"""Static runs again, with the drag factor of drag.py and a contracting helical
wake.  usage: contract.py <UIUC data dir> <polars.csv> [drag factor]"""
import sys
from multiprocessing import Pool
from cruise import *
D = sys.argv[1]; P0 = polar(sys.argv[2]); FAC = float(sys.argv[3]) if len(sys.argv) > 3 else 1.4
pol = (P0[0], P0[1], P0[2], P0[3]*FAC); C = [c for c in cases(D) if c[3] == 0 and c[0] != 'da4002_9x6.75']
def err(a):
    (g, B, rpm, J, CT, CP), (kind, A) = a; t = np.loadtxt(f'{D}/{g}_geom.txt', skiprows=1); pit = t[:, 0]*np.tan(np.radians(t[:, 2])); retip = rpm*2*np.pi/60*RAD*.18*RAD/15.11e-6
    kw = {'A': A} if kind == 'contract' else {}
    f = lambda x: solve(kind, B, lambda r: np.interp(r, t[:, 0], t[:, 1]), lambda r: np.arctan(np.interp(r, t[:, 0], pit)/r)+np.radians(x), retip, pol, m=16, its=7, zmax=5., **kw)
    x0, x1 = -1., 0.5; y0, y1 = f(x0), f(x1)
    for _ in range(3):
        if abs(y1['CT']-CT) < 3e-3*CT: break
        x0, x1, y0 = x1, np.clip(x1+(CT-y1['CT'])*(x1-x0)/(y1['CT']-y0['CT']), -4, 4), y1; y1 = f(x1)
    return 100*(y1['CP']/CP-1), x1, y1['kappa'], 100*(y1['CT']/CT-1)
if __name__ == '__main__':
    K = [('prandtl', 1), ('helix', 1), ('contract', .9), ('contract', .78)]; J = [(c, k) for k in K for c in C]
    with Pool(7) as p: R_ = p.map(err, J, chunksize=1)
    for i, k in enumerate(K):
        r = R_[i*len(C):(i+1)*len(C)]; print(f'{k[0]:9} A={k[1]:<5}', ' '.join(f'{x[0]:+6.1f}% ({x[1]:+.1f}, k {x[2]:.2f}{"" if abs(x[3])<1 else "!"})' for x in r), f' mean {np.mean([x[0] for x in r]):+.1f} |{np.mean([abs(x[0]) for x in r]):.1f}|')
