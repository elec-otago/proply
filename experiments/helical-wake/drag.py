"""Fit one drag factor per model on the forward-flight runs, then judge the
static runs with it.  usage: drag.py <UIUC data dir> <polars.csv>"""
import sys
from multiprocessing import Pool
import cruise
from cruise import *
D = sys.argv[1]; P0 = polar(sys.argv[2]); C = cases(D); TT = {B: table(B) for B in (2, 3, 4)}
def err(a):
    kind, case, fac = a; g, B, rpm, J, CT, CP = case; pol = (P0[0], P0[1], P0[2], P0[3]*fac)
    t = np.loadtxt(f'{D}/{g}_geom.txt', skiprows=1); gp = np.interp(RR, t[:, 0], t[:, 0]*np.tan(np.radians(t[:, 2]))); c = np.interp(RR, t[:, 0], t[:, 1]); b = np.arctan(gp/RR); retip = rpm*2*np.pi/60*RAD*.18*RAD/15.11e-6
    f = lambda x: run(kind, B, c, b+np.radians(x), J/np.pi, retip, pol, TT[B])
    # lowest pitch that gives the thrust: scan up, then bisect
    xs = np.arange(-4, 5.1, 1.5); lo = None
    for x in xs:
        y = f(x)
        if y[0] > CT: hi = x; break
        lo = x
    else: return None
    if lo is None: return None
    for _ in range(7):
        m = .5*(lo+hi); y = f(m)
        if y[0] > CT: hi = m
        else: lo = m
    return 100*(y[1]/CP-1), m
if __name__ == '__main__':
    kinds = ['bemt', 'prandtl', 'helix']; facs = [1., 1.2, 1.4]; J = [(k, c, x) for k in kinds for c in C for x in facs]
    with Pool(7) as p: R_ = dict(zip([(k, c, x) for k, c, x in J], p.map(err, J, chunksize=2)))
    for k in kinds:
        cr = [np.mean([R_[k, c, x][0] for c in C if c[3] > 0 and R_[k, c, x]]) for x in facs]; x0 = np.interp(0, cr, facs)
        print(f'{k}: cruise bias by drag factor {np.round(cr,1)} -> factor {x0:.2f}'); s = []; w = []
        for c in C:
            v = [R_[k, c, x] for x in facs]
            if any(q is None for q in v): print('   no solution', c[:4]); continue
            e = np.interp(x0, facs, [q[0] for q in v]); (w if c[3] > 0 else s).append(e)
            if c[3] == 0: print(f'   static {c[0]} B{c[1]}: {e:+.1f}% trim {np.interp(x0, facs, [q[1] for q in v]):+.1f}')
        print(f'   static mean {np.mean(s):+.1f} |{np.mean(np.abs(s)):.1f}|   cruise |{np.mean(np.abs(w)):.1f}|')
