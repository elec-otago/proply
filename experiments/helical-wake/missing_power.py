"""How the power missing in forward flight varies with speed and loading.
The independent-annuli + Prandtl model, pitch trimmed to the measured thrust.
usage: missing_power.py <UIUC data dir> <polars.csv>"""
import sys, glob, re
from multiprocessing import Pool
from cruise import *
D = sys.argv[1]; pol = polar(sys.argv[2])
def one(a):
    g, B, rpm, J, CT, CP = a; t = np.loadtxt(f'{D}/{g}_geom.txt', skiprows=1); gp = np.interp(RR, t[:, 0], t[:, 0]*np.tan(np.radians(t[:, 2]))); c = np.interp(RR, t[:, 0], t[:, 1]); b = np.arctan(gp/RR); retip = rpm*2*np.pi/60*RAD*.18*RAD/15.11e-6
    f = lambda x, p=pol: run('prandtl', B, c, b+np.radians(x), J/np.pi, retip, p); lo, hi = -4., 3.
    if not f(lo)[0] < CT < f(hi)[0]: return None
    for _ in range(9):
        m = .5*(lo+hi); lo, hi = (lo, m) if f(m)[0] > CT else (m, hi)
    y = f(hi); y0 = f(hi, (pol[0], pol[1], pol[2], pol[3]*1e-6))
    return (g, B, rpm, J, CT, CP, CP-y[1], y[1]-y0[1], CT/(c[16]*B/np.pi))
if __name__ == '__main__':
    C = []
    for f in sorted(glob.glob(f'{D}/da40*_9x*.txt')):
        m = re.match(r'.*/(da40\d\d_9x[\d.]+)(?:_([34])b)?_\d+\w\w_(\d{4})\.txt', f)
        if not m or int(m[3]) < 2900 or '8.95' in f: continue
        a = np.array([[float(x) for x in l.split()] for l in open(f) if re.match(r'\s*[-\d.]', l)])
        for x in (.9, .6, .3): r = a[np.argmin(abs(a[:, 1]-x*a[:, 1].max()))]; C.append((m[1], int(m[2] or 2), int(m[3]), r[0], r[1], r[2]))
    with Pool(7) as p: R_ = [r for r in p.map(one, C, chunksize=1) if r]
    d = np.array([r[1:] for r in R_]); B, rpm, J, CT, CP, miss, prof, _ = d.T
    print(len(R_), 'of', len(C), 'runs; missing CP / computed profile CP, by speed and loading')
    for lo, hi in ((2900, 3200), (3900, 4200), (4900, 5200)):
        k = (rpm > lo) & (rpm < hi); print(f'  {lo+100} rpm: ratio {np.mean(miss[k]/prof[k]):.2f} ±{np.std(miss[k]/prof[k]):.2f}  missing CP {np.mean(miss[k]):.4f}  torque {1e3*np.mean(miss[k]*1.225*(rpm[k]/60)**2*(2*RAD)**5/2/np.pi):.2f} mN m  (n={k.sum()})')
    for g, n in sorted({(r[0], r[1]) for r in R_}):
        q = [r for r in R_ if r[:2] == (g, n)]; print(f'  {g} B{n}: ratio {np.mean([r[6]/r[7] for r in q]):.2f}  missing CP per blade {np.mean([r[6]/n for r in q]):.5f}')
    for name, X in [('x profile', np.c_[prof]), ('constant', np.c_[np.ones_like(prof)]), ('per blade', np.c_[B]), ('constant torque', np.c_[1/rpm**2]), ('profile + constant', np.c_[prof, np.ones_like(prof)]), ('profile + constant torque', np.c_[prof, 1e7/rpm**2])]:
        s, *_ = np.linalg.lstsq(X/CP[:, None], miss/CP, rcond=None); print(f'  fit {name:26} rms left {100*np.std((miss-X@s)/CP):.1f}% mean {100*np.mean((miss-X@s)/CP):+.1f}%  coefficients {np.round(s,4)}')
