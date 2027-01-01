"""Resample design outlines to N points a side.  usage: outlines.py <in dir> <out dir> <N>"""
import sys, glob, os
import numpy as np
def CubicSpline(x, y):                              # natural cubic spline
    h = np.diff(x); n = len(x); A = np.eye(n); b = np.zeros_like(y); i = np.arange(1, n-1)
    A[i, i-1], A[i, i], A[i, i+1] = h[:-1], 2*(h[:-1]+h[1:]), h[1:]
    d = np.diff(y, axis=0)/h[:, None]; b[1:-1] = 6*np.diff(d, axis=0); M = np.linalg.solve(A, b)
    def f(t):
        k = np.clip(np.searchsorted(x, t, 'right')-1, 0, n-2); H = h[k][:, None]; u = (t-x[k])[:, None]; v = H-u
        return (M[k]*v**3+M[k+1]*u**3)/(6*H)+(y[k]/H-M[k]*H/6)*v+(y[k+1]/H-M[k+1]*H/6)*u
    return f
I, O, N = sys.argv[1], sys.argv[2], int(sys.argv[3]); os.makedirs(O, exist_ok=True)
for f in sorted(glob.glob(I+'/*.dat')):
    p = np.loadtxt(f); p = p[np.r_[True, np.any(np.abs(np.diff(p, axis=0)) > 1e-7, axis=1)]]
    s = np.r_[0, np.cumsum(np.hypot(*np.diff(p, axis=0).T))]; c = CubicSpline(s, p)
    t = np.linspace(0, s[-1], 20001); q = c(t); i = np.argmin(q[:, 0]); sl = t[i]
    # cosine spacing in arc length on each side, one leading-edge point
    b = np.linspace(0, np.pi, N); up = sl*(1-np.cos(b))/2; lo = sl+(s[-1]-sl)*(1-np.cos(b))/2
    q = c(np.r_[up, lo[1:]]); q -= q[N-1]; q /= .5*(q[0, 0]+q[-1, 0])
    for k in (slice(0, N), slice(N-1, None)):       # close the trailing edge
        e = q[0] if k.start == 0 else q[-1]; q[k] += np.outer(np.clip(q[k][:, 0], 0, 1), np.array([1, 0])-e)
    n = os.path.basename(f)[:-4]; open(f'{O}/{n}.dat', 'w').write(n+'\n'+'\n'.join(f'{a:.7f} {b_:.7f}' for a, b_ in q)+'\n')
