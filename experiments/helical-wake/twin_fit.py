"""Does the missing power follow Reynolds number, speed or size?  DA4002 only, runs that
every N_crit in the list solves; intervals from resampling whole runs (speed sweeps).
usage: twin_fit.py <dir with tw5.npz...: twin_power.py with OUT set>"""
import sys, numpy as np
Z={n:np.load(f'{sys.argv[1]}/tw{n}.npz') for n in(5,7,8,9)}; z=Z[5]; da=np.array(['4002' in x for x in z['name']]); n9=z['RAD']>.1; rng=np.random.default_rng(0)
run=np.unique(np.array([f'{a}{b}' for a,b in zip(z['name'],z['rpm'])]),return_inverse=True)[1]
lr=np.log(z['re']/3e4); lv=np.log(z['vt']/40)
for S in((5,7),(5,7,8),(5,7,8,9)):
    k=da&np.all([Z[n][f'N{n}_0'] for n in S],axis=0); print(f'\nruns solved by all of {S}: {k.sum()} (5 in {(k&~n9).sum()})')
    for n in S:
        y=Z[n][f'N{n}_3']; g=[y[k&a&(abs(z["rpm"]-r)<150)] for a,r in((~n9,4e3),(~n9,5e3),(~n9,6e3),(n9,2e3),(n9,3e3),(n9,4e3),(n9,5e3))]
        def fit(ix): A=np.c_[np.ones(len(ix)),lr[ix],lv[ix]]; return np.linalg.lstsq(A,y[ix],rcond=None)[0]
        ix=np.flatnonzero(k); R=np.unique(run[ix]); bs=np.array([fit(np.concatenate([ix[run[ix]==q] for q in rng.choice(R,len(R))])) for _ in range(1000)]); lo,hi=np.percentile(bs,[2.5,97.5],axis=0); s=fit(ix)
        print(f'  N{n} missing/profile  5in 4,5,6k:',*[f'{q.mean():+.2f}' if len(q) else '  -  ' for q in g[:3]],' 9in 2,3,4,5k:',*[f'{q.mean():+.2f}' for q in g[3:]],f'| per ln Re {s[1]:+.2f} [{lo[1]:+.2f},{hi[1]:+.2f}]  per ln speed {s[2]:+.2f} [{lo[2]:+.2f},{hi[2]:+.2f}]')
# lift: pitch trim at equal Re
print('\npitch trim (deg), 5 in 6000 and 9 in 2000 rpm, Re 23-25k; runs without a solution of the total')
for n in Z:
    o=Z[n]; ok=o[f'N{n}_0']; t=o[f'N{n}_1']; a=da&~n9&(abs(z['rpm']-6e3)<150); b=da&n9&(abs(z['rpm']-2e3)<150); print(f'  N{n}',*[f'{t[q&ok].mean():+.1f} unsolved {(q&~ok).sum()}/{q.sum()}' for q in(a,b)])
