"""Simulated against measured section drag, at the measured lift coefficient.
usage: compare.py <measured.csv> <name=polars.csv>..."""
import sys, csv, collections
import numpy as np
def load(f):
    d = collections.defaultdict(list)
    for r in csv.DictReader(open(f)): d[r['section'], int(round(float(r['re']), -3)//1000)].append((float(r['alpha']), float(r['cl']), float(r['cd'])))
    return d
M = load(sys.argv[1]); P = dict(a.split('=') for a in sys.argv[2:]); P = {k: load(v) for k, v in P.items()}
NOM = [61, 101, 202, 302]
def ratio(pol, cl, cd):
    "simulated/measured cd at the same cl, on the attached side of the polar"
    a = np.array(sorted(pol)); k = a[:, 0] <= a[np.argmax(a[:, 1]), 0]; a = a[k]; i = np.argsort(a[:, 1]); x, y = a[i, 1], a[i, 2]
    return np.interp(cl, x, y)/cd if x[0] <= cl <= x[-1] else np.nan
print('ratio simulated/measured cd: mean over sections, lift 0.2-0.8 (spread between sections, points used)'); print(f"{'Re':>8}"+''.join(f'{k:>26}' for k in P)); per = {}
for R in NOM:
    s = f'{R}k'.rjust(8)
    for k, p in P.items():
        v = []; n = 0; tot = 0
        for (sec, r), m in M.items():
            if abs(r/R-1) > .05 or (sec, R) not in p: continue
            # correct the measured drag to the computed Reynolds number (under 3%)
            q = np.array([ratio(p[sec, R], cl, cd*(r/R)**.5) for _, cl, cd in m if .2 <= cl <= .8]); tot += len(q); q = q[np.isfinite(q)]; n += len(q)
            if len(q) >= 3: v.append(q.mean()); per[k, R, sec] = q.mean()
        s += f'{np.mean(v):10.2f} ±{np.std(v):.2f} ({n}/{tot})'.rjust(26) if v else ' '*26
    print(s)
print('\nby lift coefficient, all sections'); B = [(0, .2), (.2, .5), (.5, .8), (.8, 1.1)]
for R in NOM:
    for k, p in P.items():
        o = []
        for lo, hi in B:
            q = [ratio(p[sec, R], cl, cd*(r/R)**.5) for (sec, r), m in M.items() if abs(r/R-1) < .05 and (sec, R) in p for _, cl, cd in m if lo <= cl < hi]; q = np.array(q); q = q[np.isfinite(q)]; o.append(f'{np.median(q):.2f}' if len(q) > 4 else '  - ')
        print(f'  {R}k {k:8}', '  '.join(f'cl {lo}-{hi}: {x}' for (lo, hi), x in zip(B, o)))
print('\nby section at 61k'); secs = sorted({s for (_, R, s) in per if R == 61})
for s in secs: print(f'  {s:10}', '  '.join(f'{k} {per.get((k, 61, s), float("nan")):.2f}' for k in P))
