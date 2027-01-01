"""Static and forward-flight check against the UIUC propeller data.

Every blade is turned in pitch until it gives the measured thrust; the error
in the power it then absorbs is the model's.  (The blades' twist is known to
1-2 degrees only, which would otherwise swamp the difference.)

usage: cruise.py <UIUC data dir> <polars.csv> [cases.csv to write]
"""
import sys, glob, os, re
from wake import *
M, R0, RAD = 24, 0.2, 0.1143
E_, RR = edges(M, R0); DR = np.diff(E_)
LAMS = np.geomspace(0.02, 0.7, 14)

def table(B):
    "influence matrices over the wake pitch, times the pitch (nearly constant)"
    K = [matrices(M, B, 'helix', l, 0., .1, r0=R0) for l in LAMS]
    return np.array([k[2]*l for k, l in zip(K, LAMS)]), np.array([k[3]*l for k, l in zip(K, LAMS)])
def at(T, lam):
    x = np.clip(np.log(lam/LAMS[0])/np.log(LAMS[1]/LAMS[0]), 0, len(LAMS)-1.001); i = int(x); w = x-i
    return ((1-w)*T[0][i]+w*T[0][i+1])/lam, ((1-w)*T[1][i]+w*T[1][i+1])/lam

def run(kind, B, c, beta, mu, re_tip, pol, T=None):
    "mu: forward speed / tip speed"
    ui = np.full(M, .05); vi = np.zeros(M); ct = .005
    for n in range(1500):
        U = mu+ui; V = RR-vi; W = np.hypot(U, V); ph = np.arctan2(U, V); cl, cd = look(pol, re_tip*W*c/.18, beta-ph); G = .5*W*c*cl
        if kind == 'helix':
            if n % 25 == 0: Ku, Kv = at(T, mu/2+np.sqrt(mu*mu/4+max(ct, 1e-5)/2))
            un, vn = Ku@G, Kv@G
        else:
            F = 1. if kind == 'bemt' else np.maximum(2/np.pi*np.arccos(np.exp(-B/2*(1-RR)/(RR*np.maximum(abs(np.sin(ph)), 1e-3)))), .02)
            q = B*G*V/(4*np.pi*RR*F); un = -mu/2+np.sqrt(np.maximum(mu*mu/4+q, 0)); vn = B*G/(4*np.pi*RR*F)
        d = max(np.max(abs(un-ui)), np.max(abs(vn-vi))); ui += .05*(un-ui); vi += .05*(vn-vi)
        dT = B*.5*W**2*c*(cl*np.cos(ph)-cd*np.sin(ph))*DR; dQ = B*.5*W**2*c*(cl*np.sin(ph)+cd*np.cos(ph))*RR*DR
        ct += .1*(dT.sum()/np.pi-ct)
        if d < 1e-5 and n > 60: break
    return dT.sum()*np.pi**2/4, dQ.sum()*np.pi**3/4, d < 1e-3

def cases(D):
    out = []
    for g, tag, B in [('da4002_9x2.85', '', 2), ('da4002_9x4.76', '', 2), ('da4002_9x6.75', '', 2), ('da4022_9x6.75', '', 2), ('da4022_9x6.75', '_3b', 3), ('da4022_9x6.75', '_4b', 4)]:
        st = [f for f in glob.glob(f'{D}/{g}{tag}_static_*') if tag or not re.search('_[34]b_', f)][0]; d = np.loadtxt(st, skiprows=1)[-1]; out.append((g, B, d[0], 0., d[1], d[2]))
        fs = [f for f in glob.glob(f'{D}/{g}{tag}_*_*.txt') if not re.search('static|geom', f) and (tag or not re.search('_[34]b_', f))]
        f = max(fs, key=lambda f: int(f[-8:-4])); a = np.loadtxt(f, skiprows=1); rpm = int(f[-8:-4]); top = a[:, 1].max()
        for x in (.95, .6, .35):                  # shares of the top thrust in the run
            r = a[np.argmin(abs(a[:, 1]-x*top))]; out.append((g, B, rpm, r[0], r[1], r[2]))
    return out

if __name__ == '__main__':
    D = sys.argv[1]; pol = polar(sys.argv[2]); C = cases(D); TT = {B: table(B) for B in (2, 3, 4)}
    if len(sys.argv) > 3: open(sys.argv[3], 'w').write('\n'.join(','.join(map(str, c)) for c in C)+'\n')
    kinds = ['bemt', 'prandtl', 'helix']; tot = {k: [[], []] for k in kinds}; tw = {k: [] for k in kinds}
    print('power error % at the measured thrust (pitch trim, deg)\n'+' '*33+''.join(f'{k:>18}' for k in kinds))
    for g, B, rpm, J, CT, CP in C:
        t = np.loadtxt(f'{D}/{g}_geom.txt', skiprows=1); gp = np.interp(RR, t[:, 0], t[:, 0]*np.tan(np.radians(t[:, 2]))); c = np.interp(RR, t[:, 0], t[:, 1]); b = np.arctan(gp/RR)
        retip = rpm*2*np.pi/60*RAD*.18*RAD/15.11e-6; s = f'{g:14} B{B} {rpm:5.0f} J={J:.2f}'
        for k in kinds:
            f = lambda x: run(k, B, c, b+np.radians(x), J/np.pi, retip, pol, TT[B]); x0, x1 = 0., -1.; y0, y1 = f(x0), f(x1)
            for _ in range(5):
                if abs(y1[0]-CT) < 1e-3*CT or y1[0] == y0[0]: break
                x0, x1, y0 = x1, np.clip(x1+(CT-y1[0])*(x1-x0)/(y1[0]-y0[0]), -8, 8), y1; y1 = f(x1)
            e = 100*(y1[1]/CP-1); ok = y1[2] and abs(y1[0]-CT) < .01*CT; s += f'{e:+9.1f} ({x1:+.1f}){"" if ok else "!"}'
            if ok: tot[k][int(J > 0)].append(abs(e)); tw[k].append(x1)
        print(s)
    for i, n in enumerate(['static', 'cruise']): print(f'mean |error| {n:19}', ''.join(f'{np.mean(tot[k][i]):10.1f} (n={len(tot[k][i])})' for k in kinds))
    print('pitch trim, mean and spread     ', ''.join(f'{np.mean(tw[k]):+9.2f} ±{np.std(tw[k]):.2f} ' for k in kinds))
