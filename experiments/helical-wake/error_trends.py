"""What the power error follows, over all propellers of known section.
usage: error_trends.py <closed.npz> <blunt.npz>"""
import sys
import numpy as np
rng=np.random.default_rng(0)
for lab,f in(('closed edge',sys.argv[1]),('blunt edge',sys.argv[2])):
    z=np.load(f); n=z['name']; ok=z['ok']; fam=np.array([x[:6] for x in n]); big=z['RAD']>.1; e=-100*z['share']
    print(f'\n== {lab}: power error % at the measured thrust (positive: too much), mean/|mean| (solved of all)')
    for F in('da4002','da4022','da4052','nr640_'):
        for b in(False,True):
            k=(fam==F)&(big==b); 
            if k.any(): print(f'  {F} {"9 in" if b else "5 in"}: {e[k&ok].mean():+5.1f}/{abs(e[k&ok]).mean():4.1f} ({(k&ok).sum()} of {k.sum()})  trim {z["trim"][k&ok].mean():+.1f}  by rpm:',' '.join(f'{int(r/1000)}k {e[k&ok&(abs(z["rpm"]-r)<500)].mean():+.0f}({(k&ok&(abs(z["rpm"]-r)<500)).sum()})' for r in range(2000,10001,1000) if (k&ok&(abs(z['rpm']-r)<500)).sum()>2))
    print(f'  all: {e[ok].mean():+.1f}/{abs(e[ok]).mean():.1f}   9 in {e[ok&big].mean():+.1f}/{abs(e[ok&big]).mean():.1f}   Re>30k {e[ok&(z["re"]>3e4)].mean():+.1f}/{abs(e[ok&(z["re"]>3e4)]).mean():.1f} n={(ok&(z["re"]>3e4)).sum()}')
    run=np.unique(np.array([f'{a}{b}' for a,b in zip(n,z['rpm'])]),return_inverse=True)[1]
    V={'ln Re':np.log(z['re']/3e4),'ln speed':np.log(z['vt']/40),'9 in':big*1.,'ln CT/sigma':np.log(z['CT']/z['sigma']/.15),'J':z['J']-.5,'NR640':(fam=='nr640_')*1.}
    y=100*z['ratio']
    print('  fits of missing power, % of profile power; slopes [95% interval over runs]')
    for hi in(0,25e3):
        K=ok&(z['re']>hi)&np.isfinite(y)&(z['CT']>.01)
        for T in(['ln Re'],['ln speed'],['ln Re','ln speed'],['ln Re','ln speed','9 in'] if False else ['ln Re','9 in'],['ln Re','ln speed','ln CT/sigma'],['ln Re','ln speed','ln CT/sigma','NR640']):
            X=np.c_[np.ones(len(y)),np.array([V[t] for t in T]).T]; ix=np.flatnonzero(K); s=np.linalg.lstsq(X[ix],y[ix],rcond=None)[0]; R=np.unique(run[ix]); G={q:ix[run[ix]==q] for q in R}
            bs=[]
            for _ in range(400): j=np.concatenate([G[q] for q in rng.choice(R,len(R))]); bs.append(np.linalg.lstsq(X[j],y[j],rcond=None)[0])
            l,h=np.percentile(bs,[2.5,97.5],axis=0); print(f'   Re>{hi/1e3:.0f}k n={len(ix)} rms {np.std(y[ix]-X[ix]@s):4.1f} (raw {np.std(y[ix]):.1f})  const {s[0]:+.0f}  '+'  '.join(f'{t} {s[i+1]:+.0f} [{l[i+1]:+.0f},{h[i+1]:+.0f}]' for i,t in enumerate(T)))
