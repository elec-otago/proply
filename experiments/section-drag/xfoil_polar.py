"""The same polars from XFOIL.  usage: xfoil_polar.py <xfoil> <n_crit> <out.csv> <re,...> <outline.dat>..."""
import sys, subprocess, tempfile, os, re
from multiprocessing import Pool
X, NC, OUT = os.path.abspath(sys.argv[1]), sys.argv[2], sys.argv[3]; RES = sys.argv[4].split(',')
def one(a):
    f, r = a; n = os.path.basename(f)[:-4]; rows = []
    for s in ('0 -6 -0.5', '0.5 12 0.5'):
        with tempfile.TemporaryDirectory() as d:
            subprocess.run(['cp', f, d+'/a.dat'], check=True)
            try: subprocess.run([X], input=f'PLOP\nG F\n\nLOAD a.dat\nPANE\nOPER\nVPAR\nN {NC}\n\nVISC {r}\nITER 100\nPACC\np.txt\n\nASEQ {s}\nPACC\n\nQUIT\n', text=True, cwd=d, timeout=25, capture_output=True)  # needs LD_PRELOAD=nofpe.so with Debian's build
            except subprocess.TimeoutExpired: pass
            if os.path.exists(d+'/p.txt'):
                for l in open(d+'/p.txt'):
                    q = l.split()
                    if len(q) >= 7 and re.match(r'-?\d+\.\d+$', q[0]): rows.append(f'{n},{r},{q[0]},{q[1]},{q[2]}')
    return rows
if __name__ == '__main__':
    with Pool(3) as p: R = p.map(one, [(f, r) for f in sys.argv[5:] for r in RES], chunksize=1)
    open(OUT, 'w').write('section,re,alpha,cl,cd\n'+'\n'.join(x for r in R for x in r)+'\n')
