"""Design outlines and measured drag polars of thin, clean sections.
usage: extract.py <dir with v1/volume01, v2/volume02> <out dir>"""
import sys, re
L, O = sys.argv[1:]
want = {1: ['E387 (A)', 'SD7003', 'SD7037 (B)', 'RG15 (B)', 'S7012 (B)', 'SD8020', 'SD6060', 'GM15', 'MA409', 'SD7032 (D)', 'SD8000', 'E374 (B)', 'MH45'], 2: ['MH32', 'S4083 (A)']}
m = open(O+'/measured.csv', 'w'); m.write('section,re,alpha,cl,cd\n')
for v, names in want.items():
    d = open(f'{L}/v{v}/volume0{v}/DRAG0{v}.TXT', errors='replace').read(); c = open(f'{L}/v{v}/volume0{v}/COORD0{v}.TXT', errors='replace').read()
    parts = re.split(r'^:+\s*\n(\S+)\s*\n:+\s*\n', c, flags=re.M); files = dict(zip(parts[1::2], parts[2::2]))
    for n in names:
        b = [b for b in re.split(r'(?=^Airfoil:)', d, flags=re.M)[1:] if b.split('\n')[0][9:].strip() == n and 'clean' in b[:400]][0]; key = re.sub(r'\W+', '_', n).strip('_')
        for s in re.split(r'Average Reynolds #:', b)[1:]:
            for l in s.split('\n'):
                q = l.split()
                if len(q) >= 3 and re.match(r'-?\d+\.\d+$', q[0]) and re.match(r'-?\d+\.\d+$', q[2]): m.write(f'{key},{s.split()[0]},{q[0]},{q[1]},{q[2]}\n')
        stem = re.sub(r'\s*\(.*', '', n).lower(); f = sorted(k for k in files if k.lower() in (stem+'.dat', stem+'sm.dat'))[-1]
        pts = [l.split() for l in files[f].split('\n') if re.match(r'^\s*-?\d*\.\d+\s+-?\d*\.\d+\s*$', l)]
        open(f'{O}/{key}.dat', 'w').write('\n'.join(f'{float(a):.6f} {float(b_):.6f}' for a, b_ in pts)+'\n')
