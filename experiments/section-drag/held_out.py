"""Held-out sections: every clean, unflapped section of volume 3 at most 13% thick whose
outline is not among the fitted ones.  usage: held_out.py <LSAT dir> <out dir>"""
import re,sys,os
L,O=sys.argv[1:]; os.makedirs(O,exist_ok=True)
R=lambda n: open(f'{L}/v3/volume03/{n}03.TXT',errors='replace').read()
d,c=R('DRAG'),R('COORD'); parts=re.split(r'^:+\s*\n(\S+)\s*\n:+\s*\n',c,flags=re.M); files={k.lower():v for k,v in zip(parts[1::2],parts[2::2])}
seen={'SD7037','E374','E387','S7012','RG15','SD7032'}      # fitted
special={'clarky':'clarkysm.dat','ultrasport1000':'us1000root.dat','falcon56mkiii':'falcon.dat','cgultimate':'ultimate.dat','esa':'esa40.dat'}
m=open(O+'/measured.csv','w'); m.write('section,re,alpha,cl,cd\n')
for b in re.split(r'(?=^Airfoil:)',d,flags=re.M)[1:]:
    n=b.split('\n')[0][9:].strip(); stem=re.sub(r'\s*\(.*','',n); cm=re.search(r'Comment:(.*)',b)[1].strip().lower()
    if cm not in('clean','flap = 0 degs: clean') or stem in seen: continue
    seen.add(stem); k=re.sub(r'\W','',stem).lower(); f=special.get(k) or (k+'sm.dat' if k+'sm.dat' in files else k+'.dat')
    if f not in files: print('no outline',n); continue
    pts=[tuple(map(float,l.split())) for l in files[f].split('\n') if re.match(r'^\s*-?\d*\.\d+\s+-?\d*\.\d+\s*$',l)]
    i=min(range(len(pts)),key=lambda j:pts[j][0]); U,W=sorted(pts[:i+1]),sorted(pts[i:])
    def at(P,x):
        for (a,ya),(q,yq) in zip(P,P[1:]):
            if a<=x<=q and q>a: return ya+(yq-ya)*(x-a)/(q-a)
        return float('nan')
    t=max(at(U,x/100)-at(W,x/100) for x in range(5,90)); print(f'{n:20} {t:.3f}','used' if t<=.13 else 'too thick')
    if t>.13: continue
    key=re.sub(r'\W+','_',n).strip('_'); open(f'{O}/{key}.dat','w').write('\n'.join(f'{a:.6f} {q:.6f}' for a,q in pts)+'\n')
    for s in re.split(r'Average Reynolds #:',b)[1:]:
        for l in s.split('\n'):
            q=l.split()
            if len(q)>=3 and re.match(r'-?\d+\.\d+$',q[0]) and re.match(r'-?\d+\.\d+$',q[2]): m.write(f'{key},{s.split()[0]},{q[0]},{q[1]},{q[2]}\n')
