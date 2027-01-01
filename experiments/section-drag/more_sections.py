"""Clean sections up to 13% thick of SoarTech 8 (Princeton) and UIUC volumes 4 and 5, none of them
used to choose N_crit.  usage: more_sections.py <dir with s8, v4, v5> <dir with c_<name> outlines> <out dir>
Writes the outlines, st8.csv and v45.csv (measured drag) and te.csv (thickened trailing edges)."""
import re,sys,os,glob
L,C,O=sys.argv[1:]; os.makedirs(O,exist_ok=True)
rd=lambda f: open(f,errors='replace').read().replace('\r','')
num=lambda t:[tuple(map(float,l.split())) for l in t.split('\n') if re.match(r'^\s*-?\d*\.\d*\s+-?\d*\.?\d*\s*$',l)]
def outline(t,key):
    p=num(t)
    if not p: return 9.                                       # DF103: no outline published
    if p[0][0]>1.5: p=p[1:]                                  # point counts of a Lednicer file
    if p[0][0]<.5:                                           # leading edge first, both sides: reorder
        k=next(i for i in range(1,len(p)) if p[i][0]<p[i-1][0]-.5); p=p[:k][::-1]+p[k+1:]
    i=min(range(len(p)),key=lambda j:p[j][0]); U,W=sorted(p[:i+1]),sorted(p[i:])
    def at(P,x):
        for (a,y),(q,z) in zip(P,P[1:]):
            if a<=x<=q and q>a: return y+(z-y)*(x-a)/(q-a)
        return float('nan')
    t=max(at(U,x/100)-at(W,x/100) for x in range(5,90))
    if t<=.13: open(f'{O}/{key}.dat','w').write('\n'.join(f'{a:.6f} {b:.6f}' for a,b in p)+'\n')
    return t
H='section,re,alpha,cl,cd\n'; st,te,v=open(O+'/st8.csv','w'),open(O+'/te.csv','w'),open(O+'/v45.csv','w')
for f in(st,te,v): f.write(H)
alias={'NACA2.5411':'NACA2411','NACA0009':'NACA0009','HQ2/9':'HQ2-9','WB135/35':'WB13535','WB140/35/FB':'WB14035','NACA64A010':'NACA64'}
key=lambda n: re.sub(r'\W+','_',n).strip('_')
for b in re.split(r'(?=^Airfoil )',rd(L+'/s8/ALL.PD'),flags=re.M)[1:]:
    ls=b.split('\n'); n=ls[0][8:].strip(); thick='THICK T.E.' in n; base=n.replace(' THICK T.E.','').replace(' F0','')
    if n=='S2055 REPEAT': base='S2055'
    if re.search(r'UST|LST|TRIP|CLAY|TURB|REPEAT|SANDED|LOOSE|BLOW|GF|[NP]F\d|FLAT|MODIF',base): continue
    s=base.replace(' ',''); f=next((c for c in(alias.get(s),alias.get(s[:-1]),s,s[:-1]) if c and os.path.exists(f'{L}/s8/{c}.COR')),None)
    if not f: print('no outline',n); continue
    t=outline(rd(f'{L}/s8/{f}.COR'),'P_'+f)
    if t>.13: print(f'{n} {t:.3f} too thick'); continue
    k=3
    for _ in range(int(ls[2])):
        r,m=float(ls[k]),int(float(ls[k+1]))
        for l in ls[k+2:k+2+m]:
            cl,cd,al=map(float,l.split()); (te if thick else st).write(f'P_{f},{r},{al},{cl},{cd}\n')
        k+=2+m
V={'v5/volume05/ag12_drag.dat':'ag12','v5/volume05/ag16_drag.dat':'ag16','v5/volume05/ag24_drag.dat':'ag24','v5/volume05/ag35-r_drag.dat':'ag35','v5/volume05/ma409_drag.dat':'ma409','v5/volume05/cal2263m_drag.dat':'cal2263m','v5/volume05/cal1215j_drag.dat':'cal1215j','v5/volume05/cal4014l_drag.dat':'cal4014l','v5/volume05/s9000_fp0_drag.dat':'s9000','v5/volume05/s8064_drag.dat':'s8064','v4/volume04/sd2030_c_drg.txt':'sd2030'}
for f,n in V.items():
    t=outline(rd(f'{C}/c_{n}'),'U_'+n); print(f'{n} {t:.3f}'+(' too thick' if t>.13 else ''))
    if t>.13: continue
    for s in re.split(r'Average Reynolds #:',rd(f'{L}/{f}'))[1:]:
        for l in s.split('\n'):
            q=l.split()
            if len(q)>=4 and re.match(r'-?\d+\.\d+$',q[0]) and re.match(r'-?\d+\.\d+$',q[2]): v.write(f'U_{n},{s.split()[0]},{q[0]},{q[1]},{q[2]}\n')
