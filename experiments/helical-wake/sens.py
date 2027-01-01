from compare import *
if __name__=='__main__':
    cs=[cases[1],cases[3],cases[5]]; J=[(c,k,d,dict(its=9)) for c in cs for k in kinds for d in(-1.,1.)]
    with Pool(5) as p: R_=p.map(run,J,chunksize=1)
    print('CT/CP/FM error % at twist -1 deg and +1 deg'); i=0
    for c in cs:
        for k in kinds:
            s=f'{c[0]:14} B{c[1]} {k:9}'
            for d in(-1,1):
                x=R_[i]; i+=1; fm=100*((1+x[0]/100)**1.5/(1+x[1]/100)-1); s+=f'  {d:+d}: {x[0]:+6.1f} {x[1]:+6.1f} FM {fm:+6.1f}'
            print(s)
