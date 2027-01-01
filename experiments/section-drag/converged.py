import csv,collections
D={n:collections.Counter() for n in (5,7,9)}; M={n:{} for n in D}
for n in D:
    for r in csv.DictReader(open(f"conv/n{n}.csv")):
        a=float(r['alpha'])
        if -3<=a<=8: D[n][r['section'],float(r['re'])]+=1; M[n][r['section'],float(r['re']),a]=float(r['cd'])
res=[1e4,1.5e4,3e4,4.5e4,6e4,1e5]
print("converged of 23 (alpha -3..8), N5/N7/N9"); print("section ",*[f"{int(r):>9}" for r in res])
for s in sorted({k[0] for d in D.values() for k in d}): print(s,*[f"{D[5][s,r]:>3}/{D[7][s,r]:>2}/{D[9][s,r]:>2}" for r in res])
print("\nper Re: share converged, and longest run of missing angles in any section")
secs=sorted({k[0] for k in D[5]}); al=[-3+.5*i for i in range(23)]
for r in res:
    o=[]
    for n in (5,7,9):
        g=(0,'')
        for s in secs:
            run=0
            for a in al:
                run=0 if (s,r,a) in M[n] else run+1
                g=max(g,(run,s))
        o.append(f"N{n} {sum(D[n][s,r] for s in secs)/(23*len(secs)):.0%} gap {g[0]} {g[1]}")
    print(int(r),' | '.join(o))
