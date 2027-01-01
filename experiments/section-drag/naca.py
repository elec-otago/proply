import math
# closed-TE NACA 4-digit, 70 points a side-ish, TE upper -> LE -> TE lower
for n in "0006 2404 2406 4404 4406 6406 4409 6409 2412 4412 6412 4418".split():
    m,p,t=int(n[0])/100,int(n[1])/10,int(n[2:])/100
    def pt(x,s):
        yt=5*t*(.2969*x**.5-.126*x-.3516*x*x+.2843*x**3-.1036*x**4)
        if m==0: yc=d=0
        elif x<p: yc=m/p/p*(2*p*x-x*x); d=2*m/p/p*(p-x)
        else: yc=m/(1-p)**2*(1-2*p+2*p*x-x*x); d=2*m/(1-p)**2*(p-x)
        th=math.atan(d); return x-s*yt*math.sin(th), yc+s*yt*math.cos(th)
    N=35; xs=[(1-math.cos(math.pi*i/N))/2 for i in range(N+1)]
    P=[pt(x,1) for x in reversed(xs)]+[pt(x,-1) for x in xs[1:]]
    open(f"conv/o/naca{n}.dat","w").write(n+"\n"+"".join(f"{a:.6f} {b:.6f}\n" for a,b in P))
