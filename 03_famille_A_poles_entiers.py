"""Poles entiers (Ball a=4) + poids i^t : tuer log2/G/beta(4) par combinaison de R*x^k, x=(t+n/2)^2."""
from forms import *
import mpmath as mp, math, sympy
mp.mp.dps=1500
RE=[1,0,-1,0]; IM=[0,1,0,-1]
def lcmden(d):
    L=1
    for v in d.values(): L=L*v.denominator//math.gcd(L,v.denominator)
    return L
def ball_times_x(n,a,k):
    # R(t) * (t+n/2)^(2k) : facteurs linéaires (t + n/2) répétés 2k fois -> via general_pf en t
    poles={j:a for j in range(n+1)}
    roots=list(range(1,n+1))+[-(n+i) for i in range(1,n+1)]
    lin=[(n,2)]+[(Fr(n,2),1)]*(2*k)
    return general_pf(roots,poles,Fr(math.factorial(n))**(a-2),lin)
def forms(n,a,K):
    out=[]
    for k in range(K+1):
        P=ball_times_x(n,a,k)
        fr=reduce_pi(weighted_sum(P,RE)); fi=reduce_pi(weighted_sum(P,IM))
        z,p=(fr,fi) if 'zeta(3)' in fr else (fi,fr)
        out.append((z,p))
    return out
def combine(fs,lam):
    z=defaultdict(Fr); p=defaultdict(Fr)
    for (fz,fp),l in zip(fs,lam):
        for k,v in fz.items(): z[k]+=l*v
        for k,v in fp.items(): p[k]+=l*v
    return {k:v for k,v in z.items() if v}, {k:v for k,v in p.items() if v}
for n in [8,12,16,20,24,28]:
    a=4; K=3
    fs=forms(n,a,K)
    para=['log2','beta(2)','beta(4)']
    M=sympy.Matrix([[fz.get(q,Fr(0)) for (fz,fp) in fs] for q in para])
    ns=M.nullspace()
    lam=ns[0]; den=sympy.ilcm(*[sympy.fraction(x)[1] for x in lam]); lam=[Fr(int(x*den)) for x in lam]
    g=0
    for x in lam: g=math.gcd(g,int(x))
    lam=[x/g for x in lam]
    z,p=combine(fs,lam)
    D=lcmden(z); D=D*lcmden(p)//math.gcd(D,lcmden(p))
    G=0
    for f in (z,p):
        for v in f.values(): G=math.gcd(G,(v*D).numerator)
    Lz=abs(numeric(z,1500)); Lp=abs(numeric(p,1500))
    Q=(math.log(D)-math.log(G)+float(mp.log(max(Lz,Lp))))/n
    print(f"n={n} basis z={sorted(z)} p={sorted(p)} ratio={p.get('pi^3')/z.get('zeta(3)')}  log|L|/n={float(mp.log(max(Lz,Lp)))/n:.3f}  log(D/G)/n={(math.log(D)-math.log(G))/n:.3f}  Q={Q:+.3f}")
