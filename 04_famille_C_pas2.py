"""Pôles en m = 0,-2,...,-2n (i.e. t entiers, m=2t), zéros en m=1..Z (t demi-entiers ET entiers), poids i^m."""
from forms import *
import mpmath as mp, math, sympy, sys
mp.mp.dps=2000
RE=[1,0,-1,0]; IM=[0,1,0,-1]
def lcmden(d):
    L=1
    for v in d.values(): L=L*v.denominator//math.gcd(L,v.denominator)
    return L
def build(n,a,Z,e,k=0,step=2):
    poles={step*j:a for j in range(n+1)}
    roots=list(range(1,Z+1))+[-(step*n)-q for q in range(1,Z+1)]
    lin=([(step*n,2)] if e else [])+[(step*n//2 if step*n%2==0 else Fr(step*n,2),1)]*(2*k)
    return general_pf(roots,poles,1,lin)
def split(P):
    fr=reduce_pi(weighted_sum(P,RE)); fi=reduce_pi(weighted_sum(P,IM))
    return (fr,fi) if 'zeta(3)' in fr else (fi,fr)
def Qmeasure(z,p,n):
    D=lcmden(z); D=D*lcmden(p)//math.gcd(D,lcmden(p))
    G=0
    for f in (z,p):
        for v in f.values(): G=math.gcd(G,(v*D).numerator)
    Lz=abs(numeric(z,2000)); Lp=abs(numeric(p,2000))
    lL=float(mp.log(max(Lz,Lp)))/n
    return lL,(math.log(D)-math.log(G))/n
def run(n,a,Z,e,K):
    fs=[split(build(n,a,Z,e,k)) for k in range(K+1)]
    z0,p0=fs[0]
    if 'zeta(3)' not in z0 or 'pi^3' not in p0: return None
    para=sorted(set(k for (z,p) in fs for k in z if k not in('1','zeta(3)')))
    if para:
        M=sympy.Matrix([[z.get(q,Fr(0)) for (z,p) in fs] for q in para])
        ns=M.nullspace()
        if not ns: return None
        lam=ns[0]; den=sympy.ilcm(*[sympy.fraction(x)[1] for x in lam]); lam=[Fr(int(x*den)) for x in lam]
    else:
        lam=[Fr(1)]+[Fr(0)]*K
    z=defaultdict(Fr); p=defaultdict(Fr)
    for (fz,fp),l in zip(fs,lam):
        for kk,v in fz.items(): z[kk]+=l*v
        for kk,v in fp.items(): p[kk]+=l*v
    z={k:v for k,v in z.items() if v}; p={k:v for k,v in p.items() if v}
    lL,lD=Qmeasure(z,p,n)
    return dict(para=para,zb=sorted(z),pb=sorted(p),ratio=p['pi^3']/z['zeta(3)'],lL=lL,lD=lD,Q=lL+lD)
if __name__=="__main__":
    a=int(sys.argv[1]); e=int(sys.argv[2]); K=int(sys.argv[3])
    for n in [int(x) for x in sys.argv[4].split(',')]:
        Zmax=(a*(n+1)-2-e-4*K)//2
        for Z in sorted(set([Zmax,Zmax-2,int(0.8*Zmax)])):
            r=run(n,a,Z,e,K)
            if r: print(f"a={a} e={e} K={K} n={n} Z={Z}: killed={r['para']} z={r['zb']} p={r['pb']} ratio={r['ratio']} log|L|/n={r['lL']:.3f} log(D/G)/n={r['lD']:.3f} Q={r['Q']:+.3f}")
            else: print(f"a={a} e={e} K={K} n={n} Z={Z}: structure KO")
