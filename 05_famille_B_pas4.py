"""Bilan exposants pour la construction lacunaire : sum_{m>=1} i^m S(m), poles en m=0,-4,...,-4n."""
from forms import *
import mpmath as mp, math, sys
mp.mp.dps=1500
RE=[1,0,-1,0]; IM=[0,1,0,-1]
def lcmden(d):
    L=1
    for v in d.values(): L=L*v.denominator//math.gcd(L,v.denominator)
    return L
def build(n,a,Z,e,step=4,mirror=None):
    poles={step*j:a for j in range(n+1)}
    roots=list(range(1,Z+1))+[-(step*n)-k for k in range(1,Z+1)]
    lin=[(step*n,2)] if e else []
    return general_pf(roots,poles,1,lin)
def analyse(n,a,Z,e):
    P=build(n,a,Z,e)
    fr=reduce_pi(weighted_sum(P,RE)); fi=reduce_pi(weighted_sum(P,IM))
    if 'zeta(3)' not in fr: return None
    Lr=abs(numeric(fr,1500)); Li=abs(numeric(fi,1500))
    D=lcmden(fr); D=D*lcmden(fi)//math.gcd(D,lcmden(fi))
    B=fr['zeta(3)']; Bp=fi['pi^3']
    G=0
    for f in (fr,fi):
        for v in f.values(): G=math.gcd(G,(v*D).numerator)
    Q=(math.log(D)-math.log(G)+float(mp.log(max(Lr,Li))))/n
    return dict(ratio=Bp/B, logL=float(mp.log(max(Lr,Li)))/n, logD=math.log(D)/n, logB=float(mp.log(abs(mp.mpf(B.numerator)/B.denominator)))/n, Q=Q)
if __name__=="__main__":
    a=int(sys.argv[1]); e=int(sys.argv[2])
    for n in [int(x) for x in sys.argv[3].split(',')]:
        Zmax=(a*(n+1)-2-e)//2
        for Z in sorted(set([Zmax, int(0.75*Zmax), Zmax//2])):
            r=analyse(n,a,Z,e)
            if r: print(f"a={a} e={e} n={n} Z={Z}: ratio={r['ratio']}  log|L|/n={r['logL']:.3f}  logD/n={r['logD']:.3f}  log|coef|/n={r['logB']:.3f}  Q={r['Q']:+.3f}")
