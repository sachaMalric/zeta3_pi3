"""Piste 2 : twist par quart à la Zudilin/Sprang/FSZ. R(t) de Ball–Rivoal en t (pôles ET zéros entiers), évalué en t = m/4 avec poids i^m.
En variable m : pôles en 4Z, zéros seulement en 4Z (structure 'binomiale' => gains arithmétiques possibles)."""
from forms import *
from hankel import poly_det
from famille_L import phi
import mpmath as mp, math, sys
mp.mp.dps=3000
RE=[1,0,-1,0]; IM=[0,1,0,-1]
def build(n,a,r,k):
    poles={4*j:a for j in range(n+1)}
    roots=[4*q for q in range(1,r*n+1)]+[-4*n-4*q for q in range(1,r*n+1)]
    lin=[(4*n,2)]+[(2*n,1)]*(2*k)
    return general_pf(roots,poles,1,lin)
def lcm_den(dicts):
    L=1
    for d in dicts:
        for v in d.values(): L=L*v.denominator//math.gcd(L,v.denominator)
    return L
for a,r in [(4,1),(6,2),(8,3)]:
    for n in [6,10,14]:
        P=build(n,a,r,0)
        fr=reduce_pi(weighted_sum(P,RE)); fi=reduce_pi(weighted_sum(P,IM))
        z,p=(fr,fi) if 'zeta(3)' in fr else (fi,fr)
        print(f"a={a} r={r} n={n}: base Re={sorted(fr)} Im={sorted(fi)}")
        if set(z)<={'1','zeta(3)'} and set(p)<={'1','pi^3'}:
            A=[[z.get('1',Fr(0))]]; B=[[3*p.get('1',Fr(0))]]
            ph=phi(poly_det(A,B),mp.zeta(3)/mp.pi**3)
            print(f"    -> propre : Phi/n={ph[0]/n:+.3f}  (log den/n={ph[1]/n:.2f}, log|L|/n={ph[2]/n:.2f})")
