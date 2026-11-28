"""
Famille L (« à la Lai ») : F(m) = prod_{k=1}^{Z} (m-k)^3 / prod_{j=0}^{N} (m + s*j)^2   (pôles DOUBLES, zéros TRIPLES)
Fonctionnelle : E(P) = sum_{m>=1} w(m) (F P)'(m).
  * La dérivée n'a pas de résidu simple ; et le coefficient de 1/(m+p)^2 dans (FP)' est -sum Res = 0 (décroissance).
  * s = 1, w = 1   : E(P) = A - 2 S zeta(3)                      (contrôle : irrationalité de zeta(3), schéma de Lai)
  * s = 4, w = i^m : E(P) = rho - 2 S Li_3(i)  -> Re ∈ 1 + Q zeta(3), Im ∈ 1 + Q pi^3, coefficient commun S.
Pas besoin de symétrie : P = m^k (Hankel en m^{i+j}).
Contrainte : F P = O(m^-1)  <=>  3Z + deg P + 1 <= 2(N+1).
"""
from forms import *
from hankel import poly_det
from famille_D import deriv
import mpmath as mp, math, sys
mp.mp.dps = 4000
RE=[1,0,-1,0]; IM=[0,1,0,-1]
def entry(N,Z,s,k):
    poles={s*j:2 for j in range(N+1)}
    roots=list(range(1,Z+1))*3
    S=deriv(general_pf(roots,poles,1,[(0,1)]*k))
    if s==1:
        f=reduce_pi(weighted_sum(S,[1,1,1,1])); assert set(f)<={'1','zeta(3)'},f.keys(); return f,None
    fr=reduce_pi(weighted_sum(S,RE)); fi=reduce_pi(weighted_sum(S,IM))
    assert set(fr)<={'1','zeta(3)'} and set(fi)<={'1','pi^3'}, (fr.keys(),fi.keys())
    assert fi.get('pi^3',0)*(-3)==fr.get('zeta(3)',0)
    return fr,fi
def phi(P,theta):
    den=1
    for c in P: den=den*c.denominator//math.gcd(den,c.denominator)
    cont=0
    for c in P: cont=math.gcd(cont,int(c*den))
    val=sum(mp.mpf(c.numerator)/c.denominator*theta**d for d,c in enumerate(P))
    if val==0: return None,None,None
    return math.log(den)-math.log(cont)+float(mp.log(abs(val))), math.log(den)-math.log(cont), float(mp.log(abs(val)))
def run(N,Z,K,s):
    ent=[entry(N,Z,s,k) for k in range(2*K-1)]
    out={}
    z=[e[0] for e in ent]
    A=[[z[i+j].get('1',Fr(0)) for j in range(K)] for i in range(K)]
    B=[[z[i+j].get('zeta(3)',Fr(0)) for j in range(K)] for i in range(K)]
    out['zeta3']=phi(poly_det(A,B),mp.zeta(3))
    if s==4:
        p=[e[1] for e in ent]
        B2=[[3*p[i+j].get('1',Fr(0)) for j in range(K)] for i in range(K)]
        out['z3/pi3']=phi(poly_det(A,B2),mp.zeta(3)/mp.pi**3)
    return out
if __name__=="__main__":
    s=int(sys.argv[1])
    # paramétrage façon Lai : N = 6n pôles, Z = 2n zéros triples, K = 3n
    for n in [int(x) for x in sys.argv[2].split(',')]:
        for (zf,kf) in [(2,3),(1.5,3),(1,3),(2,2)]:
            N=6*n; Z=int(zf*n); Kmax=(2*(N+1)-3*Z-1)//2+1; K=min(int(kf*n),Kmax)
            r=run(N,Z,K,s)
            line=f"L s={s} n={n} N={N} Z={Z} K={K}:"
            for t,(ph,ld,lv) in r.items():
                line+=f"  {t}: Phi/n^2={ph/n**2:+.3f} (den {ld/n**2:.2f}, |P| {lv/n**2:.2f})"
            print(line,flush=True)
