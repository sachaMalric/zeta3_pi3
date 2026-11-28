"""
Famille D (« astuce de la dérivée ») : pôles en m = 0,-2,...,-2n (phases réelles), et S = T' (aucun résidu simple => pas de log2 / pi).
T(m) = (2m+2n)^e * prod_{k=1}^{Z} ((m-k)(m+2n+k))^2 / prod_{j=0}^{n} (m+2j)^3      (zéros doubles pour que T' reste petit)
Fonctionnelle de Hankel : L(P) = sum_{m>=1} i^m (T * P(x))'(m),  x = (m+n)^2.
"""
from forms import *
from hankel import poly_det
import mpmath as mp, math, sys
mp.mp.dps=3000
RE=[1,0,-1,0]; IM=[0,1,0,-1]
def deriv(pf):
    out={}
    for p,d in pf.items():
        nd={}
        for s,v in d.items():
            nd[s+1]=nd.get(s+1,Fr(0))-s*v
        out[p]=nd
    return out
def forms_k(n,Z,e,k,a=3):
    poles={2*j:a for j in range(n+1)}
    roots=(list(range(1,Z+1))+[-(2*n)-q for q in range(1,Z+1)])*2
    lin=([(2*n,2)] if e else [])+[(n,1)]*(2*k)
    S=deriv(general_pf(roots,poles,1,lin))
    fr=reduce_pi(weighted_sum(S,RE)); fi=reduce_pi(weighted_sum(S,IM))
    return fr,fi
def clean(fr,fi):
    z,p=(fr,fi) if 'zeta(3)' in fr else (fi,fr)
    return set(z)<={'1','zeta(3)'} and set(p)<={'1','pi^3'} and 'zeta(3)' in z, z, p
def pick_e(n):
    for e in (0,1):
        ok,_,_=clean(*forms_k(n,1,e,0))
        if ok: return e
    return None
def run(n,K,Z=None):
    e=pick_e(n)
    if e is None: return None
    # contrainte : T*P = O(m^-1)  ->  4Z + e + 4(K-1) <= 3(n+1) - 1
    Zmax=(3*(n+1)-1-e-4*(K-1))//4
    Z=Zmax if Z is None else min(Z,Zmax)
    if Z<0: return None
    ent=[]
    for k in range(2*K-1):
        ok,z,p=clean(*forms_k(n,Z,e,k))
        assert ok
        assert p['pi^3']*(-3)==z['zeta(3)']
        ent.append((z,p))
    res={}
    for test,theta in [('zeta3',mp.zeta(3)),('z3/pi3',mp.zeta(3)/mp.pi**3)]:
        if test=='zeta3':
            A=[[ent[i+j][0].get('1',Fr(0)) for j in range(K)] for i in range(K)]
            B=[[ent[i+j][0]['zeta(3)'] for j in range(K)] for i in range(K)]
        else:
            A=[[ent[i+j][0].get('1',Fr(0)) for j in range(K)] for i in range(K)]
            B=[[3*ent[i+j][1].get('1',Fr(0)) for j in range(K)] for i in range(K)]
        P=poly_det(A,B); den=1
        for c in P: den=den*c.denominator//math.gcd(den,c.denominator)
        cont=0
        for c in P: cont=math.gcd(cont,int(c*den))
        val=sum(mp.mpf(c.numerator)/c.denominator*theta**d for d,c in enumerate(P))
        res[test]=math.log(den)-math.log(cont)+float(mp.log(abs(val))) if val!=0 else None
    return Z,e,res
if __name__=="__main__":
    for n in [int(x) for x in sys.argv[1].split(',')]:
        for kap in [float(x) for x in sys.argv[2].split(',')]:
            K=max(1,round(kap*n)); r=run(n,K)
            if r is None: print(n,K,"KO"); continue
            Z,e,res=r
            norm=(lambda v: v/n) if K==1 else (lambda v: v/n**2)
            lab="Phi/n" if K==1 else "Phi/n^2"
            print(f"D n={n:2d} K={K:2d} Z={Z:2d} e={e}:  zeta3 {lab}={norm(res['zeta3']):+.3f}   z3/pi3 {lab}={norm(res['z3/pi3']):+.3f}",flush=True)
