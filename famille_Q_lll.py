"""ATTENTION (28/11) : script conservé pour mémoire. Il choisit la combinaison avec la valeur numérique de θ*,
ce qui produit un ARTEFACT (approximation diophantienne de θ* lui-même). Ses résultats ne sont pas valides.
Voir famille_Q2.py pour la version honnête.

Piste 1, raffinement : on prend d > minimal (noyau de dimension > 1) et on choisit, par LLL,
la combinaison entière du noyau qui rend la forme (Re + 3r* Im) la plus petite à hauteur donnée."""
from famille_Q import *
from sympy.polys.matrices import DomainMatrix
from sympy import ZZ
def run_lll(N,Z,K,extra):
    d=3*(2*K-1)+extra
    if 3*Z+d+2*K-2 > 2*N+1: return None
    J=d+2*K-1
    BF=[base_forms(N,Z,j) for j in range(J)]
    rows=[[BF[e+k][0].get(key,Fr(0)) for e in range(d+1)] for k in range(2*K-1) for key in PARA]
    ns=sympy.Matrix(rows).nullspace()
    basis=[]
    for v in ns:
        den=sympy.ilcm(*[sympy.fraction(x)[1] for x in v]); basis.append([int(x*den) for x in v])
    # valeur numérique de la "forme hypothèse" pour chaque vecteur de base (k=0)
    rstar=mp.zeta(3)/mp.pi**3
    def formval(q,k=0):
        zr=sum((q[e]*(numeric(BF[e+k][0],4000))) for e in range(d+1))
        zi=sum((q[e]*(numeric(BF[e+k][1],4000))) for e in range(d+1))
        return zr+3*rstar*zi
    vals=[formval(b) for b in basis]
    D=len(basis); W=mp.mpf(10)**80
    M=[[ (1 if i==j else 0) for j in range(D)]+[int(mp.nint(W*vals[i]))] for i in range(D)]
    # échelle par colonne pour équilibrer : on réduit la combinaison des vecteurs (coeffs) + valeur
    from fpylll import IntegerMatrix, LLL
    A_=IntegerMatrix.from_matrix(M); LLL.reduction(A_)
    best=None
    for row in [[A_[i,j] for j in range(D+1)] for i in range(D)]:
        c=row[:D]
        if all(x==0 for x in c): continue
        q=[Fr(sum(c[i]*basis[i][e] for i in range(D))) for e in range(d+1)]
        if all(x==0 for x in q): continue
        res=evaluate(q,BF,K,d)
        if res and res[0] is not None and (best is None or res[0]<best[0]): best=res
    return best,D
def evaluate(q,BF,K,d):
    ent=[]
    for k in range(2*K-1):
        zr=defaultdict(Fr); zi=defaultdict(Fr)
        for e in range(d+1):
            for kk,v in BF[e+k][0].items(): zr[kk]+=q[e]*v
            for kk,v in BF[e+k][1].items(): zi[kk]+=q[e]*v
        zr={a:b for a,b in zr.items() if b}; zi={a:b for a,b in zi.items() if b}
        if not(set(zr)<={'1','zeta(3)'} and set(zi)<={'1','pi^3'}): return None
        ent.append((zr,zi))
    A=[[ent[i+j][0].get('1',Fr(0)) for j in range(K)] for i in range(K)]
    B=[[3*ent[i+j][1].get('1',Fr(0)) for j in range(K)] for i in range(K)]
    return phi(poly_det(A,B),mp.zeta(3)/mp.pi**3)
if __name__=="__main__":
    for N,K in [(20,1),(30,1),(30,2),(40,2)]:
        for Z in [0,3,6]:
            for extra in [6,12]:
                r=run_lll(N,Z,K,extra)
                if not r or r[0] is None: continue
                (ph,ld,lv),D=r
                lab=f"Phi/N={ph/N:+.3f}" if K==1 else f"Phi/N^2={ph/N**2:+.3f}"
                print(f"Q+LLL N={N} K={K} Z={Z} extra={extra} (dim {D}): Phi={ph:+.1f} den={ld:.1f} log|P|={lv:.1f}  {lab}",flush=True)
