"""
Piste 1, version honnête : le choix dans le noyau ne dépend PAS de θ* = zeta(3)/pi^3.
F = sum_e q_e m^e prod_{k<=Z}(m-k)^mu / prod_{p<=N}(m+p)^2, conditions exactes (Li_2(i) et Im Li_3(i) tués pour chaque moment),
puis q = combinaison entière d'une base du noyau minimisant  sum_k sum_m ((F m^k)'(m))^2  (Gram analytique) par LLL.
Correction du 28/11 (soir) : parmi les vecteurs réduits, on garde celui de plus petite norme analytique
(selection.py). L'ancien choix « plus petit Φ » utilisait θ* ; il reste disponible avec --oracle, pour comparaison.
"""
from forms import *
from hankel import poly_det
from famille_D import deriv
from famille_L import phi
from famille_Q_lll import evaluate
import mpmath as mp, math, sys, sympy
from fpylll import IntegerMatrix, LLL
from selection import candidates_by_analytic_norm
mp.mp.dps=4000
RE=[1,0,-1,0]; IM=[0,1,0,-1]
PARA=['pi^2','beta(2)','pi^3']
def base_forms(N,Z,j,mu):
    poles={p:2 for p in range(N+1)}
    S=deriv(general_pf(list(range(1,Z+1))*mu,poles,1,[(0,1)]*j))
    return reduce_pi(weighted_sum(S,RE)), reduce_pi(weighted_sum(S,IM))
def Fprime_vals(N,Z,mu,j,ms):
    out=[]
    for m in ms:
        m=mp.mpf(m)
        F=m**j
        for k in range(1,Z+1): F*=(m-k)**mu
        for p in range(N+1): F/=(m+p)**2
        ld=j/m+sum(mu/(m-k) for k in range(1,Z+1))-sum(2/(m+p) for p in range(N+1))
        out.append(F*ld)
    return out
def run(N,Z,K,extra,mu):
    d=3*(2*K-1)+extra
    if mu*Z+d+2*K-2 > 2*N+1: return None
    J=d+2*K-1
    BF=[base_forms(N,Z,j,mu) for j in range(J)]
    rows=[[BF[e+k][0].get(key,Fr(0)) for e in range(d+1)] for k in range(2*K-1) for key in PARA]
    ns=sympy.Matrix(rows).nullspace()
    basis=[]
    for v in ns:
        den=sympy.ilcm(*[sympy.fraction(x)[1] for x in v]); basis.append([int(x*den) for x in v])
    D=len(basis)
    ms=list(range(Z+1,8*N+Z+2))
    FV=[Fprime_vals(N,Z,mu,j,ms) for j in range(J)]          # (F_j)'(m)
    # vecteur analytique de chaque base : concat_k ((F m^k)'(m))_m  = sum_e q_e FV[e+k]
    vecs=[]
    for b in basis:
        v=[]
        for k in range(2*K-1):
            for t in range(len(ms)):
                v.append(sum(b[e]*FV[e+k][t] for e in range(d+1)))
        vecs.append(v)
    # LLL sur les vecteurs analytiques (à grande échelle) : réduit sum (F')^2, sans θ*
    scale=max(max(abs(x) for x in v) for v in vecs)
    W=mp.mpf(10)**60/scale
    M=[[ (1 if i==j else 0) for j in range(D)]+[int(mp.nint(W*x)) for x in vecs[i]] for i in range(D)]
    A_=IntegerMatrix.from_matrix(M); LLL.reduction(A_)
    best=None
    for c in candidates_by_analytic_norm(A_,D):
        q=[Fr(sum(c[t]*basis[t][e] for t in range(D))) for e in range(d+1)]
        r=evaluate(q,BF,K,d)
        if not r or r[0] is None: continue
        if not ORACLE: return r,D          # premier candidat valide par norme analytique (sans θ*)
        if best is None or r[0]<best[0]: best=r   # mode oracle : biaisé, comparaison seulement
    return best,D
ORACLE=False
if __name__=="__main__":
    if "--oracle" in sys.argv: ORACLE=True; sys.argv.remove("--oracle")
    mu=int(sys.argv[1])
    for spec in sys.argv[2:]:
        N,K,Z,extra=[int(x) for x in spec.split(':')]
        r=run(N,Z,K,extra,mu)
        if not r or not r[0]: print(spec,"KO"); continue
        (ph,ld,lv),D=r
        lab=f"Phi/N={ph/N:+.3f}" if K==1 else f"Phi/N^2={ph/N**2:+.3f}"
        print(f"Q2 mu={mu} N={N} K={K} Z={Z} extra={extra} (dim {D}): Phi={ph:+.1f} den={ld:.1f} log|P|={lv:.1f}  {lab}",flush=True)
