"""
Rotation de contour : G(t) = ∫_0^1 x^{t-1}(-A(x) log x + B(x)) dx  (A = sum a_p x^p, B = sum alpha_p x^p : données polaires).
Twist (-1)^p  <=>  x -> -x ; la partie « parasite » (coefficient de Li_2(i) pour TOUT moment symétrique) est
   W(t) = sum_{p impair} (-1)^{(p-1)/2} PP_p(F)(t)  <=>  intégrande  Im[-A(ix) log x + B(ix)]  sur le rayon tourné.
Condition « pour tout P de degré <= M »  <=>  W = O(t^{-M-2})  <=>  Padé de log en x=1 pour les parties impaires (une seule fois !).
Construction : F symétrique (t -> -N-t), pôles doubles 0..-N, zéros triples en 1..Z, F = O(t^-D), W = O(t^-Mw).
Fonctionnelle : E(P) = sum_{m>=1} i^m (F P)'(m), P = x^j, x = (t+N/2)^2. Dérivée => pas de Li_1 ; symétrie => phase réelle.
Correction du 28/11 (soir) : choix dans le noyau par norme analytique seule (selection.py) ; ancien choix par Φ (utilise θ*) avec --oracle.
"""
from forms import *
from famille_D import deriv
from hankel import poly_det
from famille_L import phi
import mpmath as mp, math, sys, sympy
from fpylll import IntegerMatrix, LLL
from selection import candidates_by_analytic_norm
mp.mp.dps=3000
RE=[1,0,-1,0]; IM=[0,1,0,-1]
def unknown_basis(N,sigma):
    """base des données polaires symétriques : liste de dicts p->{1:alpha,2:a}"""
    B=[]
    for p in range(N//2+1):
        for s in (1,2):
            d={}
            sgn = sigma if s==2 else -sigma
            if p==N-p:
                if sgn!=1: continue
                d[p]={s:Fr(1)}
            else:
                d[p]={s:Fr(1)}; d[N-p]={s:Fr(sgn)}
            B.append(d)
    return B
def evF(pf,m,r):
    tot=Fr(0)
    for p,d in pf.items():
        for s,v in d.items():
            # d^r/dm^r (m+p)^{-s} = (-1)^r (s)_r (m+p)^{-s-r}
            c=Fr((-1)**r); 
            for i in range(r): c*= (s+i)
            tot+=v*c/Fr(m+p)**(s+r)
    return tot
def moments(pf,J):
    c=[Fr(0)]*J
    for p,d in pf.items():
        for s,v in d.items():
            for j in range(J):
                if s==1: c[j]+=v*Fr(-p)**j
                elif s==2 and j>=1: c[j]+=v*j*Fr(-p)**(j-1)
    return c
def Wpart(pf):
    return {p:{s:v*(-1)**((p-1)//2) for s,v in d.items()} for p,d in pf.items() if p%2==1}
def times_poly(pf,coeffs_shift):
    """pole data of F*P where P(t)=Q(t+N/2) given as poly in u=t+c : (c, coeffs of u^k)"""
    c,co=coeffs_shift
    out={}
    for p,d in pf.items():
        a=d.get(2,Fr(0)); al=d.get(1,Fr(0))
        u0=Fr(-p)+c
        Pv=sum(co[k]*u0**k for k in range(len(co)))
        dP=sum(k*co[k]*u0**(k-1) for k in range(1,len(co)))
        out[p]={2:a*Pv,1:al*Pv+a*dP}
    return out
def build(N,Z,D,Mw,sigma):
    basis=unknown_basis(N,sigma)
    rows=[]
    for m in range(1,Z+1):
        for r in range(3): rows.append([evF(b,m,r) for b in basis])
    mo=[moments(b,D-1) for b in basis]
    for j in range(D-1): rows.append([mo[i][j] for i in range(len(basis))])
    mw=[moments(Wpart(b),Mw-1) for b in basis]
    for j in range(Mw-1): rows.append([mw[i][j] for i in range(len(basis))])
    M=sympy.Matrix(rows)
    # éliminer lignes nulles
    ns=M.nullspace()
    return basis,ns
def combine(basis,vec):
    pf={}
    for b,c in zip(basis,vec):
        if c==0: continue
        for p,d in b.items():
            pf.setdefault(p,{})
            for s,v in d.items(): pf[p][s]=pf[p].get(s,Fr(0))+c*v
    return pf
def forms_for(pf,N,j):
    c=Fr(N,2); co=[Fr(0)]*(2*j+1); co[2*j]=Fr(1)
    q=times_poly(pf,(c,co))
    S=deriv(q)
    return reduce_pi(weighted_sum(S,RE)), reduce_pi(weighted_sum(S,IM))
def evaluate(pf,N,K):
    ent=[]
    for j in range(2*K-1):
        fr,fi=forms_for(pf,N,j)
        z,p=(fr,fi) if 'zeta(3)' in fr else (fi,fr)
        if not(set(z)<={'1','zeta(3)'} and set(p)<={'1','pi^3'} and 'zeta(3)' in z): return None,(sorted(fr),sorted(fi))
        if p.get('pi^3',0)*(-3)!=z['zeta(3)']: return None,('ratio',p.get('pi^3'),z['zeta(3)'])
        ent.append((z,p))
    A=[[ent[i+j][0].get('1',Fr(0)) for j in range(K)] for i in range(K)]
    B=[[3*ent[i+j][1].get('1',Fr(0)) for j in range(K)] for i in range(K)]
    r=phi(poly_det(A,B),mp.zeta(3)/mp.pi**3)
    return r,float(mp.log(abs(numeric(ent[0][0],3000))))
def numF(pf,ts):
    return [sum(mp.mpf(v.numerator)/v.denominator/(mp.mpf(t)+p)**s for p,d in pf.items() for s,v in d.items()) for t in ts]
def run(N,Z,D,Mw,K,sigma):
    basis,ns=build(N,Z,D,Mw,sigma)
    if not ns: return 'noyau vide'
    vecs=[]
    for v in ns:
        den=sympy.ilcm(*[sympy.fraction(x)[1] for x in v]); vecs.append([int(x*den) for x in v])
    Dn=len(vecs)
    cands=[vecs[0]]
    if Dn>1:
        ts=list(range(Z+1,Z+1+4*N))
        num=[numF(combine(basis,[Fr(x) for x in v]),ts) for v in vecs]
        sc=max(max(abs(x) for x in r) for r in num); W=mp.mpf(10)**50/sc
        M=[[1 if i==j else 0 for j in range(Dn)]+[int(mp.nint(W*x)) for x in num[i]] for i in range(Dn)]
        A_=IntegerMatrix.from_matrix(M); LLL.reduction(A_)
        cands=[[sum(c[t]*vecs[t][e] for t in range(Dn)) for e in range(len(basis))] for c in candidates_by_analytic_norm(A_,Dn)]
    best=None; info=None
    for v in cands:
        if all(x==0 for x in v): continue
        pf=combine(basis,[Fr(x) for x in v])
        r,l=evaluate(pf,N,K)
        if r is None: info=l; continue
        if r[0] is None: continue
        if not ORACLE: return (r,l,Dn)     # premier candidat valide par norme analytique (sans θ*)
        if best is None or r[0]<best[0][0]: best=(r,l,Dn)   # mode oracle : biaisé, comparaison seulement
    return best if best else ('structure',info)
ORACLE=False
if __name__=="__main__":
    if "--oracle" in sys.argv: ORACLE=True; sys.argv.remove("--oracle")
    for spec in sys.argv[1:]:
        N,Z,D,Mw,K,sigma=[int(x) for x in spec.split(':')]
        r=run(N,Z,D,Mw,K,sigma)
        if not isinstance(r,tuple) or isinstance(r[0],str): print(spec,'->',r); continue
        (ph,ld,lv),l,Dn=r
        nm=f"Phi/N={ph/N:+.3f}" if K==1 else f"Phi/N^2={ph/N**2:+.4f}"
        print(f"W N={N} Z={Z} D={D} Mw={Mw} K={K} s={sigma} (dim {Dn}): log|E0|/N={l/N:+.2f} den/N={ld/N:.2f}  {nm}",flush=True)
