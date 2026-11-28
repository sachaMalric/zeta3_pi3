"""
Construction tordue avec petitesse imposée UNE fois (indépendante de K) :
  F1 = sum_e q_e t^e prod_{k<=Z}(t-k)^3/(t)_{N+1}^2 ;  F2 = twist(F1)  (parties polaires x (-1)^q)
Conditions linéaires sur q : F2 a des zéros doubles en t = 1/2, 3/2, ..., Z2-1/2 et F2 = O(t^-D).
Alors, pour tout P de degré <= min(D, E1)-2 :
  L1(P) = sum_{m>=1} (F1 P)'(m) in Q + S(P) zeta(3),  L2(P) = sum_{k>=0} (-1)^k (F2 P)'(k+1/2) in Q + S(P)/4 pi^3
Hypothèse zeta(3) = r pi^3  =>  L1 - 4 r L2 rationnel.  Hankel : P(r) = det(A1 - 4 r A2).
Le choix dans le noyau (si dim > 1) se fait par LLL sur la taille analytique, puis on garde le vecteur réduit
de plus petite norme analytique (selection.py, sans theta*). L'ancien choix par Φ (utilise theta*) : option --oracle.
"""
from forms import *
from famille_D import deriv
from hankel import poly_det
from famille_L import phi
import mpmath as mp, math, sys, sympy
from fpylll import IntegerMatrix, LLL
from selection import candidates_by_analytic_norm
mp.mp.dps=3000
def F1e(N,Z,e): return general_pf(list(range(1,Z+1))*3,{p:2 for p in range(N+1)},1,[(0,1)]*e)
def twist(pf): return {p:{s:v*(-1)**p for s,v in d.items()} for p,d in pf.items()}
def ev(pf,t,der=0):
    t=Fr(t); tot=Fr(0)
    for p,d in pf.items():
        for s,v in d.items():
            if der==0: tot+=v/(t+p)**s
            else: tot+=-s*v/(t+p)**(s+1)
    return tot
def moments(pf,J):
    # coefficients of t^{-j-1}, j=0..J-1
    c=[Fr(0)]*J
    for p,d in pf.items():
        for s,v in d.items():
            for j in range(J):
                if s==1: c[j]+=v*Fr(-p)**j
                elif s==2: c[j]+= v*j*Fr(-p)**(j-1) if j>=1 else 0
    return c
def L1(pf): return reduce_pi(weighted_sum(deriv(pf),[1,1,1,1]))
def L2(pf): return reduce_pi(weighted_sum(to_m_variable(deriv(pf),2),[0,1,0,-1]))
def numF(pf,ts):
    out=[]
    for t in ts:
        t=mp.mpf(t)
        out.append(sum(mp.mpf(v.numerator)/v.denominator/(t+p)**s for p,d in pf.items() for s,v in d.items()))
    return out
def run(N,Z,Z2,D,d,K,verbose=False):
    E1=2*N+2-3*Z-d
    if 2*K-2 > min(E1,D)-2: return None
    base=[F1e(N,Z,e) for e in range(d+1+2*K-2)]
    tw=[twist(b) for b in base]
    rows=[]
    for h in range(Z2):
        t=Fr(2*h+1,2)
        rows.append([ev(tw[e],t,0) for e in range(d+1)])
        rows.append([ev(tw[e],t,1) for e in range(d+1)])
    mom=[moments(tw[e],D-1) for e in range(d+1)]
    for j in range(D-1): rows.append([mom[e][j] for e in range(d+1)])
    ns=sympy.Matrix(rows).nullspace() if rows else [sympy.Matrix([1 if i==e else 0 for i in range(d+1)]) for e in range(d+1)]
    if not ns: return None
    basis=[]
    for v in ns:
        den=sympy.ilcm(*[sympy.fraction(x)[1] for x in v]); basis.append([int(x*den) for x in v])
    Dn=len(basis)
    # sélection analytique : taille de F1 aux entiers m>Z et de F2 aux demi-entiers (sans theta*)
    ts1=list(range(Z+1,Z+1+6*N)); ts2=[k+0.5 for k in range(Z2,Z2+6*N)]
    V1=[numF(base[e],ts1) for e in range(d+1)]; V2=[numF(tw[e],ts2) for e in range(d+1)]
    vecs=[[sum(b[e]*V1[e][i] for e in range(d+1)) for i in range(len(ts1))]+[sum(b[e]*V2[e][i] for e in range(d+1)) for i in range(len(ts2))] for b in basis]
    if Dn>1:
        sc=max(max(abs(x) for x in v) for v in vecs); W=mp.mpf(10)**50/sc
        M=[[1 if i==j else 0 for j in range(Dn)]+[int(mp.nint(W*x)) for x in vecs[i]] for i in range(Dn)]
        A_=IntegerMatrix.from_matrix(M); LLL.reduction(A_)
        cands=candidates_by_analytic_norm(A_,Dn)
    else: cands=[[1]]
    best=None
    for c in cands:
        q=[Fr(sum(c[t]*basis[t][e] for t in range(Dn))) for e in range(d+1)]
        if all(x==0 for x in q): continue
        ent=[]
        for k in range(2*K-1):
            pf=defaultdict(lambda: defaultdict(Fr))
            for e in range(d+1):
                if q[e]==0: continue
                for p,dd in base[e+k].items():
                    for s,v in dd.items(): pf[p][s]+=q[e]*v
            pf={p:dict(dd) for p,dd in pf.items()}
            a=L1(pf); b=L2(twist(pf))
            assert set(a)<={'1','zeta(3)'} and set(b)<={'1','pi^3'}, (a.keys(),b.keys())
            assert b.get('pi^3',0)*4==a.get('zeta(3)',0)
            ent.append((a,b))
        A=[[ent[i+j][0].get('1',Fr(0)) for j in range(K)] for i in range(K)]
        B=[[-4*ent[i+j][1].get('1',Fr(0)) for j in range(K)] for i in range(K)]
        r=phi(poly_det(A,B),mp.zeta(3)/mp.pi**3)
        L1v=abs(numeric(ent[0][0],3000)); L2v=abs(numeric(ent[0][1],3000))
        if r[0] is None: continue
        if not ORACLE: return (r,float(mp.log(L1v)),float(mp.log(L2v)),Dn)   # premier candidat valide (sans θ*)
        if best is None or r[0]<best[0][0]: best=(r,float(mp.log(L1v)),float(mp.log(L2v)),Dn)   # oracle : biaisé
    return best
ORACLE=False
if __name__=="__main__":
    if "--oracle" in sys.argv: ORACLE=True; sys.argv.remove("--oracle")
    for spec in sys.argv[1:]:
        N,Z,Z2,D,d,K=[int(x) for x in spec.split(':')]
        r=run(N,Z,Z2,D,d,K)
        if r is None: print(spec,"KO (budget ou noyau vide)"); continue
        (ph,ld,lv),l1,l2,Dn=r
        nm=f"Phi/N={ph/N:+.3f}" if K==1 else f"Phi/N^2={ph/N**2:+.4f}"
        print(f"tw N={N} Z={Z} Z2={Z2} D={D} d={d} K={K} (dim {Dn}): log|L1|={l1:.1f} log|L2|={l2:.1f}  Phi={ph:+.1f} [den {ld:.1f}, log|P| {lv:.1f}]  {nm}",flush=True)
