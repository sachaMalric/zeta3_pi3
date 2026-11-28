"""
Vérification exacte des énoncés d'obstruction.
Classe C_N : F(t) = sum_{p=0}^N [a_p/(t+p)^2 + alpha_p/(t+p)],  E_F(P) = sum_{m>=1} i^m (Pi[F P])'(m).
Admissible sur Q[t]_{<=M} : pour tout P de degré <= M, coef de Li_2(i) nul et coef de Li_3(i) réel.
Théorème 1 : admissible <=> (i) G_e = sum_{p pair} (-1)^{p/2} PP_p(F) = O(t^{-M-2})
                             (ii) G_o = sum_{p impair} (-1)^{(p-1)/2} PP_p(F) = O(t^{-M-2})
                             (iii) D_o = sum_{p impair} (-1)^{(p-1)/2} a_p/(t+p) = O(t^{-M-2})
Théorème 2 : dim A_N(M) = max(0, 2 n_e - M - 1) + 2 max(0, n_o - M - 1)
Corollaire : si M >= n_o - 1, toute F admissible n'a AUCUN pôle impair (lacunarité forcée).
"""
from forms import *
from famille_D import deriv
import sympy, random, sys
def cond_rows(N,M,with_decay=False):
    # inconnues : x = (a_0..a_N, alpha_0..alpha_N)
    n=N+1; rows=[]
    def mom_row(eps, j, use_a_as_simple=False):
        r=[Fr(0)]*(2*n)
        for p in range(n):
            e=eps(p)
            if e==0: continue
            if use_a_as_simple:
                r[p]+=e*Fr(-p)**j
            else:
                r[n+p]+=e*Fr(-p)**j
                if j>=1: r[p]+=e*j*Fr(-p)**(j-1)
        return r
    ee=lambda p: (-1)**(p//2) if p%2==0 else 0
    eo=lambda p: (-1)**((p-1)//2) if p%2==1 else 0
    for j in range(M+1): rows.append(mom_row(ee,j))
    for j in range(M+1): rows.append(mom_row(eo,j))
    for j in range(M+1): rows.append(mom_row(eo,j,True))
    if with_decay:
        for j in range(M+1): rows.append(mom_row(lambda p:1,j))
    return rows
def dim_formula(N,M):
    ne=N//2+1; no=(N+1)//2
    return max(0,2*ne-M-1)+2*max(0,no-M-1)
def check_dims():
    print("N  M | dim calculée | formule Th.2 | avec décroissance F=O(t^-M-2) (attendu 2N+2-4(M+1) avant le seuil)")
    for N in [8,11,16,21]:
        for M in [0,1,2,3,5,7,9,11,15]:
            rows=cond_rows(N,M)
            d=2*(N+1)-sympy.Matrix(rows).rank()
            rd=2*(N+1)-sympy.Matrix(cond_rows(N,M,True)).rank()
            print(f"{N:2d} {M:2d} | {d:3d} | {dim_formula(N,M):3d} | {rd:3d}", "OK" if d==dim_formula(N,M) else "ÉCART")
def check_th1(N,M,trials=3):
    """F aléatoire dans A_N(M) => E_F(t^k) sans parasite pour k<=M ; F hors A_N(M) => parasite pour un k<=M"""
    rows=cond_rows(N,M); ns=sympy.Matrix(rows).nullspace()
    RE=[1,0,-1,0]; IM=[0,1,0,-1]
    def forms(x,k):
        n=N+1
        pf={p:{2:x[p],1:x[n+p]} for p in range(n)}
        # Pi[F t^k] : données polaires de F*t^k
        q={}
        for p,d in pf.items():
            a,al=d[2],d[1]; P=Fr(-p)**k; dP=k*Fr(-p)**(k-1) if k>=1 else Fr(0)
            q[p]={2:a*P,1:al*P+a*dP}
        S=deriv(q)
        return reduce_pi(weighted_sum(S,RE)), reduce_pi(weighted_sum(S,IM))
    ok=True
    for _ in range(trials):
        x=[Fr(0)]*(2*(N+1))
        for v in ns:
            c=random.randint(-5,5)
            for i in range(len(x)): x[i]+=c*Fr(int(sympy.fraction(v[i])[0]),int(sympy.fraction(v[i])[1]))
        for k in range(M+1):
            fr,fi=forms(x,k)
            keys=set(fr)|set(fi)
            if keys & {'beta(2)','pi^2','log2','pi^1'}: ok=False
            # phase réelle : zeta(3) seulement dans une partie, pi^3 dans l'autre
            if ('zeta(3)' in fr and 'zeta(3)' in fi) or ('pi^3' in fr and 'pi^3' in fi): ok=False
    # contre-exemple : vecteur aléatoire hors noyau doit produire un parasite
    x=[Fr(random.randint(-9,9)) for _ in range(2*(N+1))]
    bad=any(set(forms(x,k)[0])&{'beta(2)','pi^2','pi^3'} for k in range(M+1))
    return ok,bad
def check_collapse(N,M):
    rows=cond_rows(N,M); ns=sympy.Matrix(rows).nullspace(); n=N+1
    odd_nonzero=any(v[p]!=0 or v[n+p]!=0 for v in ns for p in range(1,n,2))
    return len(ns), odd_nonzero
if __name__=="__main__":
    check_dims()
    for N,M in [(10,2),(13,3),(16,4)]:
        print(f"Th.1 N={N} M={M}: admissibles sans parasite = {check_th1(N,M)[0]},  vecteur générique a un parasite = {check_th1(N,M)[1]}")
    for N in [12,16,20]:
        no=(N+1)//2
        for M in [no-3,no-2,no-1,no]:
            d,odd=check_collapse(N,M)
            print(f"Corollaire N={N} n_o={no} M={M}: dim={d}, pôles impairs présents={odd}")
