# Théorème 3.6 / Observation 3.7 : F symétrique c_{N-p,r} = sigma (-1)^r c_{p,r}; moments (t+N/2)^{2i}, i<=L; F=O(t^{-2L-2}).
import lib, flint, sys
from fractions import Fraction as Fr
def sym_basis(N,s,sigma,support):
    cols=[]; seen=set()
    for p in range(N+1):
        if not support(p): continue
        for r in range(1,s+1):
            if (p,r) in seen: continue
            q=N-p; v=[Fr(0)]*((N+1)*s)
            v[p*s+r-1]+=1; v[q*s+r-1]+=sigma*(-1)**r
            seen.add((p,r)); seen.add((q,r))
            if any(v): cols.append(v)
    return cols
def dim_sol(N,s,sigma,L,support):
    B=sym_basis(N,s,sigma,support)
    if not B: return 0
    Ps=[lib.monomial(2*i,Fr(N,2)) for i in range(L+1)]
    rows=lib.target_rows(N,s,Ps,'z3pi3')+lib.dec_rows(N,s,2*L)
    nc=(N+1)*s
    A=lib.mat(rows,nc); Bm=lib.mat(B,nc).transpose()
    AB=A*Bm
    return len(B)-AB.rank()
def _main():
  pass
if __name__=="__main__":
 Ns=[int(x) for x in sys.argv[1].split(',')]
 for s in [2,3,4,5]:
     for N in Ns:
         n=lib.counts(N); no=n[1]+n[3]; ne=n[0]+n[2]
         tau=-1 if N%4==0 else 1
         for sigma in [1,-1]:
             Lodd=None; Leven=None
             for L in range(0,2*N):
                 dall=dim_sol(N,s,sigma,L,lambda p:True)
                 dev=dim_sol(N,s,sigma,L,lambda p:p%2==0)
                 if dall>dev: Lodd=L
                 if dev>0: Leven=L
                 if dall==0: break
             print(f"s={s} N={N} sigma={sigma:+d} tau*sigma={tau*sigma:+d} n_o={no} n_e={ne}  Lmax(pole impair)={Lodd}  Lmax(poles pairs seuls)={Leven}  K_pairs={Leven//2+1 if Leven is not None else None} N/4+1={N/4+1}")
