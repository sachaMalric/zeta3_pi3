"""
Piste 1, construction « tordue » :
  F1(t) = prod_{k=1}^{Z} (t-k)^3 / (t)_{N+1}^2        (Lai : petite aux entiers, pôles doubles 0..-N, échelle N)
  F2    = somme_q (-1)^q [partie polaire de F1 en -q]  (« twist » des parties polaires)
  L1(P) = sum_{m>=1} (Pi[F1 P])'(m)                    -> Q + S(P) zeta(3)       (S(P) = -2 sum a_q P(-q))
  L2(P) = sum_{k>=0} (-1)^k (Pi[F2 P])'(k+1/2)         -> Q + c S(P) pi^3  ??    (G tué car sum Res(F1 P)=0)
Pi[.] = projection sur les parties polaires. Tout est exact via forms.py (variable m = 2t pour L2).
"""
from forms import *
from famille_D import deriv
import mpmath as mp, math, sys
mp.mp.dps=200
def F1_pf(N,Z,k):
    return general_pf(list(range(1,Z+1))*3,{p:2 for p in range(N+1)},1,[(0,1)]*k)
def twist(pf):
    return {p:{s:v*(-1)**p for s,v in d.items()} for p,d in pf.items()}
def L1(pf):
    return reduce_pi(weighted_sum(deriv(pf),[1,1,1,1]))
def L2(pf):
    return reduce_pi(weighted_sum(to_m_variable(deriv(twist(pf)),2),[0,1,0,-1]))
def val_pf(pf,t):
    t=mp.mpf(t)
    return sum(mp.mpf(v.numerator)/v.denominator/(t+p)**s for p,d in pf.items() for s,v in d.items())
if __name__=="__main__":
    N,Z=int(sys.argv[1]),int(sys.argv[2])
    for k in range(4):
        pf=F1_pf(N,Z,k)
        a=L1(pf); b=L2(pf)
        print(f"k={k}: L1 basis={sorted(a)}  L2 basis={sorted(b)}  ratio pi3/zeta3 = {b.get('pi^3',0)/a['zeta(3)'] if 'zeta(3)' in a else None}")
        print(f"      |L1|={mp.nstr(abs(numeric(a,200)),5)}  |L2|={mp.nstr(abs(numeric(b,200)),5)}  |coef zeta3|={mp.nstr(abs(mp.mpf(a['zeta(3)'].numerator)/a['zeta(3)'].denominator),5)}")
    pf=F1_pf(N,Z,0); tw=twist(pf)
    print("valeurs F1(m) (m=1..):",[mp.nstr(val_pf(pf,m),3) for m in [1,Z,Z+1,2*Z,N,2*N]])
    print("valeurs F2(k+1/2):    ",[mp.nstr(val_pf(tw,k+0.5),3) for k in [0,Z,Z+1,2*Z,N,2*N]])
