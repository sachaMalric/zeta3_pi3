"""Construction tordue, sans aucune condition : F1 a des zéros triples aux entiers 1..Z ET aux demi-entiers 1/2..Zh-1/2.
L1(P)=sum (F1 P)'(m), L2(P)=sum (-1)^k (Pi[twist(F1 P)])'(k+1/2)  -> structure exacte pour tout P (rapport 1/4)."""
from forms import *
from famille_D import deriv
from hankel import poly_det
from famille_L import phi
from twist_pp import twist, L1, L2
import mpmath as mp, math, sys
mp.mp.dps=3000
def run(N,Z,Zh,K):
    roots=list(range(1,Z+1))*3+[Fr(2*h+1,2) for h in range(Zh)]*3
    if 3*Z+3*Zh+2*K-2 > 2*N: return None
    ent=[]
    for k in range(2*K-1):
        pf=general_pf(roots,{p:2 for p in range(N+1)},1,[(0,1)]*k)
        a=L1(pf); b=L2(pf)
        assert set(a)<={'1','zeta(3)'} and set(b)<={'1','pi^3'} and b['pi^3']*4==a['zeta(3)']
        ent.append((a,b))
    A=[[ent[i+j][0].get('1',Fr(0)) for j in range(K)] for i in range(K)]
    B=[[-4*ent[i+j][1].get('1',Fr(0)) for j in range(K)] for i in range(K)]
    r=phi(poly_det(A,B),mp.zeta(3)/mp.pi**3)
    return r, float(mp.log(abs(numeric(ent[0][0],3000)))), float(mp.log(abs(numeric(ent[0][1],3000))))
for N in [int(x) for x in sys.argv[1].split(',')]:
    for (zf,hf,K) in [(1/3,0,1),(1/6,1/6,1),(0.1,0.2,1),(0,1/3,1),(1/6,1/6,3),(0.1,0.1,4)]:
        Z=int(zf*N); Zh=int(hf*N)
        r=run(N,Z,Zh,K)
        if not r: print(N,Z,Zh,K,"budget"); continue
        (ph,ld,lv),l1,l2=r
        nm=f"Phi/N={ph/N:+.3f}" if K==1 else f"Phi/N^2={ph/N**2:+.4f}"
        print(f"tw3 N={N} Z={Z} Zh={Zh} K={K}: log|L1|/N={l1/N:+.2f} log|L2|/N={l2/N:+.2f}  den/N={ld/N:.2f}  {nm}",flush=True)
