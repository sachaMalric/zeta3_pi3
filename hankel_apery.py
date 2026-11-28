"""Contrôle : même méthode de Hankel sur la famille d'Apéry/Ball (poids 1, pôles entiers) qui, elle, marche déjà en K=1."""
from forms import *
from hankel import poly_det
import mpmath as mp, math, sys
mp.mp.dps=3000
def entries(n,a,Z,K):
    poles={j:a for j in range(n+1)}
    roots=list(range(1,Z+1))+[-n-q for q in range(1,Z+1)]
    out=[]
    for k in range(2*K-1):
        lin=[(n,2)]+[(Fr(n,2),1)]*(2*k)
        f=reduce_pi(weighted_sum(general_pf(roots,poles,1,lin),[1,1,1,1]))
        assert set(f)<={'1','zeta(3)'}, f.keys()
        out.append(f)
    return out
z3=mp.zeta(3)
if __name__=='__main__':
 for n in [int(x) for x in sys.argv[1].split(',')]:
     for kap in [float(x) for x in sys.argv[2].split(',')]:
         K=max(1,round(kap*n)); a=4
         Z=(a*(n+1)-3-4*(K-1))//2
         Z=min(Z, 2*n)  # au plus "r=1" côté zéros... on garde le choix de Ball si possible
         Z=min(Z,n)
         ent=entries(n,a,Z,K)
         A=[[ent[i+j].get('1',Fr(0)) for j in range(K)] for i in range(K)]
         B=[[ent[i+j].get('zeta(3)',Fr(0)) for j in range(K)] for i in range(K)]
         P=poly_det(A,B)
         den=1
         for c in P: den=den*c.denominator//math.gcd(den,c.denominator)
         cont=0
         for c in P: cont=math.gcd(cont,int(c*den))
         val=sum(mp.mpf(c.numerator)/c.denominator*z3**d for d,c in enumerate(P))
         phi=math.log(den)-math.log(cont)+float(mp.log(abs(val)))
         print(f"apery n={n:2d} K={K:2d} Z={Z:3d}  Phi={phi:+9.1f}  Phi/n^2={phi/n**2:+.3f}  Phi/n={phi/n:+.3f}",flush=True)
