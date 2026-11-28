"""
Piste 1 (généralisée) : pôles doubles sur TOUS les entiers 0..-N (échelle arithmétique N, comme Lai),
poids i^m, et un polynôme correcteur Q choisi pour tuer EXACTEMENT, pour chaque moment m^k de Hankel,
  - le coefficient de Li_2(i) (complexe : 2 conditions réelles)
  - la partie imaginaire du coefficient de Li_3(i) (1 condition : phase réelle => coefficient commun zeta(3)/pi^3)
F_e(m) = m^e prod_{k<=Z}(m-k)^3 / prod_{p<=N}(m+p)^2 ;  F = sum_e q_e F_e ; E(P) = sum i^m (F P)'(m).
Comme F_e m^k = F_{e+k}, les conditions forment un système de type Hankel/récurrence sur q.
"""
from forms import *
from hankel import poly_det
from famille_D import deriv
from famille_L import phi
import mpmath as mp, math, sys, sympy
mp.mp.dps=4000
RE=[1,0,-1,0]; IM=[0,1,0,-1]
def base_forms(N,Z,j):
    poles={p:2 for p in range(N+1)}
    S=deriv(general_pf(list(range(1,Z+1))*3,poles,1,[(0,1)]*j))
    return reduce_pi(weighted_sum(S,RE)), reduce_pi(weighted_sum(S,IM))
PARA=['pi^2','beta(2)','pi^3']   # dans la partie réelle : Re c2, Im c2, Im c3
def run(N,Z,K,d=None):
    if d is None: d=3*(2*K-1)
    assert 3*Z+d+2*K-2 <= 2*N+1, "budget de degré"
    J=d+2*K-1
    BF=[base_forms(N,Z,j) for j in range(J)]
    rows=[]
    for k in range(2*K-1):
        for key in PARA:
            rows.append([BF[e+k][0].get(key,Fr(0)) for e in range(d+1)])
    M=sympy.Matrix(rows)
    ns=M.nullspace()
    if not ns: return None
    q=ns[0]; den=sympy.ilcm(*[sympy.fraction(x)[1] for x in q]); q=[Fr(int(x*den)) for x in q]
    g=0
    for x in q: g=math.gcd(g,int(x))
    q=[x/g for x in q]
    ent=[]
    for k in range(2*K-1):
        zr=defaultdict(Fr); zi=defaultdict(Fr)
        for e in range(d+1):
            for kk,v in BF[e+k][0].items(): zr[kk]+=q[e]*v
            for kk,v in BF[e+k][1].items(): zi[kk]+=q[e]*v
        zr={a:b for a,b in zr.items() if b}; zi={a:b for a,b in zi.items() if b}
        assert set(zr)<={'1','zeta(3)'} and set(zi)<={'1','pi^3'}, (zr.keys(),zi.keys())
        assert zi.get('pi^3',0)*(-3)==zr.get('zeta(3)',0)
        ent.append((zr,zi))
    A=[[ent[i+j][0].get('1',Fr(0)) for j in range(K)] for i in range(K)]
    B=[[3*ent[i+j][1].get('1',Fr(0)) for j in range(K)] for i in range(K)]
    hq=max(math.log(abs(int(x))) for x in q if x)
    return phi(poly_det(A,B),mp.zeta(3)/mp.pi**3), hq, len(ns)
if __name__=="__main__":
    for N in [int(x) for x in sys.argv[1].split(',')]:
        for K in [int(x) for x in sys.argv[2].split(',')]:
            d=3*(2*K-1)
            Zmax=(2*N+1-d-2*K+2)//3
            for Z in sorted(set([Zmax,Zmax//2,0])):
                if Z<0: continue
                r=run(N,Z,K,d)
                if r is None: print(f"Q N={N} K={K} Z={Z}: pas de solution"); continue
                (ph,ld,lv),hq,dim=r
                print(f"Q N={N:2d} K={K} Z={Z:2d} d={d}: dim noyau={dim}  log h(q)={hq:7.1f}  Phi={ph:+9.1f}  (den {ld:.1f}, log|P| {lv:.1f})  Phi/N^2={ph/N**2:+.3f}",flush=True)
