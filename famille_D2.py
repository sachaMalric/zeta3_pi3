"""Variantes de la famille D : ordre a des pôles de T (sur 2Z), multiplicité mu des zéros symétriques, S = T'."""
from forms import *
from hankel import poly_det
from famille_D import deriv
from famille_L import phi
import mpmath as mp, math, sys
mp.mp.dps=4000
RE=[1,0,-1,0]; IM=[0,1,0,-1]
def forms_k(n,Z,e,k,a,mu):
    poles={2*j:a for j in range(n+1)}
    roots=(list(range(1,Z+1))+[-(2*n)-q for q in range(1,Z+1)])*mu
    lin=([(2*n,2)] if e else [])+[(n,1)]*(2*k)
    S=deriv(general_pf(roots,poles,1,lin))
    return reduce_pi(weighted_sum(S,RE)), reduce_pi(weighted_sum(S,IM))
def clean(fr,fi):
    z,p=(fr,fi) if 'zeta(3)' in fr else (fi,fr)
    return (set(z)<={'1','zeta(3)'} and set(p)<={'1','pi^3'} and 'zeta(3)' in z), z, p
def run(n,K,a,mu):
    e=None
    for ee in (0,1):
        if clean(*forms_k(n,1,ee,0,a,mu))[0]: e=ee; break
    if e is None: return None
    Zmax=(a*(n+1)-1-e-4*(K-1))//(2*mu)
    if Zmax<0: return None
    ent=[clean(*forms_k(n,Zmax,e,k,a,mu))[1:] for k in range(2*K-1)]
    A=[[ent[i+j][0].get('1',Fr(0)) for j in range(K)] for i in range(K)]
    B=[[3*ent[i+j][1].get('1',Fr(0)) for j in range(K)] for i in range(K)]
    return Zmax,e,phi(poly_det(A,B),mp.zeta(3)/mp.pi**3)
for a,mu in [(2,2),(3,2),(4,2),(5,2),(5,3),(4,3)]:
    for n in [12,20]:
        best=None
        for kap in [0.1,0.2,0.3,0.4,0.5]:
            K=max(2,round(kap*n)); r=run(n,K,a,mu)
            if r is None or r[2][0] is None: continue
            v=r[2][0]/n**2
            if best is None or v<best[0]: best=(v,K,r[0])
        print(f"D(a={a},mu={mu}) n={n}: meilleur Phi/n^2={best[0]:+.3f} (K={best[1]}, Z={best[2]})" if best else f"D(a={a},mu={mu}) n={n}: structure KO",flush=True)
