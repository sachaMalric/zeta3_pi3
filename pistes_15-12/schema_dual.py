# Schéma dual de la note v0.7.1 (proposition prop:dual) : vérifications exactes.
# Usage : python schema_dual.py > logs/schema_dual.log
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from moteur_dual import systeme, noeuds, mu_num
from sympy import Matrix, symbols, Poly, lcm, gcd, Rational as Q, factor_list, degree
import mpmath as mp
X = symbols('X')

def construit(nodes, d, h):
    Mr, Mb, Mg = systeme(nodes, d, h)
    ns = Mr.nullspace()
    if len(ns) != 1:
        return None, len(ns)
    v = ns[0]; m = len(nodes)
    c = list(v[:m])
    B = [sum(Mb[e, j]*c[j] for j in range(m)) for e in range(2*h-1)]
    G = [sum(Mg[e, j]*c[j] for j in range(m)) for e in range(2*h-1)]
    return (c, list(v[m:]), B, G), 1

print("1. Comptage sans partie polynomiale : plus petit |A| (Z et Z+1/4 alternés) avec noyau non nul")
for h in range(1, 6):
    for m in range(1, 4*h+2):
        if len(systeme(noeuds((m+1)//2, m//2), -1, h)[0].nullspace()) > 0:
            print(f"   h={h}: |A|min={m}  (2h={2*h})"); break

print("2. Contrôle numérique : mu(t^e W) = B_e zeta(3) + G_e pi^3 (intégrale directe, 40 chiffres)")
mp.mp.dps = 40
for h in (1, 2, 3):
    nodes = noeuds((h+1)//2, max(h//2, 1))[:max(h, 1)] if h > 1 else noeuds(0, 1)
    (c, qs, B, G), _ = construit(nodes, 2*h-1-len(nodes), h)
    def W(t, c=c, qs=qs, nodes=nodes):
        return sum(mp.mpf(ci.p)/ci.q/(t + mp.mpf(a.p)**2/a.q**2) for ci, a in zip(c, nodes)) + \
               sum(mp.mpf(qk.p)/qk.q * t**k for k, qk in enumerate(qs))
    err = max(abs(mu_num(lambda t, e=e: t**e*W(t)) - (mp.mpf(B[e].p)/B[e].q*mp.zeta(3) + mp.mpf(G[e].p)/G[e].q*mp.pi**3)) for e in range(2*h-1))
    print(f"   h={h}, |A|={len(nodes)}: écart max = {mp.nstr(err, 3)}")

print("3. Factorisation (Cauchy-Binet) : facteurs linéaires et degré du quotient R")
def classe(nz, nq, nt):
    return [Q(j) for j in range(1, nz+1)] + [Q(4*j+1, 4) for j in range(nq)] + [Q(4*j+3, 4) for j in range(nt)]
for (h, nz, nq, nt) in [(3, 2, 1, 0), (4, 2, 2, 0), (6, 3, 3, 2), (6, 4, 4, 0), (8, 4, 4, 2), (8, 4, 3, 3)]:
    nodes = classe(nz, nq, nt); m = len(nodes)
    (c, qs, B, G), _ = construit(nodes, 2*h-1-m, h)
    fl = factor_list(Matrix(h, h, lambda i, j: G[i+j] + X*B[i+j]).det())
    lin = [(str(f), k) for f, k in fl[1] if degree(f, X) == 1]
    dR = sum(degree(f, X)*k for f, k in fl[1] if degree(f, X) > 1)
    mcl = sum(1 for n in (nz, nq, nt) if n > 0)
    print(f"   h={h}, réseaux (Z,1/4,3/4)=({nz},{nq},{nt}), |A|={m}, degQ={2*h-1-m}: linéaires {lin}, deg R={dR}, borne (m-1)(|A|-h)={(mcl-1)*(m-h)}")

print("4. Marge sans zéros (deux réseaux, nœuds consécutifs) : log|Pprim(rho)|/h^2, non certifié")
mp.mp.dps = 600
rho = mp.zeta(3)/mp.pi**3
for h in range(3, 11):
    for extra in sorted({1, h//2}):
        m = h + extra
        (c, qs, B, G), _ = construit(noeuds((m+1)//2, m//2), 2*h-1-m, h)
        P = Poly(Matrix(h, h, lambda i, j: G[i+j] + X*B[i+j]).det(), X)
        co = [Q(q) for q in P.all_coeffs()]
        den = 1
        for q in co: den = lcm(den, q.q)
        ints = [int(q*den) for q in co]; g = 0
        for z in ints: g = gcd(g, z)
        val = mp.mpf(0)
        for z in ints: val = val*rho + z//g
        print(f"   h={h}, |A|={m}: deg P={P.degree()}, log den/h^2={mp.nstr(mp.log(den)/h**2, 4)}, marge/h^2={mp.nstr(mp.log(abs(val))/h**2, 5)}", flush=True)
