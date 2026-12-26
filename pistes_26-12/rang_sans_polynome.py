"""Schéma dual sans partie polynomiale (poids borné ou décroissant) : la matrice des parties rationnelles
(2h-1 moments x |A| nœuds) est-elle de rang |A| quand |A| <= 2h-1 ? Si oui, il faut |A| >= 2h nœuds, et le degré
par nœud est au plus h/|A| <= 1/2. Nœuds : répartitions variées sur Z, Z+1/4, Z+3/4, consécutives ou tirées au hasard."""
import os, sys, random
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'pistes_15-12'))
from moteur_dual import comps_pole
from sympy import Matrix, Rational as Q
from flint import fmpq_mat, fmpq
random.seed(1)
tot = ok = 0
for h in range(2, 10):
    m = 2*h - 1
    essais = []
    for nz in range(0, m+1, max(1, m//4)):
        for nq in range(0, m-nz+1, max(1, m//4)):
            nt = m - nz - nq
            essais.append([Q(j) for j in range(1, nz+1)] + [Q(4*j+1, 4) for j in range(nq)] + [Q(4*j+3, 4) for j in range(nt)])
    for _ in range(4):
        pool = [Q(j) for j in range(1, 4*h)] + [Q(4*j+1, 4) for j in range(4*h)] + [Q(4*j+3, 4) for j in range(4*h)]
        essais.append(random.sample(pool, m))
    for nodes in essais:
        M = fmpq_mat(2*h-1, m)
        for e in range(2*h-1):
            for j, a in enumerate(nodes):
                R = comps_pole(a, e)[0]
                M[e, j] = fmpq(int(R.p), int(R.q))
        r = M.rank(); tot += 1; ok += (r == m)
        if r != m: print(f"   h={h}: rang {r} < {m} pour {nodes}")
    print(f"h={h}: {len(essais)} ensembles de {m} nœuds testés", flush=True)
print(f"Rang plein (= |A| = 2h-1) dans {ok}/{tot} cas")
