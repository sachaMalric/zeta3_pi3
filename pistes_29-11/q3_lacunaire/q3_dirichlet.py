"""Proposition Q3.1 : la question 3 telle que posée a une réponse négative, pour une raison élémentaire.
Dans la classe lacunaire (s = 2, pôles {0, 2, 4}, K = 1, F = O(t^-2), sans Li_2 ni partie imaginaire parasite),
l'application F -> (q, Re(rho)/3, -Im(rho)) est de rang 3 sur Q (vérifié exactement ci-dessous), donc tout triplet
d'entiers (Q, P, P') est atteint par une F rationnelle. Par le théorème de Dirichlet (approximation simultanée),
il existe une infinité de Q avec max(||Q zeta(3)||, ||Q pi^3||) < Q^(-1/2) : Phi(F) = log max(...) est donc
arbitrairement négatif à N = 4 fixé. Ce script : (1) vérifie le rang exactement, (2) prend le meilleur Q <= 2.10^6
par recherche directe, (3) construit F et recalcule ses formes avec le moteur exact (contrôle)."""
from flint import fmpq, fmpq_mat
import mpmath as mp
from moteur import forms, phi, partial_fractions

def vec_from_pf(pf):
    """formes pour F donnée par ses coefficients {p: [c1, c2]} : on réutilise la formule du moteur"""
    from moteur import H_parts
    H = H_parts(max(pf), 3, True)
    C = fmpq(0); re = fmpq(0); im = fmpq(0); li2 = fmpq(0)
    for p, (c1, c2) in pf.items():
        e = 1 if p % 4 == 0 else -1
        for j, c in ((1, c1), (2, c2)):
            a = -j * c * e
            if j == 1: li2 += a
            else: C += a
            hr, hi = H[j + 1][p]
            re -= a * hr; im -= a * hi
    return C, re, im, li2

basis = [{0: (fmpq(0), fmpq(1)), 2: (fmpq(0), fmpq(0)), 4: (fmpq(0), fmpq(0))},
         {0: (fmpq(0), fmpq(0)), 2: (fmpq(0), fmpq(1)), 4: (fmpq(0), fmpq(0))},
         {0: (fmpq(1), fmpq(0)), 2: (fmpq(0), fmpq(0)), 4: (fmpq(-1), fmpq(0))}]
rows = []
for b in basis:
    C, re, im, li2 = vec_from_pf(b)
    assert li2 == 0 and sum(c1 for c1, _ in b.values()) == 0
    rows.append([C / 32, re / 3, -im])
M = fmpq_mat(3, 3, [x for r in rows for x in r])
print("(1) vecteurs (q, Re rho/3, -Im rho) :", [[str(x) for x in r] for r in rows], " det =", M.det())
mp.mp.dps = 40
z3, p3 = mp.zeta(3), mp.pi ** 3
best = (1e9, 0)
for Q in range(1, 2 * 10 ** 6):
    a = abs(Q * z3 - mp.nint(Q * z3)); b = abs(Q * p3 - mp.nint(Q * p3))
    m = max(a, b)
    if m < best[0]:
        best = (m, Q)
m, Q = best
P, Pp = int(mp.nint(Q * z3)), int(mp.nint(Q * p3))
print(f"(2) meilleur Q <= 2.10^6 : Q={Q}, P={P}, P'={Pp}, max = {mp.nstr(m, 6)}, Q^(-1/2) = {mp.nstr(mp.mpf(Q) ** -0.5, 6)}")
# résoudre x M = (Q, P, P')
target = fmpq_mat(1, 3, [fmpq(Q), fmpq(P), fmpq(Pp)])
x = target * M.inv()
pf = {p: (sum(x[0, i] * basis[i][p][0] for i in range(3)), sum(x[0, i] * basis[i][p][1] for i in range(3))) for p in (0, 2, 4)}
C, re, im, li2 = vec_from_pf(pf)
print("(3) F = sum c1/(t+p) + c2/(t+p)^2 avec", {p: (str(a), str(b)) for p, (a, b) in pf.items()})
print("    contrôles : coefficient de Li_2(i) =", li2, "; formes :", str(C / 32), str(re / 3), str(-im))
ln, ls, ints = phi(C, re, im, True)
print(f"    Phi(F) = {ls:.3f}  (log max attendu {float(mp.log(m)):.3f})")
