"""Q4, contrôle exact de l'étape A de la Prop. Q4.1 : avec SEULEMENT les conditions de niveau sur les pôles impairs
(sum_{p impair} eps_p [F P]_{p,j} = 0, j = 1..s, P = (t+N/2)^{2i}, i <= L) et la symétrie F(-N-t) = sigma F(t),
dans le cas « niveau 2 seul » (tau*sigma = +1), les c_{p,r} impairs d'ordre r >= 2 sont-ils nuls dès L >= n_o - 1 ?
On donne le plus petit L à partir duquel c'est vrai (calcul exact sur Q)."""
import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..'))
from fractions import Fraction as Fr
from obstruction_general import level_row, shifted_even, sym_basis, odd, counts
from sympy.polys.matrices import DomainMatrix
from sympy import QQ

def odd_high_vanish(N, s, L, sigma):
    rows = []
    for i in range(L + 1):
        P = shifted_even(N, i)
        for j in range(1, s + 1):
            rows.append(level_row(N, s, P, j, odd))
    B = sym_basis(N, s, sigma)
    R = [[sum(r[k] * b[k] for k in range(len(r)) if b[k]) for b in B] for r in rows]
    dm = DomainMatrix([[QQ(x.numerator, x.denominator) for x in r] for r in R], (len(R), len(B)), QQ)
    ns = dm.nullspace().to_Matrix()
    for k in range(ns.rows):
        v = [sum(ns[k, i] * B[i][u] for i in range(len(B))) for u in range(len(B[0]))]
        for p in range(1, N + 1, 2):
            if any(v[p * s + r - 1] != 0 for r in range(2, s + 1)):
                return False
    return True

for s in (2, 3, 4):
    for N in (14, 20, 28, 30, 36):
        tau = -1 if N % 4 == 0 else 1
        sigma = tau          # tau*sigma = +1
        n, no = counts(N)
        Lmin = next(L for L in range(0, 2 * N) if odd_high_vanish(N, s, L, sigma))
        print(f"s={s} N={N:2d} sigma={sigma:+d} n_o={no:2d}: c_(p,r>=2) impairs nuls dès L = {Lmin:2d}  (étape A : L >= n_o-1 = {no-1})", flush=True)
