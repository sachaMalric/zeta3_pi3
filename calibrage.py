"""
Calibrage de l'obstruction (étape 1 du plan, 28/11/2026).

Question : les comptages des Théorèmes 1-8 interdisent-ils, à tort, des preuves qui existent ?
On recalcule EXACTEMENT dim(admissible ∩ décroissante) dans la classe C_N^s (pôles d'ordre <= s en 0..-N)
pour trois cibles, avec la même machinerie que obstruction_general.py :

  z3pi3   : sum_m i^m (FP)'(m) ; parasites Li_k(i), k != 3 (2 conditions) ; Li_3(i) à coefficient réel (1 condition).
  catalan : même somme ; cible G = Im Li_2(i) ; on garde la partie imaginaire de E_F(P) :
            Li_2(i) à coefficient réel (1 condition : Im c_2 = 0), tous les Li_k(i), k >= 3, tués (2 conditions chacun).
  zeta3   : sum_m (FP)'(m) sans torsion (poids 1, cadre d'Apéry/Ball/Lai) ; parasites zeta(k), k != 3 (1 condition chacun).
Décroissance (toutes cibles) : F = O(t^{-M-2}), c'est-à-dire sum_p [FP]_{p,1} = 0 pour deg P <= M.

Pour zeta3, la condition « zeta(2) tué » coïncide avec la décroissance (même ligne) : on ne la compte qu'une fois.
Deux contrôles supplémentaires :
  (b) caractérisation Catalan contre le moteur exact forms.py (Im E_F(P) dans Q + Q·G pour F du noyau) ;
  (c) variante « dépendant de r » de z3pi3 : sous zeta(3) = r·pi^3, il suffit que Re E_F(P) soit rationnel,
      donc la condition (B) devient Σ_{p impair} ε_p [FP]_{p,2} − 3r Σ_{p pair} ε_p [FP]_{p,2} = 0.
      (Les preuves par l'absurde, comme celle de Catalan d'OpenAI, ont le droit de faire dépendre la construction de r.)
Usage : python calibrage.py
"""
import random
from fractions import Fraction as Fr
import sympy
from obstruction_general import level_row, dec_row, monomial, rank, counts, even, odd, allp, exact_forms, predicted

def rows_for(N, s, P, target):
    R = []
    for k in range(2, s + 2):
        j = k - 1
        if target == 'z3pi3':
            R += [level_row(N, s, P, j, odd)] if k == 3 else [level_row(N, s, P, j, even), level_row(N, s, P, j, odd)]
        elif target == 'catalan':
            # c_k = -(k-1) sum_p (-i)^p [FP]_{p,k-1} ; partie réelle <- p pairs, partie imaginaire <- p impairs
            R += [level_row(N, s, P, j, odd)] if k == 2 else [level_row(N, s, P, j, even), level_row(N, s, P, j, odd)]
        elif target == 'zeta3':
            if k not in (2, 3):
                R.append(level_row(N, s, P, j, allp, use_eps=False))
    R.append(dec_row(N, s, P))
    return R

def rows_r(N, s, P, r):
    R = []
    for k in range(2, s + 2):
        j = k - 1
        e = level_row(N, s, P, j, even); o = level_row(N, s, P, j, odd)
        R += [[oo - 3 * r * ee for ee, oo in zip(e, o)]] if k == 3 else [e, o]
    R.append(dec_row(N, s, P))
    return R

def dim_r(N, s, M, r):
    rows = []
    for d in range(M + 1):
        rows += rows_r(N, s, monomial(d), r)
    return (N + 1) * s - rank(rows)

def check_catalan(N, s, M):
    R = []
    for d in range(M + 1):
        R += rows_for(N, s, monomial(d), 'catalan')
    ns = sympy.Matrix(R).nullspace()
    c = [Fr(0)] * ((N + 1) * s)
    for v in ns:
        a = random.randint(-3, 3)
        for i in range(len(c)):
            n_, d_ = sympy.fraction(v[i]); c[i] += a * Fr(int(n_), int(d_))
    return len(ns), all(not (set(exact_forms(N, s, c, monomial(d))[1]) - {'1', 'beta(2)'}) for d in range(M + 1))

def dim(N, s, M, target):
    rows = []
    for d in range(M + 1):
        rows += rows_for(N, s, monomial(d), target)
    return (N + 1) * s - rank(rows)

def conditions_per_P(s, target):
    return {'z3pi3': 2 * s, 'catalan': 2 * s, 'zeta3': s - 1}[target]

if __name__ == "__main__":
    print("dim(admissible ∩ décroissante) ; M_max = plus grand M avec dim > 0 ; K_max = M_max//2 + 1 (Hankel de taille K <=> M = 2K-2)")
    print("comparaison avec la borne naïve s(N+1) - c(M+1), c = nombre de conditions par polynôme\n")
    for s in (2, 3):
        for N in (12, 17, 24):
            for target in ('zeta3', 'z3pi3', 'catalan'):
                c = conditions_per_P(s, target)
                ds = []; Mmax = -1; naive_ok = True
                for M in range(0, 2 * s * (N + 1)):
                    d = dim(N, s, M, target)
                    ds.append(d)
                    if d > 0:
                        Mmax = M
                    nv = max(0, s * (N + 1) - c * (M + 1))
                    if d != nv:
                        naive_ok = False
                    if d == 0:
                        break
                n, no = counts(N)
                print(f"s={s} N={N:2d} {target:8s} c={c}: M_max={Mmax:3d}  K_max={Mmax//2+1:3d}  K_max/N={(Mmax//2+1)/N:.3f}"
                      f"  dim = s(N+1)-c(M+1) partout : {naive_ok}", flush=True)
            print()

    print("(b) Catalan : pour F aléatoire du noyau, Im E_F(P) ∈ Q + Q·G (contrôle par forms.py)")
    random.seed(2)
    for N, s, M in [(12, 2, 3), (13, 3, 2), (17, 2, 5)]:
        dk, ok = check_catalan(N, s, M)
        print(f"  N={N} s={s} M={M}: dim noyau={dk}  formes propres : {ok}")
    print("\n(c) z3pi3 dépendant de r : dims pour M = 0, 1, ... (comparées à la prédiction du Th. 7 pour r = 0)")
    bad = 0; tot = 0
    for s in (2, 3):
        for N in (12, 17, 24):
            for r in (Fr(0), Fr(1), Fr(1, 7), Fr(-5, 3), Fr(22, 3)):
                ds = []
                for M in range(0, N + 2):
                    d = dim_r(N, s, M, r); ds.append(d)
                    pr = predicted(N, s, M)
                    if pr is not None:
                        tot += 1; bad += (pr != d)
                    if d == 0:
                        break
                print(f"  s={s} N={N} r={str(r):5s}: {ds}", flush=True)
    print(f"  => {tot-bad}/{tot} valeurs conformes à la prédiction du Théorème 7")
