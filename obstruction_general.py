"""
Obstruction générale (28/11/2026, soir) : vérification exacte des Théorèmes 7 et 8 de obstruction.md.

Classe C_N^s : F(t) = sum_{p=0}^{N} sum_{r=1}^{s} c_{p,r} / (t+p)^r   (pôles d'ordre <= s en 0..-N).
Fonctionnelle : E_F(P) = sum_{m>=1} i^m (Pi[F P])'(m).
Notation : [FP]_{p,j} = sum_{r>=j} c_{p,r} P^{(r-j)}(-p)/(r-j)!  (coefficient de (t+p)^-j dans FP).
Le coefficient de Li_k(i) (k = 2..s+1) dans E_F(P) vaut  -(k-1) * sum_p (-i)^p [FP]_{p,k-1}.

Conditions (pour chaque P d'un ensemble donné) :
  Li_k, k != 3 : coefficient nul      -> 2 conditions réelles  (somme sur p pairs, somme sur p impairs, poids eps_p)
  Li_3         : coefficient réel     -> 1 condition (somme sur p impairs)
  décroissance : FP sans terme en t^-1 -> sum_p [FP]_{p,1} = 0   (pour P de degré <= M : F = O(t^{-M-2}))

Ce script vérifie :
  (1) la caractérisation, contre le moteur exact forms.py (pôles d'ordre 3, parasites Li_4) ;
  (2) Théorème 7 : dim = s(N+1) - 2s(M+1) si M+1 <= m_-,  dim = 0 si M+1 >= m_+,
      m_- = min(2n_0, 2n_2, n_o),  m_+ = max(2n_0, 2n_2, n_o)  (n_c = #{p in [0,N], p = c mod 4}, n_o = #impairs) ;
  (3) Observation 8 (pas un théorème) : même calcul pour F symétrique (t -> -N-t) et moments pairs en u = t + N/2.
Usage : python obstruction_general.py      (quelques minutes)
"""
from fractions import Fraction as Fr
from math import factorial, comb
import random, sys
import sympy
from forms import weighted_sum, reduce_pi

def eps(p):
    return (-1) ** (p // 2) if p % 2 == 0 else (-1) ** ((p - 1) // 2)

def poly_deriv_at(P, x, k):
    """P : liste de coefficients (monômes en t). Renvoie P^{(k)}(x)/k!"""
    return sum(Fr(comb(d, k)) * P[d] * Fr(x) ** (d - k) for d in range(k, len(P)))

def level_row(N, s, P, j, sel, use_eps=True):
    """ligne (sur les inconnues c_{p,r}, indexées p*s + (r-1)) de sum_{p in sel} eps_p [FP]_{p,j}"""
    row = [Fr(0)] * ((N + 1) * s)
    for p in range(N + 1):
        if not sel(p):
            continue
        w = eps(p) if use_eps else 1
        for r in range(j, s + 1):
            row[p * s + r - 1] += w * poly_deriv_at(P, -p, r - j)
    return row

even = lambda p: p % 2 == 0
odd = lambda p: p % 2 == 1
allp = lambda p: True

def adm_rows(N, s, P):
    rows = []
    for k in range(2, s + 2):
        j = k - 1
        if k == 3:
            rows.append(level_row(N, s, P, j, odd))
        else:
            rows.append(level_row(N, s, P, j, even))
            rows.append(level_row(N, s, P, j, odd))
    return rows

def dec_row(N, s, P):
    return level_row(N, s, P, 1, allp, use_eps=False)

def monomial(d):
    return [Fr(0)] * d + [Fr(1)]

def shifted_even(N, j):
    """(t + N/2)^(2j) en monômes de t"""
    c = Fr(N, 2); P = [Fr(0)] * (2 * j + 1)
    for d in range(2 * j + 1):
        P[d] = Fr(comb(2 * j, d)) * c ** (2 * j - d)
    return P

def shifted(N, j):
    c = Fr(N, 2); P = [Fr(0)] * (j + 1)
    for d in range(j + 1):
        P[d] = Fr(comb(j, d)) * c ** (j - d)
    return P

def rank(rows):
    """rang EXACT sur Q (DomainMatrix : élimination exacte, beaucoup plus rapide que Matrix.rank)"""
    if not rows:
        return 0
    from sympy.polys.matrices import DomainMatrix
    from sympy import QQ
    dm = DomainMatrix([[QQ(x.numerator, x.denominator) for x in r] for r in rows], (len(rows), len(rows[0])), QQ)
    return dm.rank()

def dim_general(N, s, M):
    rows = []
    for d in range(M + 1):
        P = monomial(d)
        rows += adm_rows(N, s, P)
        rows.append(dec_row(N, s, P))
    return (N + 1) * s - rank(rows)

def counts(N):
    n = [sum(1 for p in range(N + 1) if p % 4 == c) for c in range(4)]
    return n, n[1] + n[3]

def predicted(N, s, M):
    n, no = counts(N)
    lo = min(2 * n[0], 2 * n[2], no); hi = max(2 * n[0], 2 * n[2], no)
    if M + 1 <= lo:
        return s * (N + 1) - 2 * s * (M + 1)
    if M + 1 >= hi:
        return 0
    return None   # zone de transition (au plus quelques valeurs de M) : pas d'énoncé

# ---------- symétrie ----------
def sym_basis(N, s, sigma):
    """F(-N-t) = sigma F(t)  <=>  c_{N-p,r} = sigma (-1)^r c_{p,r}. Renvoie matrice (colonnes = vecteurs de base)."""
    vecs = []
    for p in range(N // 2 + 1):
        q = N - p
        for r in range(1, s + 1):
            v = [Fr(0)] * ((N + 1) * s)
            sg = sigma * (-1) ** r
            if p == q:
                if sg != 1:
                    continue
                v[p * s + r - 1] = Fr(1)
            else:
                v[p * s + r - 1] = Fr(1); v[q * s + r - 1] = Fr(sg)
            vecs.append(v)
    return vecs

def dim_symmetric(N, s, L, sigma, D=None):
    """F symétrique ; admissibilité pour P = (t+N/2)^(2j), j <= L ; décroissance F = O(t^{-D-2}) (défaut D = 2L)."""
    if D is None:
        D = 2 * L
    rows = []
    for j in range(L + 1):
        rows += adm_rows(N, s, shifted_even(N, j))
    for d in range(D + 1):
        rows.append(dec_row(N, s, shifted(N, d)))
    B = sym_basis(N, s, sigma)
    if not B:
        return 0
    # R = rows · B^T  (conditions restreintes au sous-espace symétrique), produit exact en Fractions
    R = [[sum(r[i] * b[i] for i in range(len(r)) if b[i]) for b in B] for r in rows]
    return len(B) - rank(R)

# ---------- (1) contrôle contre forms.py ----------
def exact_forms(N, s, c, P):
    """E_F(P) exact via forms.py : données polaires de Pi[F P], dérivée, somme pondérée i^m."""
    pf = {}
    for p in range(N + 1):
        d = {}
        for j in range(1, s + 1):
            v = sum(c[p * s + r - 1] * poly_deriv_at(P, -p, r - j) for r in range(j, s + 1))
            if v:
                d[j] = v
        if d:
            pf[p] = d
    der = {p: {} for p in pf}
    for p, d in pf.items():
        for j, v in d.items():
            der[p][j + 1] = der[p].get(j + 1, Fr(0)) - j * v
    RE = [1, 0, -1, 0]; IM = [0, 1, 0, -1]
    return reduce_pi(weighted_sum(der, RE)), reduce_pi(weighted_sum(der, IM))

def check_characterisation(N, s, M, trials=2):
    rows = []
    for d in range(M + 1):
        P = monomial(d); rows += adm_rows(N, s, P); rows.append(dec_row(N, s, P))
    ns = sympy.Matrix(rows).nullspace()
    ok = True
    for _ in range(trials):
        c = [Fr(0)] * ((N + 1) * s)
        for v in ns:
            a = random.randint(-3, 3)
            for i in range(len(c)):
                c[i] += a * Fr(int(sympy.fraction(v[i])[0]), int(sympy.fraction(v[i])[1]))
        for d in range(M + 1):
            fr, fi = exact_forms(N, s, c, monomial(d))
            for f in (fr, fi):
                if set(f) - {'1', 'zeta(3)', 'pi^3'}:
                    ok = False
            z = fr if 'zeta(3)' in fr else fi; p = fi if z is fr else fr
            if ('zeta(3)' in fr and 'zeta(3)' in fi) or ('pi^3' in fr and 'pi^3' in fi):
                ok = False
            if z.get('zeta(3)', 0) and p.get('pi^3', 0) * (-3) != z['zeta(3)']:
                ok = False
    # vecteur générique : doit avoir un parasite
    c = [Fr(random.randint(-9, 9)) for _ in range((N + 1) * s)]
    bad = False
    for d in range(M + 1):
        fr, fi = exact_forms(N, s, c, monomial(d))
        if (set(fr) | set(fi)) - {'1', 'zeta(3)', 'pi^3'}:
            bad = True
    return len(ns), ok, bad

def kernel_symmetric(N, s, L, sigma, D=None):
    """base du noyau (vecteurs c_{p,r}) dans le cas symétrique"""
    from sympy.polys.matrices import DomainMatrix
    from sympy import QQ
    if D is None:
        D = 2 * L
    rows = []
    for j in range(L + 1):
        rows += adm_rows(N, s, shifted_even(N, j))
    for d in range(D + 1):
        rows.append(dec_row(N, s, shifted(N, d)))
    B = sym_basis(N, s, sigma)
    R = [[sum(r[i] * b[i] for i in range(len(r)) if b[i]) for b in B] for r in rows]
    dm = DomainMatrix([[QQ(x.numerator, x.denominator) for x in r] for r in R], (len(R), len(B)), QQ)
    ns = dm.nullspace().to_Matrix()
    out = []
    for k in range(ns.rows):
        coef = [Fr(int(sympy.fraction(ns[k, i])[0]), int(sympy.fraction(ns[k, i])[1])) for i in range(len(B))]
        out.append([sum(coef[i] * B[i][u] for i in range(len(B))) for u in range(len(B[0]))])
    return out

def pole_support(N, s, vecs):
    """classes mod 4 des p portant au moins un c_{p,r} non nul dans l'espace engendré"""
    cl = set()
    for v in vecs:
        for p in range(N + 1):
            if any(v[p * s + r] != 0 for r in range(s)):
                cl.add(p % 4)
    return sorted(cl)


if __name__ == "__main__":
    random.seed(1)
    print("(1) Caractérisation contre forms.py (noyau => formes propres en {1,zeta(3)} / {1,pi^3}, rapport -1/3)")
    for N, s, M in [(9, 3, 1), (12, 3, 2), (10, 4, 1), (13, 2, 3)]:
        dimk, ok, bad = check_characterisation(N, s, M)
        print(f"  N={N} s={s} M={M}: dim noyau={dimk}  formes propres={ok}  vecteur générique pollué={bad}")
    print("\n(2) Théorème 7 : dim(admissible ∩ décroissante) vs prédiction")
    nbad = 0; ntot = 0
    for s in (2, 3, 4):
        for N in (8, 11, 14, 17, 21, 26):
            line = []
            for M in range(0, N + 1):
                d = dim_general(N, s, M); pr = predicted(N, s, M)
                if pr is not None:
                    ntot += 1
                    if pr != d:
                        nbad += 1
                line.append(f"{M}:{d}" + ("" if pr is None else ("" if pr == d else "!")))
                if d == 0 and pr == 0:
                    break
            n, no = counts(N)
            print(f"  s={s} N={N:2d} (n0..n3={n}, n_o={no}): " + " ".join(line))
    print(f"  => {ntot - nbad}/{ntot} valeurs conformes à la prédiction ('!' = écart ; sans marque dans la zone de transition = pas d'énoncé)")
    print("\n(3) Observation 8 (pas un théorème) (F symétrique t -> -N-t, moments pairs P=(t+N/2)^(2j), j<=L, décroissance F=O(t^{-2L-2}))")
    print("    L_full = plus grand L où des F avec pôles impairs existent ; L_max = plus grand L avec F non nulle ;")
    print("    entre les deux, toutes les F admissibles ont leurs pôles sur 2Z (lacunaires). Hankel : K = L/2 + 1.")
    for s_ in (2, 3, 4):
        for N in (16, 22, 24, 26, 32):
            for sigma in (1, -1):
                L_full = -1; L_max = -1; dims = []
                for L in range(0, 2 * N):
                    d = dim_symmetric(N, s_, L, sigma)
                    if d == 0:
                        break
                    dims.append(d); L_max = L
                    if any(c % 2 == 1 for c in pole_support(N, s_, kernel_symmetric(N, s_, L, sigma))):
                        L_full = L
                n, no = counts(N)
                print(f"  s={s_} N={N:2d} sigma={sigma:+d} (n_o={no}) : L_full={L_full:2d} (K={L_full/2+1:4.1f}, K/N={(L_full/2+1)/N:.3f})"
                      f"   L_max={L_max:2d}   dims lacunaires au-delà de L_full : {dims[L_full+1:]}", flush=True)
