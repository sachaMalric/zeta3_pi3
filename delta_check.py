"""
Vérification de la non-dégénérescence du lemme de réduction (README §1) : Δ_n = p_n p'_{n+1} − p_{n+1} p'_n ≠ 0.

Pour chaque famille (forme seule, K = 1), on a deux formes à coefficient commun :
    f_z = A_n + B_n ζ(3),   f_p = A'_n + C_n π³,   avec C_n / B_n constant (−1/3, ou 1/4 pour le twist).
On ramène au même q_n = B_n : L_n = q_n ζ(3) − p_n, M_n = q_n π³ − p'_n avec p_n = −A_n, p'_n = −(B_n/C_n) A'_n.
Δ_n ≠ 0 pour une infinité de n  ⟺  le rapport ρ_n = p'_n / p_n n'est pas stationnaire.
Le test est exact (fractions). Il ne dit rien de Q < 0, qui échoue pour toutes ces familles : il vérifie seulement
que la seconde hypothèse du lemme ne serait pas l'obstacle.
Remarque : ρ_n tend vers π³/ζ(3) ≈ 25,79, ce qui est normal (p_n ≈ q_nζ(3), p'_n ≈ q_nπ³) ; ce qui compte est
que Δ_n soit exactement non nul.
Usage : python delta_check.py
"""
from fractions import Fraction as Fr
from importlib import import_module
from forms import weighted_sum, reduce_pi, general_pf
B5 = import_module("05_famille_B_pas4")
import famille_D as FD
import famille_L as FL
from twist_pp import L1, L2

def pair_B(n):
    for e in (1, 0):
        Z = (4 * (n + 1) - 2 - e) // 2
        P = B5.build(n, 4, Z, e)
        fr = reduce_pi(weighted_sum(P, B5.RE)); fi = reduce_pi(weighted_sum(P, B5.IM))
        z, p = (fr, fi) if 'zeta(3)' in fr else (fi, fr)
        if set(z) <= {'1', 'zeta(3)'} and set(p) <= {'1', 'pi^3'} and 'zeta(3)' in z:
            return z, p
    return None

def pair_D(n):
    e = FD.pick_e(n)
    if e is None: return None
    Z = (3 * (n + 1) - 1 - e) // 4
    ok, z, p = FD.clean(*FD.forms_k(n, Z, e, 0))
    return (z, p) if ok else None

def pair_L4(n):
    N = 6 * n; Z = 2 * n
    fr, fi = FL.entry(N, Z, 4, 0)
    return fr, fi

def pair_twist(N):
    Z = N // 3
    pf = general_pf(list(range(1, Z + 1)) * 3, {p: 2 for p in range(N + 1)}, 1, [])
    return L1(pf), L2(pf)

def rho(z, p):
    A = z.get('1', Fr(0)); Bc = z['zeta(3)']; Ap = p.get('1', Fr(0)); C = p['pi^3']
    pn = -A; ppn = -(Bc / C) * Ap
    return pn, ppn

if __name__ == "__main__":
    fams = [("B (pas 4)", pair_B, [4, 6, 8, 10, 12, 14]), ("D (dérivée, 2Z)", pair_D, [4, 6, 8, 10, 12, 14]),
            ("L, s=4", pair_L4, [1, 2, 3]), ("twist (L1/L2)", pair_twist, [9, 12, 15, 18, 21, 24])]
    for name, f, ns in fams:
        seq = []
        for n in ns:
            r = f(n)
            if r is None: continue
            seq.append((n, *rho(*r)))
        deltas = [(seq[i][0], seq[i][1] * seq[i + 1][2] - seq[i + 1][1] * seq[i][2]) for i in range(len(seq) - 1)]
        nz = sum(1 for _, d in deltas if d != 0)
        ratios = [float(pp / p) if p else None for _, p, pp in seq]
        print(f"{name:16s}: n={[s[0] for s in seq]}  Δ_n ≠ 0 pour {nz}/{len(deltas)} paires consécutives ; "
              f"ρ_n = p'_n/p_n ≈ {[f'{x:.4g}' if x is not None else None for x in ratios]}", flush=True)
