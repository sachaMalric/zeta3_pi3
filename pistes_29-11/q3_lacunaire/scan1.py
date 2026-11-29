"""Q3, balayage 1 : designs antisymétriques lacunaires (pôles sur 2Z, N = 2n, n impair), forme seule (K = 1).
F = (t+n) * prod_{j=1}^{L} ((t-j)(t+2n+j))^r / prod_{q=0}^{n} (t+2q)^s ; L maximal pour F = O(t^-2).
Contrôle zeta(3) : même design non tordu, pôles sur tous les entiers 0..N (N = n), zéros (t-j)^r, j = 1..L.
Sortie : log(D/g)/N, log|E_brut|/N (forme avant normalisation), Phi/N = log|forme entière primitive|/N (exact sauf l'évaluation de |forme|)."""
import sys, math
from flint import fmpq
from moteur import forms, phi

def design_tordu(n, s, r, L=None):
    N = 2 * n
    if L is None:
        L = (s * (n + 1) - 2 - 1) // (2 * r)
    roots = [(fmpq(-n), 1)] + [(fmpq(j), r) for j in range(1, L + 1)] + [(fmpq(-N - j), r) for j in range(1, L + 1)]
    poles = list(range(0, N + 1, 2))
    return roots, poles, N, L

def design_zeta3(n, s, r, L=None):
    N = n
    if L is None:
        L = (s * (N + 1) - 2) // r
    roots = [(fmpq(j), r) for j in range(1, L + 1)]
    poles = list(range(0, N + 1))
    return roots, poles, N, L

if __name__ == "__main__":
    for (s, r) in [(2, 2), (3, 2), (3, 3)]:
        for n in [11, 21, 31, 41, 61]:
            roots, poles, N, L = design_tordu(n, s, r)
            C, re, im, par = forms(roots, poles, s, True)
            assert not par, par
            ln, ls, _ = phi(C, re, im, True)
            print(f"tordu  s={s} r={r} n={n:3d} N={N:3d} L={L:3d}: log(D/g)/N={ln/N:+.3f}  log|E_brut|/N={(ls-ln)/N:+.3f}  Phi/N={ls/N:+.3f}", flush=True)
    for (s, r) in [(2, 2), (3, 2), (3, 3)]:
        for n in [10, 20, 30, 40, 60]:
            roots, poles, N, L = design_zeta3(n, s, r, L=n)
            C, re, im, par = forms(roots, poles, s, False)
            if par:
                print(f"zeta3 s={s} r={r} n={n}: parasites {list(par)}"); continue
            ln, ls, _ = phi(C, re, im, False)
            print(f"zeta3  s={s} r={r} N={N:3d} L={L:3d}: log(D/g)/N={ln/N:+.3f}  log|E_brut|/N={(ls-ln)/N:+.3f}  Phi/N={ls/N:+.3f}", flush=True)
