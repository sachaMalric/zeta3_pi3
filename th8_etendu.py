"""Observation 8 (moments symétriques ; vérification exacte dans les cas calculés, pas un théorème) : extension de la vérification exacte à d'autres N (étape 2 du plan, 28/11/2026).
Même calcul que la partie (3) de obstruction_general.py. Vérifie L_full <= n_o - 2 et que, au-delà, les F sont lacunaires.
Usage : python th8_etendu.py"""
from obstruction_general import dim_symmetric, kernel_symmetric, pole_support, counts
ok = 0; tot = 0
for s in (2, 3, 4):
    for N in (14, 18, 20, 28, 30, 34, 36, 40):
        for sigma in (1, -1):
            L_full = -1; L_max = -1
            for L in range(0, 2 * N):
                if dim_symmetric(N, s, L, sigma) == 0:
                    break
                L_max = L
                if any(c % 2 == 1 for c in pole_support(N, s, kernel_symmetric(N, s, L, sigma))):
                    L_full = L
            n, no = counts(N); tot += 1; good = L_full <= no - 2; ok += good
            print(f"s={s} N={N:2d} sigma={sigma:+d} n_o={no:2d}: L_full={L_full:2d} (borne n_o-2={no-2:2d}) {'OK' if good else 'ÉCART'}  L_max={L_max}", flush=True)
print(f"=> {ok}/{tot} cas conformes à L_full <= n_o - 2")
