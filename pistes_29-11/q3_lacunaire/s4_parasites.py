"""Designs lacunaires antisymétriques avec s = 4, 5 : l'antisymétrie tue-t-elle encore tous les parasites Li_k(i), k != 3 ?
(moteur exact ; on affiche les k dont le coefficient est non nul)."""
from flint import fmpq
from moteur import forms
from scan1 import design_tordu
for s in (2, 3, 4, 5):
    for n in (7, 11):
        roots, poles, N, L = design_tordu(n, s, 2)
        C, re, im, par = forms(roots, poles, s, True)
        print(f"s={s} n={n}: parasites non nuls : {sorted(par) if par else 'aucun'}")
