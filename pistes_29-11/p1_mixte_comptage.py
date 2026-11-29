"""
Piste Q1 (déterminant mixte), volet COMPTAGE, dans la classe C_N^s de la note.

Déterminant mixte : Delta = det[ E_{F_i}(t^j) ]_{0<=i,j<K}, chaque ligne ayant SA propre fraction F_i
(au lieu de F_i = t^i F, Hankel). Il faut K fractions F_i linéairement indépendantes, toutes admissibles et
décroissantes jusqu'au degré M = K-1 (au lieu de M = 2K-2 pour Hankel).
Donc K_mixte = max{K : dim V(N,s,K-1) >= K}, V = espace des F admissibles et décroissantes (calibrage.dim).

Conséquence du Théorème 3.3 (démontrée, voir bilan.md) : V(N,s,M) = 0 dès que M >= N/2 + O(1), donc K_mixte <= N/2 + O(1),
alors que zeta(3) seul autorise K_mixte ~ (s/(s-1))... (comptage naïf s(N+1) - (s-1)(M+1) >= M+1).
Ce script calcule les valeurs exactes (rangs exacts sur Q). Le rapport zeta3 / z3pi3 reste ~ 4.
Usage : python p1_mixte_comptage.py   (depuis ce dossier ; importe les modules du dossier parent)
"""
import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
from calibrage import dim

def k_hankel(N, s, target):
    K = 0
    while dim(N, s, 2 * (K + 1) - 2, target) > 0:
        K += 1
    return K

def k_mixte(N, s, target):
    K = 0
    while dim(N, s, K, target) >= K + 1:   # K+1 lignes, moments de degré <= K
        K += 1
    return K

print("K_max (Hankel, M = 2K-2) et K_max (mixte, M = K-1), rangs exacts")
for s in (2, 3):
    for N in (8, 12, 16, 20):
        out = []
        for target in ('zeta3', 'z3pi3', 'catalan'):
            out.append(f"{target}: Hankel {k_hankel(N, s, target):3d}  mixte {k_mixte(N, s, target):3d}")
        print(f"s={s} N={N:2d} | " + " | ".join(out), flush=True)
