"""
Étape 3 (O2) : le « réseau des quarts » coûte en dénominateurs. Partie DÉMONTRÉE + contrôle numérique.

Lemme 10 de obstruction.md (= Lemme 6.1 de la note). Soit L_J = ppcm{4v+1 : 0 <= v < J} (dénominateurs des sommes Σ_{v<J} (v+1/4)^-s = 4^s Σ (4v+1)^-s).
 (a) L_J = Π_{p impair} p^{k_p}, où k_p est le plus grand k tel que c(p^k)·p^k <= 4J−3, avec c(q) = 1 si q ≡ 1 (mod 4), 3 sinon.
 (b) log L_J = (8/3)·J + o(J)   (théorème des nombres premiers dans les progressions arithmétiques).
 (c) Le ppcm de tous les nœuds de ℤ ∪ (ℤ+1/4) ∪ (ℤ+3/4) jusqu'à J, numérateurs 4a, vaut le ppcm des entiers impairs <= 4J
     (fois une puissance de 2) : log = 4J + o(J), contre log d_J = J + o(J) pour les seuls nœuds entiers.
Preuve de (a) : p^k divise un 4v+1 <= 4J−3 ssi un multiple m·p^k ≡ 1 (mod 4) est <= 4J−3 ; le plus petit tel m vaut 1 si
p^k ≡ 1 (mod 4), et 3 sinon (m doit être ≡ p^k (mod 4), m impair). (b) : log L_J = Σ_{p ≡ 1} log p [p <= 4J] + Σ_{p ≡ 3} log p [3p <= 4J]
+ O(√J log J) = (1/2)(4J) + (1/2)(4J/3) + o(J) = (8/3)J + o(J). (c) : tout impair <= 4J est de la forme 4a, a ∈ (ℤ+1/4) ∪ (ℤ+3/4) ∪ ℤ.
Conséquence : à échelle J égale, les sommes de poids 3 sur un seul réseau de quarts ont des dénominateurs ≈ e^{8J} (L_J³) contre e^{3J} (d_J³),
soit un facteur 8/3 ; avec les deux réseaux de quarts, ≈ e^{12J}, facteur 4. Ce n'est qu'une borne SUPÉRIEURE naturelle :
une borne inférieure valable pour toute forme exigerait d'exclure les compensations à la Zudilin, ce qui n'est pas démontré ici.
Usage : python o2_quarts.py
"""
import math
from sympy import primerange

def lcm_prog(J):
    L = 1
    for v in range(J):
        L = math.lcm(L, 4 * v + 1)
    return L

def lcm_formula(J):
    tot = 0.0; X = 4 * J - 3
    for p in primerange(3, X + 1):
        k = 0
        while True:
            q = p ** (k + 1)
            if (1 if q % 4 == 1 else 3) * q <= X:
                k += 1
            else:
                break
        tot += k * math.log(p)
    return tot

if __name__ == "__main__":
    print(" J     log L_J   formule (a)   log L_J / J   log ppcm(impairs<=4J)/J   log d_J / J")
    for J in (50, 100, 200, 500, 1000, 2000, 4000):
        L = math.log(lcm_prog(J)); F = lcm_formula(J)
        odd = 0.0
        Lo = 1
        for k in range(1, 4 * J + 1, 2):
            Lo = math.lcm(Lo, k)
        dJ = 1
        for k in range(1, J + 1):
            dJ = math.lcm(dJ, k)
        print(f"{J:5d}  {L:9.1f}   {F:9.1f}     {L/J:.4f}        {math.log(Lo)/J:.4f}                 {math.log(dJ)/J:.4f}")
    print("limites prédites : 8/3 = 2.6667 ; 4 ; 1")
