# Q4 : les moments symétriques quand seul le niveau 2 est actif (29/11/2026)

Les étiquettes sont celles de `../bilan.md`. Notations : celles de la note, §3.3 et observation 3.6.

- F(−N−t) = σF(t), avec N pair.
- Moments P = u^{2i}, où u = t + N/2 et i ≤ L.
- Décroissance F = O(t^{−2L−2}).
- La taille du déterminant de Hankel est K = L/2 + 1.

## Rappel : quels niveaux sont actifs
Pour P pair en u, la symétrie donne [FP]_{N−p,j} = σ(−1)^j [FP]_{p,j}. On a aussi ε_{N−p} = τ ε_p sur les impairs et ε_{N−p} = −τ ε_p sur les pairs, avec τ = −1 si N ≡ 0 (mod 4) et τ = +1 si N ≡ 2 (mod 4).

La fonctionnelle de niveau j sur les impairs, Σ_{p impair} ε_p [FP]_{p,j}, est donc :
- identiquement nulle si τσ(−1)^j = −1 ;
- « doublée » sinon.

Sur les pairs, c'est l'inverse.

- **Niveau 1 actif** (τσ = −1) : ce cas est déjà démontré dans la note.
- **Niveau 2 seul** (τσ = +1) : sur les impairs, les niveaux pairs sont actifs ; sur les pairs, les niveaux impairs sont actifs. C'est le cas laissé ouvert par la question 4.

## Proposition Q4.1 [démontré]
Supposons τσ = +1. Posons L* = max(n_o − 1, n_e − 1 si s ≥ 3, min(n₀, n₂) + ⌈(n_o − 1)/2⌉). Si L ≥ L*, toute F admissible et décroissante a ses pôles sur 2ℤ.

**Conséquence.** Une F ayant un pôle impair vérifie L ≤ L* − 1 = N/2 + O(1). Donc K ≤ N/4 + O(1) pour tout s ≥ 2. Avec le cas « niveau 1 actif » de la note, la borne K ≤ N/4 + O(1) est **démontrée pour les moments symétriques dans tous les cas**. Le théorème A s'étend ainsi aux familles symétriques.

**Ce qui reste observé.** La valeur exacte L_full ≤ n_o − 2 de l'observation 3.6. Dans le cas « niveau 2 seul », la proposition donne L_full ≤ n_o − 1 ou n_o (selon N), alors que le calcul exact donne beaucoup mieux, L_full ≈ N/3. Voir le tableau ci-dessous.

### Preuve

*Outil.* Un polynôme pair en u de degré ≤ 2L est un polynôme en x = u² de degré ≤ L. Les points −p et −(N−p) ont le même x. Pour un tel P, dP/dt = 2u·dP/dx. Une forme linéaire Σ_x (A_x P(x) + B_x P′(x)), avec m points x distincts, qui s'annule pour tout P de degré ≤ L avec 2m ≤ L+1, a tous ses A_x et B_x nuls : c'est l'interpolation d'Hermite.

**Étape A (pôles impairs, ordres r ≥ 2).** On descend de r = s à r = 2, en traitant les niveaux deux par deux : un niveau inactif j+1 au-dessus d'un niveau actif j.

La condition de niveau j vaut Σ_{p impair} ε_p (c_{p,j} P(−p) + c_{p,j+1} P′(−p) + termes déjà nuls). Le terme en P′ est doublé : le niveau j+1 est inactif, ce qui donne ε_{N−p} c_{N−p,j+1} = −ε_p c_{p,j+1}, et P′ est impair en u. Le terme en P est doublé parce que le niveau j est actif.

On obtient une forme d'Hermite en x avec n_o conditions. Le point central p = N/2, quand il est impair, ne compte qu'une fois, et son coefficient de niveau inactif est nul par symétrie. Elle s'annule pour L + 1 ≥ n_o, ce qui donne c_{p,j} = c_{p,j+1} = 0.

Si s est pair, le niveau s est actif et seul au sommet : une simple interpolation de Lagrange suffit, avec moins de points. Il reste les c_{p,1}, puisque le niveau 1 est inactif.

**Étape B1 (pôles pairs, ordres r ≥ 3 ; seulement si s ≥ 3).** Même descente sur les pairs. Les niveaux actifs y sont les niveaux impairs 1, 3, 5, …, et ce sont de vraies conditions (k = j+1 ≠ 3). On traite les paires (inactif j+1, actif j) jusqu'à j = 3, ce qui demande L + 1 ≥ n_e. Les pôles pairs sont alors d'ordre ≤ 2.

**Étape B2 (pôles impairs simples).** Il reste deux conditions.
- La décroissance Res_∞(FP) = 0, pour **tout** P de degré ≤ 2L. Elle est imposée sur tous les moments décalés.
- La condition de niveau 1 sur les pairs, Σ_{p pair} ε_p Res_{−p}(FP) = −Res_∞(G_e P) = 0. Elle est imposée pour P pair en u. Elle vaut aussi pour P impair en u, parce que G_e = Σ_{pair} ε_p PP_p(F) est impaire en u dans ce cas.

Prenons P = Q_c² R, avec Q_c = ∏_{p≡c (4)} (t+p) pour la classe c ∈ {0, 2} la moins peuplée, et deg R ≤ 2L − 2n_c. Comme les pôles sont d'ordre ≤ 2, FP est régulière sur la classe c.
- Le niveau 1 donne Σ_{p≡c′} Res(FP) = 0 pour l'autre classe paire c′.
- La décroissance donne alors Σ_{p impair} α_p Q_c(−p)² R(−p) = 0.

Si 2L − 2n_c ≥ n_o − 1, l'interpolation de Lagrange aux n_o points impairs donne α_p = 0, puisque Q_c(−p) ≠ 0. ∎

### Vérifications [certifié]
1. **Étape A seule** (`q4_etapeA.py`, `logs/q4_etapeA.log`). On impose seulement les conditions impaires avec la symétrie, et on cherche le premier L où les c_{p,r≥2} impairs s'annulent.
   - Pour s = 3 et 4, on trouve exactement L = n_o − 1 dans les 10 cas : l'étape A est optimale.
   - Pour s = 2, on trouve environ n_o/2 : il y a un seul niveau actif au sommet.
2. **Seuil complet** (`q4_seuil.py`, `logs/q4_seuil.log`). Les 24 cas « niveau 2 seul » de `th8_etendu.log` (s ∈ {2, 3, 4}, N de 14 à 40) vérifient L_full ≤ L* − 1. Valeurs typiques pour N = 40 : L_full = 14 à 16, contre un seuil démontré de 19.

## Conséquence pour la note
L'observation 3.6 peut devenir un théorème sous sa forme asymptotique (K ≤ N/4 + O(1)), en gardant L_full ≤ n_o − 2 comme valeur observée. La question 4 se réduit alors à expliquer la valeur exacte dans le cas « niveau 2 seul ». Le comptage naïf est le suivant : s(N+1)/2 inconnues symétriques, et s+1 familles de L+1 conditions (décroissance, niveaux impairs sur les pairs, niveaux pairs sur les impairs). Il prédit L_full ≈ s(N+1)/(2(s+1)), et cette prédiction coïncide avec le calcul exact pour N = 40 : 13,7 / 15,4 / 16,4 contre 14 / 15 / 16 pour s = 2, 3, 4 [observé]. Il faudrait donc démontrer que ces familles sont indépendantes, ce qui donnerait K ≤ sN/(4(s+1)) + O(1), soit une borne plus forte que N/4 pour les familles symétriques de ce type.
