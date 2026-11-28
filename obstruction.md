# Obstruction structurelle : approximations simultanées de ζ(3) et π³ par sommes pondérées mod 4

*Sacha & Claude, 28/11/2026. Énoncés démontrés ci-dessous, vérifiés en arithmétique exacte par `obstruction_check.py`.*

## Cadre

**Classe 𝒞_N.** Ce sont les fonctions rationnelles
  F(t) = Σ_{p=0}^{N} [ a_p/(t+p)² + α_p/(t+p) ],  a_p, α_p ∈ ℚ
(pôles au plus doubles en 0, −1, …, −N). On note PP_p(F) la partie polaire en −p, et n_e, n_o le nombre d'indices p ∈ [0, N] pairs et impairs. Pour c ∈ {0,1,2,3}, on note n_c le nombre de p ≡ c (mod 4), et U_c = Σ_{p≡c (mod 4)} PP_p(F).

**Fonctionnelle.** Pour P ∈ ℚ[t] tel que FP = O(t⁻²), on pose
  E_F(P) := Σ_{m≥1} iᵐ (FP)′(m).
Comme (FP)′ n'a pas de pôle simple et que Σ_{m≥1} iᵐ (m+p)^{−s} = (−i)^p (Li_s(i) − Σ_{u≤p} iᵘ u^{−s}), on obtient

  **E_F(P) = −[Σ_p (−i)^p Res_p(FP)] · Li₂(i) − 2[Σ_p (−i)^p a_p P(−p)] · Li₃(i) + ρ_F(P)**,  avec ρ_F(P) ∈ ℚ(i).

Comme Li₃(i) = −(3/32)ζ(3) + i·π³/32, la partie réelle et la partie imaginaire de E_F(P) sont des formes en {1, ζ(3)} et {1, π³} **avec le même coefficient**, dès que :
 (A) le coefficient de Li₂(i) est nul (c'est le parasite de Catalan et de π²) ;
 (B) le coefficient de Li₃(i) est réel.

On dit que F est **admissible jusqu'au degré M** si (A) et (B) valent pour tout P de degré ≤ M. C'est exactement ce qu'exige une matrice de Hankel de taille K, avec M = 2K − 2, pour que la fonctionnelle d'hypothèse Re + 3r·Im soit rationnelle sous ζ(3) = rπ³ (schéma de Lai et de Fauzan). On dit que F est **décroissante jusqu'au degré M** si F = O(t^{−M−2}), c'est-à-dire si FP est propre et sommable pour tout deg P ≤ M. C'est la condition standard des constructions de Lai et de Fauzan.

Notations : ε_p = (−1)^{p/2} pour p pair, ε_p = (−1)^{(p−1)/2} pour p impair. On a (−i)^p = ε_p si p est pair, et (−i)^p = −i·ε_p si p est impair.

## Théorème 1 (caractérisation)
F est admissible jusqu'au degré M **si et seulement si** les trois fonctions suivantes sont O(t^{−M−2}) :
 (i) G_e := Σ_{p pair} ε_p PP_p(F) (= U₀ − U₂) ;
 (ii) G_o := Σ_{p impair} ε_p PP_p(F) (= U₁ − U₃) ;
 (iii) D_o := Σ_{p impair} ε_p a_p /(t+p).

*Preuve.*
- **Coefficient de Li₂(i).** Il vaut −Σ_{p pair} ε_p Res_p(FP) + i·Σ_{p impair} ε_p Res_p(FP). Il est nul pour tout P réel de degré ≤ M si et seulement si les deux sommes réelles sont nulles.
- **Réduction à un résidu à l'infini.** Comme Res_p(FP) = Res_{−p}(PP_p(F)·P), on a Σ_{p pair} ε_p Res_p(FP) = Σ (résidus finis de G_e·P) = −Res_∞(G_e·P). Cette quantité s'annule pour tous les P de degré ≤ M si et seulement si les coefficients de t^{−1}, …, t^{−M−1} dans le développement de G_e à l'infini sont nuls, c'est-à-dire si G_e = O(t^{−M−2}). Même argument pour G_o.
- **Coefficient de Li₃(i).** Sa partie imaginaire vaut 2Σ_{p impair} ε_p a_p P(−p) = −2 Res_∞(D_o·P), d'où (iii). ∎

## Théorème 2 (dimension exacte)
Notons A_N(M) l'espace des F admissibles jusqu'au degré M. Alors
  **dim A_N(M) = max(0, 2n_e − M − 1) + 2·max(0, n_o − M − 1).**

*Preuve.*
- **Partie paire.** Par (i), G_e = Num_e / Q_e², avec Q_e = Π_{p pair}(t+p) et deg Num_e ≤ 2n_e − 1. Les données paires correspondent bijectivement aux polynômes Num_e. La condition G_e = O(t^{−M−2}) équivaut à deg Num_e ≤ 2n_e − M − 2.
- **Partie impaire, coefficients a_p.** Par (iii), D_o = R/Q_o avec deg R ≤ n_o − 1, et la condition impose deg R ≤ n_o − M − 2.
- **Partie impaire, coefficients α_p.** Dans le développement de G_o, la contribution des a_p au coefficient de t^{−j−1} vaut j·(moment d'ordre j−1 de D_o). Elle est nulle pour j ≤ M dès que (iii) est satisfaite. La condition (ii) porte donc seulement sur Σ ε_p α_p/(t+p) = O(t^{−M−2}), d'où la même borne de degré. ∎

(Vérifié exactement pour N ∈ {8, 11, 16, 21} et M ∈ [0, 15].)

## Corollaire 3 (effondrement lacunaire)
Si **M ≥ n_o − 1**, toute F admissible jusqu'au degré M n'a **aucun pôle impair** : ses pôles sont tous sur 2ℤ.
*Preuve :* les deux bornes de degré de la partie impaire deviennent négatives. ∎ (Vérifié exactement.)

## Théorème 4 (admissible et décroissante : plafond de Hankel)
Soit F admissible et décroissante jusqu'au degré M.
 (a) Si M ≥ n_o − 1, alors F = U₀ + U₂, et **U₀, U₂ sont chacun O(t^{−M−2})**. F est donc la somme de deux fonctions à pôles sur 4ℤ et sur 4ℤ+2, chacune décroissante. C'est la structure lacunaire de pas 4 (familles B et L).
 (b) Si de plus M ≥ 2·max(n₀, n₂) − 1, alors **F ≡ 0**.
 En particulier, pour N grand, une F non nulle exige **M ≤ N/2 + O(1)**, donc une matrice de Hankel de taille **K ≤ N/4 + O(1)**.

*Preuve.*
- **(a)** Par le corollaire 3, les pôles impairs disparaissent. Il reste F = U₀ + U₂, et la condition (i) donne G_e = U₀ − U₂. F et G_e sont toutes deux O(t^{−M−2}), donc leur demi-somme U₀ et leur demi-différence U₂ aussi.
- **(b)** U_c = Num_c/Q_c² avec deg Num_c ≤ 2n_c − 1, et U_c = O(t^{−M−2}) impose deg Num_c ≤ 2n_c − M − 2 < 0. ∎

Observé exactement (N ∈ {8, 11, 16, 21}, M ≤ 12), mais pas encore démontré en général : dim(admissible ∩ décroissante) = 2N + 2 − 4(M+1) pour M < n_o − 1, c'est-à-dire **4(M+1) conditions indépendantes**. Près du seuil reste une petite queue (dimension 1), puis la dimension tombe à 0 exactement au seuil du (b). Dans le cadre de Lai (ζ(3) seul), la décroissance coûte seulement M+1 conditions : **le coût est multiplié par 4.**

## Corollaire 5 (le régime de Lai est inaccessible)
Dans la preuve de Lai pour 1, ζ(3), ζ(4) (arXiv:2610.06838), les pôles occupent N = 6n points, les zéros triples sont en 1…2n et la matrice de Hankel est de taille K = 3n = N/2. Donc M = N − 2. Pour ζ(3)/π³ dans la classe 𝒞_N, le théorème 4 montre que **ce régime est vide** : aucune F non nulle n'est admissible et décroissante pour K ≈ N/2. Même à K ≈ N/4, seules survivent des fonctions lacunaires de pas 4, sans place pour des zéros.

## Proposition 6 (classe à deux fonctions, « twist »)
Soit F₁ ∈ 𝒞_N et F₂ = Σ_p (−1)^p PP_p(F₁), avec L₁(P) = Σ_{m≥1}(F₁P)′(m) et L₂(P) = Σ_{k≥0}(−1)^k(F₂P)′(k+½). Cette classe est admissible pour tout P. Mais si F₁ et F₂ sont toutes deux O(t^{−M−2}), alors u = Σ_{p pair} PP_p et v = Σ_{p impair} PP_p le sont séparément (demi-somme et demi-différence).
Le budget est donc : 3Z (zéros triples) + 2(M+1) ≤ 2N+2, contre 3Z + (M+1) ≤ 2N+2 pour Lai. Au régime de Lai (M ≈ N), il ne reste **aucune place pour des zéros** (Z ≈ 0, contre N/3 chez Lai). C'est exactement l'échec mesuré dans `twist3.py` : la forme L₂ n'est pas petite.

## Portée, et ce qui n'est PAS démontré
- **Démontré :** dans les classes naturelles (une fonction à pondération mod 4 et pôles doubles, ou deux fonctions reliées par le twist), le **budget de paramètres** imposé par « coefficient commun + décroissance » rend le régime de Lai impossible ou vide de zéros, et force la lacunarité au-delà de K ≈ N/4.
- **Non démontré :** que cela implique Φ > 0, c'est-à-dire l'échec de toute preuve. Le lien « budget → petitesse » repose sur l'analyse de point col ou de mesure d'équilibre. Il est vérifié numériquement (parties 1 à 6) mais pas prouvé. Le théorème n'exclut pas non plus des classes plus générales : pôles d'ordre ≥ 3 avec parasites Li₄, fonctionnelles multiples, sommes en plusieurs variables.
- **Conséquence pratique :** une preuve de ζ(3)/π³ ∉ ℚ par déterminants de Hankel doit sortir de ces classes. Ce résultat élimine proprement toute une famille d'approches. C'est publiable comme note d'obstruction, sous réserve de vérifier qu'il n'est pas déjà connu.
