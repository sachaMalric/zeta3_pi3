# Obstruction structurelle : approximations simultanées de ζ(3) et π³ par sommes pondérées mod 4

*Sacha & Claude, 28/11/2026. Énoncés démontrés ci-dessous, vérifiés en arithmétique exacte par `obstruction_check.py` (Théorèmes 1 à 4) et `obstruction_general.py` (Théorème 7 et Observation 8, ajoutés le soir même). Numéros de la note v0.8 : Théorème 7 = Th. 3.3, Observation 8 = Th. 3.6 et Obs. 3.7, Théorème 9 = Th. 5.2 et Prop. 5.3, Lemme 10 = Lemme 5.5.*

## Cadre

**Classe 𝒞_N.** Ce sont les fonctions rationnelles
  F(t) = Σ_{p=0}^{N} [ a_p/(t+p)² + α_p/(t+p) ],  a_p, α_p ∈ ℚ
(pôles au plus doubles en 0, −1, …, −N). On note PP_p(F) la partie polaire en −p, et n_e, n_o le nombre d'indices p ∈ [0, N] pairs et impairs. Pour c ∈ {0,1,2,3}, on note n_c le nombre de p ≡ c (mod 4), et U_c = Σ_{p≡c (mod 4)} PP_p(F).

**Fonctionnelle.** Pour P ∈ ℚ[t], on pose
  E_F(P) := Σ_{m≥1} iᵐ (Π[FP])′(m),
où Π[·] est la projection sur les parties polaires (c'est ce que calcule `obstruction_check.py`). Quand FP = O(t⁻²), Π[FP] = FP et l'on retrouve Σ iᵐ (FP)′(m).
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

La formule dim(admissible ∩ décroissante) = 2N + 2 − 4(M+1), d'abord observée, est maintenant **démontrée** (Théorème 7 ci-dessous, cas s = 2) : les 4(M+1) conditions sont indépendantes tant que M + 1 ≤ min(2n₀, 2n₂, n_o). Dans le cadre de Lai (ζ(3) seul), la décroissance coûte seulement M+1 conditions : **le coût est multiplié par 4.**

## Corollaire 5 (le régime de Lai est inaccessible)
Dans la preuve de Lai pour 1, ζ(3), ζ(4) (arXiv:2610.06838), les pôles occupent N = 6n points, les zéros triples sont en 1…2n et la matrice de Hankel est de taille K = 3n = N/2. Donc M = N − 2. Pour ζ(3)/π³ dans la classe 𝒞_N, le théorème 4 montre que **ce régime est vide** : aucune F non nulle n'est admissible et décroissante pour K ≈ N/2. Même à K ≈ N/4, seules survivent des fonctions lacunaires de pas 4, sans place pour des zéros.

## Proposition 6 (classe à deux fonctions, « twist »)
Soit F₁ ∈ 𝒞_N et F₂ = Σ_p (−1)^p PP_p(F₁), avec L₁(P) = Σ_{m≥1}(F₁P)′(m) et L₂(P) = Σ_{k≥0}(−1)^k(F₂P)′(k+½). Cette classe est admissible pour tout P. Mais si F₁ et F₂ sont toutes deux O(t^{−M−2}), alors u = Σ_{p pair} PP_p et v = Σ_{p impair} PP_p le sont séparément (demi-somme et demi-différence).
Le budget est donc : 3Z (zéros triples) + 2(M+1) ≤ 2N+2, contre 3Z + (M+1) ≤ 2N+2 pour Lai. Au régime de Lai (M ≈ N), il ne reste **aucune place pour des zéros** (Z ≈ 0, contre N/3 chez Lai). C'est exactement l'échec mesuré dans `twist3.py` : la forme L₂ n'est pas petite.

## Théorème 7 (pôles d'ordre ≤ s : dimension exacte et plafond de Hankel) — ajouté le 28/11 au soir
**Cadre.** 𝒞_N^s : F(t) = Σ_{p=0}^{N} Σ_{r=1}^{s} c_{p,r}/(t+p)^r, s ≥ 2. On note [FP]_{p,j} = Σ_{r≥j} c_{p,r} P^{(r−j)}(−p)/(r−j)! le coefficient de (t+p)^{−j} dans FP. Le coefficient de Li_k(i) (2 ≤ k ≤ s+1) dans E_F(P) vaut −(k−1)·Σ_p (−i)^p [FP]_{p,k−1}.

**Conditions.** Sous la seule hypothèse ζ(3) = rπ³, tout Li_k(i) avec k ≠ 3 est un parasite (Re Li_k(i) ∈ ℚ·ζ(k), Im Li_k(i) = β(k), et l'un des deux n'est pas connu comme multiple rationnel de π^k). Être **admissible jusqu'au degré M** signifie donc, pour tout P de degré ≤ M :
- k ≠ 3 : Σ_{p pair} ε_p [FP]_{p,k−1} = 0 et Σ_{p impair} ε_p [FP]_{p,k−1} = 0 (2 conditions) ;
- k = 3 : Σ_{p impair} ε_p [FP]_{p,2} = 0 (coefficient réel, 1 condition).
Être **décroissante jusqu'au degré M** : Σ_p [FP]_{p,1} = 0 pour tout deg P ≤ M (F = O(t^{−M−2})).
Cela fait 2s conditions par polynôme P, soit 2s(M+1) au total, sur s(N+1) inconnues.

**Énoncé.** Soit m₋ = min(2n₀, 2n₂, n_o) et m₊ = max(2n₀, 2n₂, n_o). Alors
- si M + 1 ≤ m₋ : les 2s(M+1) conditions sont **linéairement indépendantes**, donc dim(admissible ∩ décroissante) = s(N+1) − 2s(M+1) ;
- si M + 1 ≥ m₊ : admissible ∩ décroissante = {0}.
Comme m₋ et m₊ valent N/2 + O(1), une F non nulle exige **M ≤ N/2 + O(1), donc K ≤ N/4 + O(1), quel que soit l'ordre s des pôles.** Pour ζ(3) seul (poids 1), le même décompte donne **au plus** (s−1)(M+1) conditions (elles ne sont pas toujours indépendantes : `calibrage.py` trouve K_max ≈ N pour s = 2 et 3). Le rapport des coûts est donc au moins 2s/(s−1) ≥ 2, et vaut 4 pour s = 2. [Précision du 28/11, 18 h 40]

*Preuve (dualité).* Le rang du système est la dimension de l'image de l'application linéaire Ψ qui envoie une famille de polynômes de degré ≤ M — un polynôme P_dec pour la décroissance, P_k^e et P_k^o (k ≠ 3) et P_3^o — sur le vecteur des coefficients de c_{p,r}. Regroupons par classe c = p mod 4 (ε_p = +1 pour c ∈ {0,1}, −1 pour c ∈ {2,3}). Le coefficient de c_{p,r} est
  Σ_{j=1}^{r} Q_{c,j}^{(r−j)}(−p)/(r−j)!,
avec Q_{c,1} = P_dec ± P_2^{e/o} (signe ε), Q_{c,2} = ±P_3^o pour c impair et 0 pour c pair, Q_{c,j} = ±P_{j+1}^{e/o} pour j ≥ 3.
- *Injectivité si M+1 ≤ m₋.* Supposons tous les coefficients nuls. Pour r = 1, 2 et c = 0 : H₀ := P_dec + P_2^e a un zéro double en chaque −p, p ≡ 0, soit 2n₀ > M conditions, donc H₀ = 0 ; de même H₂ := P_dec − P_2^e = 0. D'où P_dec = P_2^e = 0. Ensuite, pour r = 3, 4, … et p pair, P_4^e, P_5^e, … s'annulent tour à tour en n_e = n₀ + n₂ > M points, donc sont nuls. Pour p impair : r = 1 donne P_2^o = 0 en n_o > M points, donc P_2^o = 0 ; r = 2 donne alors P_3^o = 0 en n_o points ; et ainsi de suite. Tous les polynômes sont nuls.
- *Surjectivité si M+1 ≥ m₊.* On résout dans le même ordre : interpolation d'Hermite (valeur et dérivée) de H₀ sur la classe 0 (2n₀ ≤ M+1 conditions) et de H₂ sur la classe 2, puis interpolations de Lagrange successives de P_4^e, … (n_e ≤ 2·max(n₀,n₂) ≤ M+1 points), puis de P_2^o, P_3^o, … (n_o ≤ M+1 points). Toute donnée cible est atteinte, donc le rang vaut s(N+1). ∎

*Vérification exacte* (`obstruction_general.py`, log `logs/obstruction_general.log`) : la caractérisation est contrôlée contre le moteur `forms.py` (pôles d'ordre 3 et 4, parasites Li₄(i), Li₅(i)), et la formule de dimension est conforme dans **159 cas sur 159** (s ∈ {2, 3, 4}, N ∈ {8, 11, 14, 17, 21, 26}, tous les M hors de la zone de transition m₋ < M+1 < m₊, qui ne contient qu'une ou deux valeurs de M).

*Remarque sur la convention de décroissance.* Pour que Σ iᵐ (FP)′(m) ait un sens, FP = O(t⁻¹) suffit (F = O(t^{−M−1})), ce qui retire une condition. Cela décale les seuils d'au plus 1 et ne change pas la conclusion K ≤ N/4 + O(1).

## Observation 8 (moments symétriques) — vérification exacte dans les cas calculés ; borne asymptotique démontrée depuis le 29/11 (= Théorème 3.6 et Observation 3.7 de la note v0.8)
Les familles D et W utilisent F symétrique (F(−N−t) = σF(t)) et seulement les moments pairs P = (t + N/2)^{2j}, j ≤ L, d'où une matrice de Hankel de taille K = L/2 + 1, avec F = O(t^{−2L−2}). Le Théorème 7 (qui exige *tous* les P de degré ≤ M) ne s'applique pas tel quel.

**Observation (vérifiée exactement dans 30 cas : s ∈ {2,3,4}, N ∈ {16, 22, 24, 26, 32}, σ = ±1 ; étendue le 28/11 à N ∈ {14, 18, 20, 28, 30, 34, 36, 40} par `th8_etendu.py`, voir `logs/th8_etendu.log`).** Notons L_full le plus grand L pour lequel il existe une F admissible et décroissante ayant au moins un pôle impair. Dans tous les cas, **L_full ≤ n_o − 2**, donc K ≤ n_o/2 ≈ N/4 + 1. Au-delà, seules survivent des F **lacunaires** (pôles sur 2ℤ uniquement, c'est-à-dire la famille D), dans un espace de dimension ≤ N/3 qui décroît d'une unité par cran de L. Pour s = 3 ou 4 et σ convenable, cette queue lacunaire va jusqu'à L ≈ 3N/4.

*Esquisse de preuve pour la partie impaire.* Sous la symétrie, la fonctionnelle impaire de niveau j est soit identiquement nulle, soit double, selon le signe (−1)^{N/2−1+j}σ. Quand le niveau 1 est « actif », la dualité ci-dessus, avec des polynômes pairs en u = t + N/2 (donc des polynômes en x = u² de degré ≤ L), demande une interpolation d'Hermite en n_o/2 valeurs de x : elle est possible dès que L + 1 ≥ n_o (à une unité près quand N ≡ 2 mod 4, à cause du point central). Les données impaires sont alors forcées à 0. Le cas où seul le niveau 2 est actif n'est pas démontré, mais il est couvert par la vérification exacte. **[Précision du 29/11]** Ce cas est démontré depuis sous forme asymptotique (L ≤ N/2 + O(1), donc K ≤ N/4 + O(1), pour tout s) : `pistes_29-11/q4_symetrique/bilan_q4.md`, Théorème 3.6 de la note. Seule la valeur exacte L_full reste observée (Observation 3.7).

**Conséquence.** La symétrie n'achète que la queue lacunaire, celle de la famille D, avec sa perte d'un facteur 2 sur le nombre de pôles utiles. Le Corollaire 5 reste vrai pour les variantes symétriques : le régime de Lai (K ≈ N/2) n'est pas accessible avec des F non lacunaires.

## Portée, et ce qui n'est PAS démontré
- **Démontré :** dans les classes naturelles (une fonction à pondération mod 4 et pôles doubles, ou deux fonctions reliées par le twist), le **budget de paramètres** imposé par « coefficient commun + décroissance » rend le régime de Lai impossible ou vide de zéros, et force la lacunarité au-delà de K ≈ N/4.
- **Démontré depuis (Théorème 7) :** le plafond K ≤ N/4 + O(1) vaut pour des pôles d'ordre quelconque, parasites Li₄(i), Li₅(i), … compris. **Observé exactement (Observation 8), puis démontré asymptotiquement le 29/11 (Théorème 3.6 de la note) :** il vaut aussi pour les moments symétriques, hors F lacunaires.
- **Non démontré :** que cela implique Φ > 0, c'est-à-dire l'échec de toute preuve. **[Précision du 29/11]** Sous cette forme (« toute F »), l'énoncé est même faux : par Dirichlet, Φ est arbitrairement négatif dès N = 4 pour des F construites à partir des approximations de ζ(3) et π³. Il ne peut porter que sur des constructions sans oracle (designs) : voir note v0.6, remarque 6.1, et `pistes_29-11/q3_lacunaire/bilan_q3.md`. Le lien « budget → petitesse » repose sur l'analyse de point col ou de mesure d'équilibre. Il est vérifié numériquement (parties 1 à 6) mais pas prouvé. Le théorème n'exclut pas non plus des classes plus générales : **deux fonctionnelles indépendantes** qui partagent le coefficient de ζ(3) (la Proposition 6 ne traite que F₂ = twist(F₁)), poids périodiques de période > 4, sommes en plusieurs variables.
- **Bibliographie vérifiée le 28/11/2026.** Lai (arXiv:2610.06838) écrit explicitement que l'irrationalité de ζ(3)/π³ « remains open » et ne discute aucune obstruction. **[Précision 15/12]** OpenAI a annoncé le 12/12/2026 l'indépendance algébrique de π, ζ(3), ζ(5), …, qui entraîne la transcendance de ζ(3)/π³ (non relu ; voir la note v0.8, §2.2). Les énoncés de cette page n'en sont pas affectés ; leur intérêt porte désormais sur les mesures d'irrationalité effectives. Leibtag et al. (arXiv:2610.27799, survol) ne mentionnent ni π³ ni les sommes tordues par χ₋₄. Zudilin (arXiv:1804.09922) traite les β pairs par sommes sur les demi-entiers et signale des pertes de dénominateurs (d_{2n} au lieu de d_n) proches de notre phénomène, sans énoncé d'obstruction. La seule « preuve » trouvée de ζ(3)/π³ ∉ ℚ est celle de Carella (arXiv:1906.10618, math.GM, non arbitrée, sans méthode exposée dans le résumé) : elle n'est pas considérée comme établie. **Nous n'avons trouvé aucun énoncé d'obstruction du type des Théorèmes 4, 7 et 8.** Ce n'est pas une preuve de nouveauté : une recherche plus complète (MathSciNet, zbMATH, spécialistes) reste nécessaire avant publication.
- **Conséquence pratique :** une preuve de ζ(3)/π³ ∉ ℚ par déterminants de Hankel doit sortir de ces classes. Ce résultat élimine proprement toute une famille d'approches. C'est publiable comme note d'obstruction, sous réserve de vérifier qu'il n'est pas déjà connu.

## Calibrage (étape 1 du plan, 28/11/2026, 18 h 40) — `calibrage.py`, `logs/calibrage.log`
Même classe 𝒞_N^s, même code, trois cibles :

| taille max. K (s = 2 et s = 3) | N = 12 | N = 17 | N = 24 |
|---|---|---|---|
| ζ(3) seul (Σ (FP)′(m), cadre Apéry/Ball/Lai) | 13 | 18 | 25 |
| ζ(3)/π³ | 4 | 5 | 7 |
| Catalan G (Im E_F(P) ∈ ℚ + ℚG) | 3 | 4 | 6 |

- ζ(3) seul : K ≈ N, le régime de Lai (K = N/2) est dans la classe. Cohérent avec les preuves connues.
- **Catalan subit la même borne K ≤ N/4 + O(1)** (dimension exactement s(N+1) − 2s(M+1) ; caractérisation contrôlée avec forms.py). Comme G est désormais annoncé irrationnel (OpenAI, 24/09/2026) par une autre méthode, l'obstruction n'est **pas** contredite, mais elle décrit une limite de la classe à pondération mod 4, pas une difficulté propre à ζ(3)/π³. La note doit le dire.
- La preuve de Catalan sort de 𝒞_N par quatre portes : intégrales doubles de type Beukers (poids |t|/√(1−t²)) au lieu de sommes sur ℤ ; parasite ζ(2) tué ligne par ligne par contact de Taylor entre deux noyaux ; déterminant mixte de taille 48N ; non-annulation arithmétique (Frobenius, N premier). Marge très mince : −2,29084 contre −2,290939875.
- **Borne Catalan démontrée** (Prop. 4.1 de la note) par la même dualité que le Th. 3.3 : indépendance si M+1 ≤ min(n_e, n_o), espace nul si M+1 ≥ max(n_e, n_o).
- Fauzan (ζ(5)) sort de 𝒞_N : mesure positive en t = y², une seule constante.
- **Variante dépendant de r** (preuve par l'absurde où la construction dépend de r = ζ(3)/π³ supposé) : condition (B) remplacée par Σ_impairs ε[FP]_{p,2} − 3r Σ_pairs ε[FP]_{p,2} = 0. Même nombre de conditions ; vérifié exactement (266/266 conformes au Th. 7) ; démontré pour tout r hors d'un ensemble fini dépendant de (N, M) (semi-continuité du rang).

## Théorème 9 (classe de Fauzan, nœuds en quarts ; = Théorème 5.2 et Proposition 5.3 de la note LaTeX) — `fauzan_paire.py`, `logs/fauzan_paire.log`
Mesure positive de Fauzan–Prévost ν₃ : μ(1/(t+a²)) = a²ζ(3,a) − 1/(2a) − 1/2 ; ζ(3,1/4) = 28ζ(3) + π³, ζ(3,3/4) = 28ζ(3) − π³. Schéma affine en r : deux poids W₁, W₂ avec μ(t^e W₁) = a_e + b_e ζ(3), μ(t^e W₂) = a'_e + b_e π³ (e ≤ 2h−2) ; alors P(X) = det[a − X a'] vérifie P(ζ(3)/π³) = det[μ(t^{i+j}(W₁ − ρW₂))].
**Énoncé (démontré).** Si b ≢ 0, W₂ a au moins 2h pôles : h ≤ (nombre de nœuds)/2. Chez Fauzan : h = nombre de pôles.
*Preuve.* « Pas de ζ(3) dans W₂ » : Σ T_a ϱ_a x_a^e = 0 (T = 1 sur ℤ, 28 sur les quarts) pour e ≤ 2h−2 ; b_e = Σ S_a ϱ_a x_a^e (S = 0, ±1) ; b ≢ 0 ⇒ ϱ ≠ 0 ; mesure non nulle orthogonale aux polynômes de degré ≤ 2h−2 sur des points distincts ⇒ ≥ 2h points (Vandermonde). ∎ Borne atteinte (h entiers + h quarts : espace utile de dimension 1).
**Test (une famille, au bord de la borne, sans optimisation)** : marge +6,25 h² (h = 16) et +6,26 h² (h = 24) sans zéros, +12,1 h² avec zéros triples ; contrôle Fauzan ζ(3) : −1,42 h² (h = 20). Ne prouve pas l'échec de toute la classe. **Attente pour tout h (démontrée, Prop. 5.3 de la note)** : h entiers + h quarts, ϱ⁽²⁾ = 1/(T_a π_a), ϱ⁽¹⁾ = −1/(28 π_a) sur ℤ, 0 sur les quarts, avec π_a = Π_{b≠a}(x_a − x_b) ; b ≢ 0 par Vandermonde. Marges désormais **encadrées rigoureusement** (`certif.py`, arithmétique d'intervalles).

## Lemme 10 (réseau des quarts ; = Lemme 6.1 de la note v0, Lemme 5.4 de la v0.5 à la v0.7, Lemme 5.5 depuis la v0.7.1) — `o2_quarts.py`, `logs/o2_quarts.log`
L_J = ppcm{4v+1 : v < J} = Π p^{k_p}, k_p = max{k : c(p^k)p^k ≤ 4J−3}, c = 1 si p^k ≡ 1 (mod 4), 3 sinon ; log L_J = (8/3)J + o(J) (démontré, vérifié exactement jusqu'à J = 4000). Tous les réseaux ℤ, ℤ+1/4, ℤ+3/4 ensemble : 4J + o(J), contre J pour ℤ. **Borne supérieure seulement** : une borne inférieure valable pour toute forme (pas de compensation à la Zudilin) n'est pas démontrée.

La rédaction LaTeX de l'ensemble est dans `note/note_obstruction.tex` (PDF compilé : `note/note_obstruction.pdf`). **[Mis à jour le 15/12]** Version courante : `note/note_obstruction_v08.tex` et `.pdf` ; les versions précédentes sont des archives.

## Révision après la relecture critique (28/11/2026, soir)
Note réorganisée autour des résultats de comptage (titre : « Deux obstructions de comptage… »). Numérotation de cette révision (note v0, `note_obstruction.tex`) : réduction = Lemme 2.1 ; théorème principal = Th. 3.3 ; Catalan = Prop. 4.1 ; mesure = Lemme 5.1 (moments et μ(1/(t+a²)) démontrés via la formule de Hermite) ; Fauzan = Th. 5.2 ; atteinte = Prop. 5.3 ; quarts = Lemme 6.1. **[15/12]** Dans la v0.8, seuls changent : quarts = Lemme 5.5 (5.4 de la v0.5 à la v0.7) ; moments symétriques = Th. 3.6 et Obs. 3.7 ; nouvelles Prop. 2.2 (conséquences de l'indépendance algébrique) et Prop. 5.4 (schéma dual). Détail remarque par remarque : `note/reponse_rapport.md`.
