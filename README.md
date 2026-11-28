# ζ(3)/π³ ∉ ℚ ? — premières étapes (28/11/2026)

## En bref
1. **Réduction.** Il ne faut pas l'indépendance de 1, ζ(3), π³ (le niveau de Lai). Il suffit d'approximations rationnelles *simultanées* de ζ(3) et de π³ avec un **dénominateur commun**, chacune assez bonne pour prouver une irrationalité.
2. **Reformulation.** Li₃(i) = −(3/32)·ζ(3) + i·π³/32. ζ(3) et π³ sont donc les parties réelle et imaginaire d'un **seul** nombre. Le problème revient à approcher Li₃(i) par des éléments de ℚ(i) avec un coefficient dominant **réel**.
3. **Construction exacte trouvée (famille B).** Une série hypergéométrique pondérée par iᵐ fournit des formes exactement de ce type : 1 et ζ(3) d'un côté, 1 et π³ de l'autre, rapport des coefficients −1/3, sans aucune constante parasite.
4. **Mauvaise nouvelle.** Le bilan arithmétique reste très loin du compte : Q ≈ +14 par n, alors qu'il faut Q < 0 (Apéry est à −0,5). Aucun réglage classique ne comblera cet écart, il faut un mécanisme nouveau. Le candidat naturel est la méthode des déterminants de Hankel de Fauzan et Lai. Le §4 décrit précisément comment la brancher.

## 1. Lemme de réduction (démontré)
Soient qₙ, pₙ, p'ₙ ∈ ℤ avec Lₙ = qₙζ(3) − pₙ → 0, Mₙ = qₙπ³ − p'ₙ → 0, et Δₙ = pₙp'ₙ₊₁ − pₙ₊₁p'ₙ ≠ 0 pour une infinité de n. Alors ζ(3)/π³ ∉ ℚ.

*Preuve.* Si ζ(3) = (a/b)π³, alors bLₙ − aMₙ = ap'ₙ − bpₙ est un entier qui tend vers 0. Il est donc nul pour n ≥ N. On a alors apₙ' = bpₙ et ap'ₙ₊₁ = bpₙ₊₁, d'où Δₙ = 0, ce qui contredit l'hypothèse. ∎

(Avec des coefficients rationnels, on multiplie par le dénominateur commun Dₙ. La condition devient Q := lim (1/n)·log(Dₙ·max(|Lₙ|, |Mₙ|)) < 0. Remplacer π³ par −π³/3 ne change rien au problème.)

## 2. Ce que fait le code
`forms.py` prend une fonction rationnelle S(m) = Σ A_{p,s}/(m+p)^s et un poids w(m mod 4), et calcule **exactement** Σ_{m≥1} w(m)S(m) dans la base {1, log 2, π^k, ζ(impair), β(pair)}, avec β = L(·, χ₋₄). Le résultat est validé contre une sommation directe à 10⁻⁴⁰ près (`01_validation.py`).
La mesure Q est invariante par changement d'échelle : on prend la forme à coefficients entiers primitifs.

## 3. Résultats

| Construction | Ce qu'on obtient | Q mesuré |
|---|---|---|
| Référence : Ball = Apéry (ζ(3) seul) | 1, ζ(3) | −0,86 (n=60), tend vers −0,53 ✅ |
| **A.** pôles entiers, poids iᵗ (`03`) | coefficient de ζ(3) et de π³ commun **automatiquement**, mais parasites log 2, G, β(4) / π, π², π⁴ | ≈ +8 après élimination brute |
| **C.** pôles en 2ℤ (`04`) | un seul parasite (log 2 / π) | ≈ +11 à +12 après élimination |
| **B.** pôles en 4ℤ (`05`) | **structure parfaite :** Σ iᵐSₙ(m) = cₙLi₃(i) + ρₙ, avec ρₙ ∈ ℚ(i) | ≈ +14 |
| B′. même chose avec a = 3 (`06`, calibrage) | 1, Catalan / 1, π² (rapport −1/48) | ≈ +11 |

**Famille B, explicitement :** Sₙ(m) = (2m+4n) · Π_{k=1}^{Z} (m−k)(m+4n+k) / Π_{j=0}^{n} (m+4j)⁴, avec Z ≈ 2n.
- **Pourquoi elle est propre.** Les pôles sont en m ≡ 0 (mod 4), donc le coefficient de Li_s(i) est la somme des résidus, qui est **réelle**. La symétrie m → −4n−m annule les s pairs, et la décroissance annule s = 1.
- **Pourquoi elle échoue.** Les pôles s'étalent sur une longueur 4n, alors que la contrainte de degré (a = 4, pour éviter ζ(5)) n'autorise qu'environ 2n zéros. En plus, les sommes partielles vont jusqu'à 4n, ce qui donne des dénominateurs d'environ e^{12n}.
- **Familles A et C.** La structure est bonne, mais tuer les parasites par combinaison linéaire fait exploser les coefficients.

## 4. Prochaines étapes, par ordre de priorité
1. **Brancher le déterminant de Hankel sur la famille B, version Lai.**
   - Supposer ζ(3) = (a/b)π³.
   - Considérer alors la fonctionnelle **réelle** ℒ(P) = Σ_m w(m)Sₙ(m)P(m), de poids w = (−b, −3a, b, 3a) sur m ≡ 0, 1, 2, 3 (mod 4).
   - Sous l'hypothèse, ℒ prend des valeurs **rationnelles** sur les polynômes en x = (m+2n)² (il faut réduire Z pour laisser la place au degré de UᵢUⱼ). C'est exactement l'élimination du lemme, mais à l'intérieur du déterminant.
   - Il reste à montrer que J = det ℒ(UᵢUⱼ) est non nul et que |J| × dénominateurs < 1. Lai suit exactement ce schéma pour 1, ζ(3), ζ(4), et Fischler–Lai–Sprang–Zudilin utilisent les mêmes ℒ(UᵢUⱼ).
   - **Obstacle principal :** w n'est pas positif, donc pas de positivité « gratuite » à la Fauzan. La non-annulation devra venir d'ailleurs (restrictions de rang, comme chez Lai).
2. **Calibrer sur Catalan d'abord.** B′ donne la même structure pour G et π². Si le déterminant de Hankel ne suffit même pas là, inutile d'insister sur ζ(3)/π³.
3. **Valuations p-adiques de la famille B.** Les dénominateurs réels peuvent être bien plus petits que e^{12n} (effet « lemme arithmétique de Zudilin »). C'est à mesurer prime par prime sur plusieurs intervalles de p.
4. **Vérifier la non-dégénérescence Δₙ ≠ 0** numériquement sur les familles retenues.

## Fichiers
`forms.py` (le moteur), puis les scripts `01` à `06`, chacun lançable indépendamment : `python 05_famille_B_pas4.py 4 1 8,16,24`. Il faut `pip install sympy mpmath`.

---

# Partie 2 — Méthode de Hankel (28/11/2026, suite)

## Le dispositif (`hankel.py`)
- **Fonctionnelle.** On pose ℒ(P) = Σ iᵐ Sₙ(m) P(x), avec x = (m+2n)². x est symétrique, donc chaque ℒ(xᵏ) garde la structure exacte c·Li_s(i) + ρ.
- **Hypothèse.** Sous ζ(3) = rπ³, la combinaison Re + 3r·Im élimine ζ(3) et π³. Le déterminant det(Re ρᵢ₊ⱼ + 3r·Im ρᵢ₊ⱼ), pour 0 ≤ i, j < K, est alors un **polynôme P(r) à coefficients rationnels, de degré K**. C'est exactement le schéma de Fauzan, avec θ* = ζ(3)/π³.
- **Critère de contradiction.** Il faut Φ := log(dénominateur exact de P) + log|P(θ*)| → −∞ : en pratique Φ/n² < 0 en régime K ∝ n. Le dénominateur est calculé **exactement** : toutes les économies « de rang » (Lai) sont déjà incluses.
- **Tests sur la même machine :** ζ(3) seul, Catalan seul, Catalan/π², et ζ(3)/π³.

## Résultats

| Test | Base K=1 (Φ/n) | Hankel, K grand (Φ/n²) | Verdict |
|---|---|---|---|
| **Contrôle** : Apéry/Ball, ζ(3) (`hankel_apery.py`) | −1,25 | **−1,03** | ✅ l'amplificateur fonctionne |
| **Sauvetage** : Apéry *sans aucun zéro* (Z=0, `rescue.py`) | **+2,3** (échoue) | **−0,94** | ✅ Hankel sauve une base qui échoue |
| Famille B, ζ(3) seul | ≈ +5 | ≈ +1,3 | ❌ |
| Famille B, Catalan | ≈ +10 | ≈ +3,0 | ❌ |
| Famille B, Catalan/π² (le test) | ≈ +11 | ≈ +3,4 | ❌ |
| Famille B, **ζ(3)/π³** | ≈ +13,6 | ≈ +4,7 | ❌ |
| **Famille D** (nouvelle, `famille_D.py`), **ζ(3)/π³** | ≈ +7,7 | **≈ +1,4** (K ≈ n/4) | ❌, mais 3× moins loin |

(n va jusqu'à 28-32. Les tendances sont stables, mais ce ne sont pas des asymptotiques prouvées.)

## Ce qu'on apprend
1. **Hankel est un vrai amplificateur.** Sur la famille d'Apéry volontairement affaiblie, il transforme une base qui échoue (+2,3 par n) en succès quadratique (−0,94 par n²). C'est cohérent avec Fauzan, dont les formes de base pour ζ(5) échouaient elles aussi.
2. **Mais il ne sauve pas tout.** Nos familles « propres » pour ζ(3)/π³ échouent trop fortement. Le diagnostic (`diag.py`) montre que le déterminant décroît aussi vite que chez Apéry. Ce sont les **dénominateurs** qui sont 3 à 4 fois trop gros, à cause du réseau impair (mod 4) qu'il faut parcourir pour faire apparaître π³ : les sommes partielles vont jusqu'à 2n ou 4n au lieu de n.
3. **Famille D (nouvelle) : astuce de la dérivée.** On place des pôles en 2ℤ (les phases sont réelles) et on prend S = T′ : une dérivée n'a aucun résidu simple, donc log 2 et π disparaissent d'eux-mêmes. On obtient des formes exactement en {1, ζ(3)} / {1, π³}, de rapport −1/3, à l'échelle arithmétique 2n au lieu de 4n. C'est la meilleure construction à ce jour : +1,4 par n².

## Prochaines étapes
1. **Trouver le seuil de sauvetage.** Jusqu'à quel Φ/n de base Hankel sauve-t-il la famille d'Apéry ? On l'a vu marcher à +2,3. Il faut pousser l'affaiblissement plus loin (pôles d'ordre 3, facteurs parasites) pour repérer où ça casse. Cela donne la cible chiffrée pour la famille D, aujourd'hui à +7,7.
2. **Faire baisser la base de la famille D :** zéros simples sur une partie et doubles ailleurs, ordre des pôles 4, autre variable x, poids des pôles différents selon la classe mod 4.
3. **Lattice p-adique de Fauzan.** Le dénominateur exact de P est intrinsèque *pour la fonctionnelle choisie*. Le seul vrai levier est de changer de fonctionnelle, par exemple une fonctionnelle en deux variables ou une fonctionnelle multiple.

---

# Partie 3 — Tentatives supplémentaires et diagnostic (28/11/2026)

## Recherche : comment Lai obtient 1, ζ(3), ζ(4) (arXiv:2610.06838)
- **Construction.** Rₙ(t) = (t−2n)³₂ₙ/(t)²₆ₙ₊₁ : pôles **doubles** sur 6n+1 points, zéros **triples** en t = 1…2n. La fonctionnelle est −3a·Σ(RP)′ + b·Σ(RP)″, et le déterminant de Hankel est de taille 3n.
- **L'astuce.** Σ(RP)′ et Σ(RP)″ ont le **même** coefficient S = Σ (coefficients des pôles doubles) devant ζ(3) et devant ζ(4). Sous l'hypothèse aζ(3) + bζ(4) = c, la combinaison devient rationnelle. C'est notre lemme du dénominateur commun, réalisé par des dérivées d'ordres différents.
- **Les marges.** Arithmétique ≥ −30,83 n², analytique ≤ −31,61 n² : marge de 0,78 n² seulement. La non-annulation passe par des premiers q ≡ 1 (mod 9).
- **ζ(3)/π² est irrationnel** parce que 1, ζ(2), ζ(3) sont linéairement indépendants (formalisation Lean de Q. Tang). ζ(3)/π³ reste ouvert d'après Lai.
- **Catalan.** La preuve de Zhi-Wei Sun (arXiv:2609.04176, math.GM) est contestée par une note de Wachs (2609.22339). Lai cite par ailleurs une formalisation Lean d'OpenAI. Le statut est à vérifier avant de s'appuyer dessus.

## Famille L (« à la Lai », `famille_L.py`)
On prend F = Π (m−k)³ / Π (m+s·j)², et la fonctionnelle Σ w(m)(FP)′(m).
- **s = 1, w = 1 (contrôle ζ(3)) :** Φ/n² ≈ **−19,5** (avec N = 6n). ✅ Très fort.
- **s = 4, w = iᵐ :** les formes sont exactement de la forme −2S·Li₃(i) + ρ, **sans symétrie nécessaire**, avec coefficient commun pour ζ(3) et π³. ✅ Structure. Mais Φ/n² ≈ **+131** pour ζ(3)/π³ (et +45 pour ζ(3) seul avec cette famille). ❌
- **Diagnostic.** La décroissance est la même dans les deux cas (log|P|/n² entre −90 et −120). Seuls les dénominateurs changent : environ 67 n² pour s = 1, contre 227 n² pour s = 4. Cela correspond exactement au passage de d_N³ à d_{4N}³ par ligne.

## Famille D, variantes (`famille_D2.py`)
J'ai fait varier l'ordre des pôles (2 à 5) et la multiplicité des zéros (2 ou 3). Les cas propres donnent au mieux Φ/n² ≈ +0,57 (a = 2), mais seulement à K = 2, c'est-à-dire en régime linéaire : Hankel n'y aide plus. Dès que a ≥ 4, Li₅(i) apparaît et pollue les formes (ζ(5), π⁵).

## L'obstruction identifiée (énoncé heuristique, non démontré)
**Coefficient commun pour ζ(3) et π³ ⇔ phases réelles ⇔ pôles sur 4ℤ, ou sur 2ℤ avec une symétrie.**
Dans les deux cas, les pôles occupent 2 à 4 fois plus de place que dans les constructions pour ζ(3) seul, pour le même budget de degré. Les sommes partielles du caractère χ₋₄ montent alors jusqu'à 2N ou 4N, et les dénominateurs passent de e^{3N} à e^{6N}, voire e^{12N}. La décroissance analytique, elle, ne s'améliore pas. Le déterminant de Hankel ne compense pas ce facteur.
Une autre voie, utiliser la mesure de transcendance de π, échoue aussi : il faudrait une décroissance en e^{−n⁴} (critère de Gelfond), alors que la méthode donne e^{−n²}.

## Pistes restantes, par ordre de priorité
1. **Changer de réseau d'évaluation plutôt que de pôles.** Il faudrait obtenir π³ à partir de sommes sur ℤ + 1/2 dont les sommes partielles ne dépassent pas N. C'est l'idée des « twists by half » de Zudilin et de Sprang, à adapter au caractère χ₋₄ plutôt qu'à des combinaisons de ζ.
2. **Intégrales multiples (Beukers, Rhin–Viola) pour Li₃(i)** au lieu de séries hypergéométriques. Leur arithmétique est différente et pourrait éviter le facteur 4.
3. **Viser 1, ζ(3), β(3) en dimension 3 à la Lai,** avec deux fonctionnelles différentes plutôt que Re/Im d'une même série. Il faudrait trouver deux familles, l'une pour ζ(3) à l'échelle N, l'autre pour β(3) à l'échelle N, qui partagent le coefficient S. C'est le cœur ouvert du problème.

---

# Partie 4 — Point d'étape à 30 minutes (28/11/2026, 08:51)

## Piste 1 : pôles sur tous les entiers + correcteur Q (`famille_Q.py`)
- **Nouveau, ce qui marche.** On peut obtenir des formes **exactement** en {1, ζ(3)} / {1, π³}, de rapport −1/3, **à l'échelle arithmétique N** : les pôles sont sur tous les entiers 0…N, ce qui évite le facteur 2 à 4 des familles B/D/L. L'astuce est un polynôme correcteur Q, solution d'un système linéaire de type récurrence. Ce système tue, pour chaque moment de Hankel, le coefficient de Li₂(i) et la partie imaginaire de celui de Li₃(i).
- **Le prix.** Q doit être de degré ≈ 6K, ce qui mange le budget de zéros. Et dès qu'on ajoute des zéros, la hauteur de Q explose : log h(q) jusqu'à 1000.
- **Résultat sans zéros (Z = 0).** Φ/N ≈ +2,9 à +3,1 en base, et Φ/N² ≈ +0,1 à +0,6, qui croît avec K. ❌ Mais c'est la première construction propre à l'échelle N.
- **Fausse alerte, documentée.** Un essai où l'on choisit la combinaison du noyau par LLL a donné Φ = −47 (N = 20, K = 1). **C'est un artefact.** LLL utilisait la valeur numérique de ζ(3)/π³, donc il fabriquait simplement une bonne approximation diophantienne du nombre lui-même, ce qui est possible pour n'importe quel réel. Le choix de la combinaison doit reposer sur un critère analytique indépendant de θ* : par exemple des zéros imposés, ou la minimisation de max|F| sur un contour.

## Pistes 2 (twists by half) et 3 (intégrales de Beukers pour Li₃(i)) : pas encore commencées.

## Piste 1, suite (08:53 → 09:08) — `famille_Q2.py`
- **Choix honnête.** Le choix dans le noyau se fait maintenant par LLL sur la **taille analytique** Σₖ Σₘ ((F·mᵏ)′(m))², qui ne dépend pas de θ*. Zéros doubles (μ = 2).
- **Imposer des zéros aggrave les choses :** Φ/N passe de +2,9 à +6,4 quand Z va de 0 à 12. Les conditions anti-parasites forcent un correcteur Q qui défait la petitesse.
- **Sans zéros mais avec plus de liberté (Z = 0, extra = 14) :** **Φ/N ≈ +1,86 en base (N = 20)**, et +2,3 pour N = 30. C'est la meilleure base obtenue pour ζ(3)/π³, du même ordre que la base d'Apéry affaiblie (+2,3) que Hankel avait sauvée.
- **Mais Hankel n'en profite pas :** Φ/N² ≈ +0,27 à +0,34 (K = 2), en hausse avec K. Chaque moment supplémentaire impose 3 conditions, soit environ 6K de degré. La matrice de Hankel ne peut donc pas grandir sans tout détruire.

## Diagnostic de la piste 1
Le problème n'est plus l'échelle arithmétique, qui est réglée : on est bien à l'échelle N. Le problème est le **coût en degré des conditions imposées moment par moment**. Il faut une fonction F qui satisfasse ces conditions **pour tous les polynômes P à la fois, par construction**. De façon équivalente, les « parties polaires tordues » de F doivent décroître très vite à l'infini :
- W_E(t) = Σ_{p pair} (−1)^{p/2}[a_{p,1}/(t+p) + a_{p,2}/(t+p)²] = O(t^{−M}),
- de même pour la partie impaire W_O, et pour W_I = Σ_{p impair} ±a_{p,2}/(t+p).
C'est un problème d'approximation de Padé simultanée à **quatre classes modulo 4**. C'est ce problème qu'il faut résoudre de façon explicite, avec des coefficients binomiaux, et non par un système linéaire brut.

---

# Partie 5 — Épuisement des pistes actuelles (28/11/2026, ~09:25)

## Piste 1 : partager S à l'échelle N — **structure résolue, petitesse non** (`twist_pp.py`, `twist2.py`, `twist3.py`)
- **Construction tordue (nouvelle).**
  - F₂ := twist(F₁) = Σ_q (−1)^q · (partie polaire de F₁ en −q).
  - L₁(P) = Σ_{m≥1} (F₁P)′(m) donne des formes en {1, ζ(3)}.
  - L₂(P) = Σ_{k≥0} (−1)^k (Π[F₂P])′(k+½) donne des formes en {1, π³}.
  - **Pour tout P**, le rapport des coefficients vaut exactement 1/4. Le parasite de Catalan s'annule par construction, puisque Σ Res(F₁P) = 0. Les pôles sont sur tous les entiers (échelle N), sans symétrie et sans condition par moment. ✅
  - Sous ζ(3) = rπ³, L₁ − 4r·L₂ est rationnel : c'est exactement le cadre de Lai.
- **Mais L₂ n'est pas petit.** log|L₂|/N vaut entre −1 et −3, contre −5 pour L₁. Résultat : Φ/N ≈ +7 en base, Φ/N² ≈ +0,8 à +1,3 avec Hankel. Imposer la petitesse de F₂ par des conditions linéaires fait exploser les formes (Φ/N ≈ +22 à +34).
- **Pourquoi.** F₁ est petite parce que ses parties polaires se compensent. Le twist (−1)^q détruit cette compensation. Pour que F₁ et twist(F₁) soient petites toutes les deux, il faut, de façon heuristique, que les sous-sommes de pôles pairs et impairs soient chacune contrôlées. Cela revient à une structure **lacunaire**, avec la même perte de budget de zéros (facteur 2 à 4) que les familles B, D et L.

## Piste 2 : twists par quart à la Zudilin, Sprang et FSZ (`twist.py`)
Le Ball–Rivoal en t, évalué en t = m/4 avec poids iᵐ, a une structure propre (a = 4) mais donne Φ/n ≈ +13 à +15. Je n'observe **aucun** gain arithmétique de type « lemme de Fischler–Sprang–Zudilin » : les dénominateurs exacts sont mesurés. Avec a ≥ 6, ζ(5) et ζ(7) apparaissent comme parasites. ❌

## Piste 3 : intégrales de Beukers pour Li₃(i)
∫∫ −log(xy) Pₙ(x)Pₙ(y)/(1−i·xy) se développe en Σ_k i^k Rₙ(k), avec Rₙ à pôles entiers. C'est **exactement la famille A**, avec ses parasites log 2, G et β(4). La version en x⁴y⁴ redonne la famille B (lacunaire). Il n'y a pas d'arithmétique nouvelle, c'est l'équivalence classique séries ↔ intégrales. ❌

## Bilan d'ensemble
1. **Ce qui est démontré ou exact.** Le lemme de réduction. Six familles de formes exactes (B, D, L, Q, twist, twist+zéros) en {1, ζ(3)} / {1, π³}, avec un coefficient commun. La construction tordue fonctionne pour tous les moments et à l'échelle N.
2. **Ce qui est mesuré.** Hankel amplifie bien (contrôles Apéry et Lai), et sauve des bases qui échouent légèrement. Notre meilleur résultat pour ζ(3)/π³ : Φ/N ≈ +1,86 en base (famille Q, sans Hankel efficace) et Φ/n² ≈ +0,6 à +1,4 avec Hankel (familles D et twist). Toujours positif.
3. **L'obstacle (heuristique robuste, non démontrée).** *Coefficient commun + petitesse sur les deux réseaux (entiers pour ζ(3), demi-entiers pour β(3)) ⇒ structure effectivement lacunaire ⇒ budget de zéros divisé par 2 à 4 à échelle arithmétique fixée.* Hankel ne compense pas ce facteur dans les régimes testés.
4. **Ce qu'il faudrait pour aller plus loin** (au-delà des pistes actuelles) :
   - une **idée analytique nouvelle** : une fonction G petite aux entiers dont le twist est petit aux demi-entiers, par exemple via une représentation intégrale où le twist correspond à une rotation du contour ;
   - ou bien **démontrer l'obstruction**. Ce serait en soi un petit résultat publiable : une borne inférieure sur Φ pour toute construction de ce type.

---

# Partie 6 — « Rotation de contour » (28/11/2026, ~09:35)

## Le dictionnaire (démontré, élémentaire)
- **Représentation intégrale.** Pour F à pôles doubles en 0…−N, F(t) = ∫₀¹ x^{t−1}(−A(x) log x + B(x)) dx, où A = Σ a_p x^p et B = Σ α_p x^p portent les données polaires.
- **Le twist est une rotation.** Le twist (−1)^p correspond **exactement** à x → −x : c'est la rotation du rayon d'intégration annoncée.
- **Ce que deviennent les conditions.** La condition « pas de parasite Li₂(i), phase réelle, pour tous les moments » devient une condition de **Padé simultané en deux points**. Il faut −A log x + B = O((x−1)^D) (décroissance), et la partie impaire tournée −A_impair(ix) log x + B_impair(ix) = O((x−1)^{M_w}). Algébriquement, cela revient à des divisibilités par (1+x²)^L des polynômes de données polaires.
- **Le cas lacunaire comme cas particulier.** A et B pairs (pôles pairs seulement, la famille D) satisfont la condition trivialement. La famille W ci-dessous explore *tout* le reste.

## Famille W (`famille_W.py`)
- **La structure est parfaite.** Pôles sur tous les entiers (échelle N), symétrie, dérivée, et la condition de Padé imposée **une seule fois**. On obtient {1, ζ(3)} / {1, π³}, de rapport −1/3, pour tous les moments symétriques. ✅
- **Les mesures :**
  - forme seule (K = 1) : Φ/N entre +4,4 et +6, à comparer au contrôle de Lai pour ζ(3) seul, +0,7 ;
  - avec Hankel (K = 2 à 4) : Φ/N² ≈ +0,54, +0,85, +1,07, +1,49, qui **s'aggrave** avec K. ❌
- **Lecture.** La famille W contient la famille D comme sous-cas, et elle ne fait pas mieux. Les parties impaires autorisées par la condition de Padé n'apportent aucun gain de petitesse. La condition de rotation consomme exactement la liberté qu'elle libère.

## Conclusion des parties 1 à 6
Les cinq manières indépendantes d'obtenir le coefficient commun aboutissent au même verdict :
- pôles lacunaires (B, L) ;
- symétrie sur 2ℤ (D) ;
- correcteur par moment (Q) ;
- twist (F₂ = twist F₁) ;
- Padé tourné (W).

Les formes exactes existent toujours. La petitesse se paie toujours par une perte d'un facteur 2 à 4 sur le budget de zéros ou de décroissance, et Hankel n'amplifie que lorsque la base est déjà proche du seuil (Lai : +0,7 par N). Nous ne descendons jamais sous environ +1,9 par N.

**Conjecture d'obstruction (énoncé de travail).** Pour toute famille de formes rationnelles Lₙ = Aₙ + Bₙζ(3), Mₙ = A′ₙ − (Bₙ/3)π³ issue d'une fonction rationnelle à N pôles (pondération mod 4), on aurait liminf (1/N) log(Dₙ max(|Lₙ|, |Mₙ|)) ≥ c > 0. Démontrer ou réfuter cet énoncé (par exemple par une analyse de point col du problème de Padé en deux points 1 et i) est la prochaine étape naturelle.


