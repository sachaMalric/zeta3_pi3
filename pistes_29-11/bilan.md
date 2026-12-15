# Pistes restantes pour ζ(3)/π³ : inventaire et premiers résultats (29/11/2026)

Ce dossier fait suite à la note v0.5, qui n'est pas modifiée. Chaque résultat porte une étiquette :

- **[démontré]** : il y a une preuve complète ici, ou c'est un corollaire direct d'un énoncé démontré de la note ;
- **[certifié]** : calcul exact sur ℚ, ou encadrement rigoureux ;
- **[observé]** : évaluation numérique ou calcul sur un nombre fini de paramètres, sans preuve.

Scripts (lancer depuis ce dossier ; `p1_mixte_comptage.py` importe `calibrage.py` du dossier parent) :

| Script | Piste | Journal |
|---|---|---|
| `p2_caracteres.py` | Q2 (nœuds en tiers) | `logs/p2_caracteres.log` |
| `p1_mixte_comptage.py` | Q1 (déterminant mixte, classe 𝒞_N) | `logs/p1_mixte_comptage.log` |
| `p1_mixte_fauzan.py` | Q1 (déterminant mixte, classe de Fauzan) | `logs/p1_mixte_fauzan.log` |
| `p5_quarts_padique.py` (+ `fq.py`, copie de `zeta3_pistes/fq.py`) | Q5 (dénominateurs sur les quarts) | `logs/p5_quarts_padique.log` |

---

## 1. Inventaire et classement

« Chances » veut dire : chances d'obtenir un énoncé net, utile à la note ou à la suite. Aucune de ces pistes n'a de chance réaliste, à court terme, de prouver ζ(3)/π³ ∉ ℚ.

| # | Piste | Chances | Coût | État au 29/11 |
|---|---|---|---|---|
| Q2 | Autres nœuds (tiers, etc.) | élevées | faible | **résolue** (§2) |
| Q1 | Déterminant mixte, volet comptage | élevées | faible | **faite** (§3) |
| Q5 | Compensations p-adiques sur les quarts | moyennes | moyen | **premier test** (§4) |
| Q1' | Déterminant mixte, volet petitesse | faibles à moyennes | élevé | non commencée |
| Q3 | « budget ⇒ Φ > 0 », cas lacunaire | moyennes (énoncé partiel) | élevé (problème d'équilibre) | non commencée |
| Q4 | Moments symétriques, niveau 2 seul | moyennes | moyen | non commencée, impact faible |
| L | Deux fonctionnelles différentes à la Lai (1, ζ(3), β(3)) | faibles | très élevé | cœur ouvert (README, piste 3) |
| C | Statut de la preuve de Catalan | — | faible | **à vérifier** (§5) |

Deux pistes sont **fermées** et ne sont pas à reprendre :

- **Constructions dépendant de r de façon non affine.** La remarque 4.2 de la note les règle.
- **Viser ζ(3,¼)/ζ(3,¾).** Ce quotient vaut (28x+1)/(28x−1) avec x = ζ(3)/π³. Le problème est donc le même, sous une autre forme.

---

## 2. Q2 : les nœuds en tiers ne servent pas, et les quarts sont optimaux

### Proposition P2.1 [démontré]
Pour x ∈ ℚ \ ℤ, posons g(x) = cos(πx)/sin³(πx). Alors :

(a) ζ(3,x) − ζ(3,1−x) = π³ g(x) ;

(b) soit y = Σ c_x g(x), une combinaison finie à coefficients rationnels. Si y ∈ ℚ, alors y ne dépend que des nœuds x dont le dénominateur réduit f′ est divisible par 4. Plus précisément, y est égal à sa projection sur la composante χ₋₄ :
y = Σ c_x · φ(4f)⁻¹ Σ_{c ∈ (ℤ/4f)^×} χ₋₄(c) g(cx).
En particulier, une combinaison de nœuds de dénominateurs 3, 5, 6, 7, … ne fournit **jamais** π³ avec un coefficient rationnel non nul.

*Preuve.* (a) On dérive deux fois ψ(1−x) − ψ(x) = π cot(πx), et on utilise ζ(3,x) = −ψ″(x)/2.

(b) Posons z = e^{iπx}. Alors g(x) = −4i(z+z⁻¹)/(z−z⁻¹)³ appartient à L = ℚ(ζ_{4f}), qui contient i. Pour σ_c ∈ Gal(L/ℚ), on a σ_c(i) = χ₋₄(c)·i, donc σ_c(g(x)) = χ₋₄(c)·g(cx). Si y ∈ ℚ, y est égal à la moyenne de ses conjugués, ce qui donne la formule. Comme g est 1-périodique, g(cx) ne dépend que de c mod f′. Si 4 ∤ f′, le lemme chinois fournit c ≡ 1 (mod f′) avec χ₋₄(c) = −1. La multiplication par ce c permute (ℤ/4f)^×, laisse g(c·x) inchangé et change le signe de χ₋₄, donc la somme intérieure est nulle. ∎

**[certifié/observé]** Vérification dans `p2_caracteres.py` :
- l'identité (a) tient à 10⁻⁵⁸ près ;
- pour tous les f ≤ 24, la composante est non nulle exactement quand 4 | f′ (0 désaccord sur 23 modules) ;
- les valeurs sont identifiées comme rationnelles : 2 pour f = 4, 8 et 2 pour f = 8, 28 pour f = 12, etc. ;
- PSLQ ne trouve aucune relation 1 = Σ c_a g(a/f) pour f ∈ {3, 5, 6, 7, 9, 10, 15}, et en trouve pour f = 4, 8, 12 (par exemple 56 = g(1/12) + g(5/12)).

**Conséquence pour les tiers.** On a ζ(3,⅓) − ζ(3,⅔) = π³·4/(3√3). Les tiers mènent donc à ζ(3)/(√3·π³), c'est-à-dire à un quotient de L(3,χ₋₃) par ζ(3). C'est un autre problème, qui n'implique pas le nôtre.

### Proposition P2.2 [démontré, avec le même statut que le lemme 5.4 de la note v0.5, lemme 5.5 dans la v0.8]
Prenons un réseau de nœuds j + r/f′ avec 4 | f′.

(a) **Pas de condition supplémentaire seulement pour f′ = 4.** Les seuls caractères modulo f′ sont 1 et χ₋₄ si et seulement si φ(f′) = 2, donc f′ = 4. Pour tout autre f′, il apparaît :
- des constantes paires L(3,ψ), ψ ≠ 1, qui sont de nouveaux parasites ;
- des composantes impaires non rationnelles (√2·π³ pour f′ = 8, par exemple), qu'il faut annuler par P2.1.

Chacun de ces termes impose des conditions linéaires de plus.

(b) **Coût naturel.** Le coût naturel d'une classe j + 1/f′ est log ppcm{f′v + 1 : v < J} = c(f′)·J + o(J), avec c(f′) = (f′/φ(f′))·Σ_{1≤u<f′, (u,f′)=1} 1/u. On a c(4) = 8/3, qui est la valeur du lemme 5.4 (v0.5 ; lemme 5.5 dans la v0.8). Pour tout f′ ≠ 4 divisible par 4, c(f′) > 8/3. Voici l'argument :
- si 3 ∤ f′ et 5 ∤ f′, les unités 1, 3, 5 donnent c ≥ 2(1 + 1/3 + 1/5) > 8/3 ;
- si 5 | f′, alors f′/φ(f′) ≥ 5/2, donc c ≥ (5/2)(4/3) ;
- si 3 | f′, alors f′/φ(f′) ≥ 3, donc c ≥ 3.

*Preuve de la formule.* p^k divise un f′v + 1 ≤ f′J si et seulement si m·p^k ≤ f′J, où m ∈ [1, f′) vérifie m ≡ p^{−k} (mod f′). Le terme k = 1, combiné au théorème des nombres premiers dans les progressions arithmétiques, donne c(f′)·J. ∎

**[observé]** Valeurs mesurées pour J = 20 000 : 2,662 (f′ = 4), 3,352 (8), 4,298 (12), 4,036 (16), 4,661 (20), 5,003 (24). Elles sont conformes à la formule.

**Réponse à Q2.** Le caractère χ₋₄ est imposé (P2.1), et le réseau des quarts est le seul sans parasite supplémentaire et le moins coûteux (P2.2). Il n'existe donc pas d'autre choix de nœuds rationnels à essayer. Cela pourrait devenir une remarque de la note v0.6, à la place de la question 2.

---

## 3. Q1 : le déterminant mixte, volet comptage

On appelle déterminant mixte Δ = det[ℓ_i(t^j)]_{0≤i,j<K}, où chaque ligne i a sa propre construction : F_i dans 𝒞_N, ou un couple de poids (W₁ⁱ, W₂ⁱ) dans la classe de Fauzan. Dans un Hankel, au contraire, ℓ_i = ℓ(t^i ·). Chaque ligne n'a alors besoin d'être admissible que jusqu'au degré K−1, au lieu de 2K−2. En contrepartie, il faut K lignes indépendantes.

### Proposition P1.1 (classe 𝒞_N^s) [démontré : corollaire du théorème 3.3]
Supposons qu'un déterminant mixte de taille K ait ses lignes issues de F_i admissibles et décroissantes jusqu'au degré K−1, linéairement indépendantes. Alors K ≤ s(N+1)/(2s+1) + O(1), pour ζ(3)/π³ comme pour Catalan. Pour ζ(3) seul, le calcul exact donne N + 1 dans tous les cas testés [certifié pour ces N].

*Preuve.* Il faut dim V(N,s,K−1) ≥ K. Par le théorème 3.3, dim V = s(N+1) − 2sK tant que K ≤ m₋ ≈ N/2, et V = 0 au-delà de m₊. ∎

**[certifié]** Le maximum exact (rangs exacts) de `p1_mixte_comptage.py` coïncide avec ⌊s(N+1)/(2s+1)⌋ dans les 8 cas suivants :

| | N = 8 | 12 | 16 | 20 |
|---|---|---|---|---|
| s = 2 | 3 | 5 | 6 | 8 |
| s = 3 | 3 | 5 | 7 | 9 |

Hankel donne 3, 4, 5, 6. ζ(3) seul donne N + 1 dans les deux cas. La non-annulation de Δ n'est **pas** vérifiée : ce sont des bornes.

**Lecture.** Le déterminant mixte fait passer la taille de N/4 à environ 0,4N (s = 2), et au plus N/2. L'écart avec ζ(3) passe donc de 4 à (2s+1)/s ∈ ]2 ; 2,5]. L'obstruction est atténuée mais ne disparaît pas, et elle reste **identique pour Catalan**.

### Proposition P1.2 (classe de Fauzan, nœuds entiers et quarts) [démontré]
Pour un déterminant mixte de taille h dont les lignes portent la partie transcendante (vecteurs b = (b_e)_{e<h} linéairement indépendants), il faut |A| ≥ 2h nœuds. C'est exactement la borne du théorème 5.2 pour Hankel.

*Preuve.* Le vecteur b est une fonction linéaire des seuls résidus ϱ² de W₂. Ces résidus vivent dans le noyau des h conditions « pas de ζ(3) dans W₂ », qui est de dimension |A| − h (Vandermonde, T_a ≠ 0). Avoir h vecteurs b indépendants impose donc |A| − h ≥ h. ∎

**[certifié]** Pour m entiers et m quarts, m ≤ 12, le h maximal est m, pour Hankel comme pour le mixte (`p1_mixte_fauzan.py`).

**Réponse partielle à Q1.** Le déterminant mixte, au sens « une construction par ligne », ne gagne **rien** dans la classe de Fauzan et gagne un facteur ≈ 1,6 dans 𝒞_N. Ni l'un ni l'autre ne sépare ζ(3)/π³ de Catalan. Ce qu'il reste à comprendre de la preuve de Catalan n'est donc pas un problème de comptage : ce sont la petitesse et l'arithmétique, ou une représentation hors de ces deux classes.

---

## 4. Q5 : les compensations p-adiques sur les quarts [observé]

Le test porte sur le Hankel de Fauzan (fq.py) avec un seul réseau de quarts (cible ζ(3,¼)), comparé au même schéma sur les entiers. Le polynôme P(X) est calculé exactement, puis le dénominateur D et le contenu g sont décomposés premier par premier. Valeurs en unités de h² :

| (K, N, r), h | réseau | p ≤ K (net) | p ≡ 1 (4), K < p ≤ 4K | p ≡ 3 (4), K < p ≤ 4K/3 | p ≡ 3 (4), 4K/3 < p ≤ 4K | total |
|---|---|---|---|---|---|---|
| (24, 4, 4), 20 | entiers | −0,17 (contenu 0,91) | +0,03 | +0,02 | 0 | −0,12 |
| (24, 4, 4), 20 | quarts | +1,89 (contenu 0,19) | +2,00 | +0,03 | 0 | +3,92 |
| (28, 4, 4), 24 | entiers | +0,06 (contenu 0,72) | +0,05 | +0,04 | 0 | +0,14 |
| (28, 4, 4), 24 | quarts | +1,63 (contenu 0,12) | +2,16 | +0,14 | 0 | +3,93 |

Ce qu'on observe :

1. **Aucun premier p ≡ 3 (4) de ]4K/3, 4K] n'apparaît.** C'est conforme au lemme 5.4(1) de la v0.5 (lemme 5.5(1) dans la v0.8).
2. **Les nouveaux premiers p ≡ 1 (4) coûtent environ 2 h², sans aucune compensation** : le contenu y est nul.
3. **Les petits premiers perdent leur compensation.** Sur les entiers, le contenu enlève environ 0,7 à 0,9 h². Sur les quarts, il n'enlève que 0,1 à 0,2 h².

Le surcoût d'environ +4 h² se décompose donc à peu près en deux moitiés égales : nouveaux premiers d'un côté, perte de la compensation habituelle de l'autre. C'est un indice, pas une preuve, contre l'existence d'un phénomène de type Zudilin qui sauverait les quarts dans ce schéma. Une suite naturelle serait d'expliquer pourquoi le contenu disparaît sur les petits premiers (valuation p-adique des ζ(3,a) partiels sur 4ℤ+1).

---

## 5. Point à vérifier : le statut de Catalan

L'argument central de la note (« Catalan subit la même borne, donc l'obstruction décrit la méthode ») suppose que G est démontré irrationnel. La note cite la preuve OpenAI du 24/09/2026 (formalisation Lean). Je n'ai pas pu lire ce texte d'ici.

Je signale en revanche une **autre** preuve annoncée, différente de celle d'OpenAI :
- Z.-W. Sun, *Catalan's constant is irrational*, arXiv:2609.04176. Elle procède par queues pondérées, avec une matrice de rang et un déterminant qui mêle puissances, binômes et queues.
- D. Wachs, arXiv:2609.22339, la juge **incomplète** : une erreur dans le lemme de rang, réparable selon lui ; des marges numériques de +1,5 à +1,8 B² au lieu de −0,01 B² ; un terme 2-adique oublié.

Avant d'envoyer la note, il faut s'assurer qu'elle cite la bonne preuve, et que celle-ci est vérifiée (la formalisation Lean d'OpenAI le serait). C'est rapide, et c'est important pour la section 4.

---

## 6. Suite proposée

1. **Q3 dans le cas lacunaire.** C'est la piste la plus utile pour la note : c'est elle qui transformerait l'obstruction de comptage en obstruction de petitesse. Elle est longue (asymptotique par point col ou problème d'équilibre à la Brown/Carreira).
2. **Q1', la petitesse d'un déterminant mixte dans 𝒞_N.** C'est maintenant la seule classe où le mixte gagne quelque chose. Le test : construire K ≈ 0,4N lignes indépendantes et mesurer Φ. Coût moyen, puisque les briques existent (`calibrage.py`, `forms.py`).
3. **Q5, explication du contenu perdu.** Coût moyen.
4. **Q4.** Seulement si la note doit être complétée sur ce point.

---

## 7. Mise à jour du 29/11 : Q3 traitée

Voir [q3_lacunaire/bilan_q3.md](q3_lacunaire/bilan_q3.md).

- **Q3 telle que posée est fausse [démontré].** Par le théorème de Dirichlet, Φ est arbitrairement négatif dès N = 4 si l'on autorise des F construites à partir des approximations de ζ(3) et π³. La question doit être reformulée pour les constructions « sans oracle », c'est-à-dire les designs.
- **Designs lacunaires [observé, heuristique du col confirmée].** La forme tordue ne décroît que comme e^{−0,54N}, contre e^{−3,5N} pour Apéry, et les dénominateurs valent environ e^{3,9N}. On obtient Φ/N ≈ +3,3 à +4,6 ; le contrôle Apéry donne −0,86 avec le même moteur.

---

## 8. Mise à jour du 29/11, après-midi

- **Note v0.6** (`../note/note_obstruction_v06.tex` et `.pdf`). Nouvelle remarque 6.1 (Dirichlet), question 3 reformulée « sans oracle », renvoi dans l'encadré des limites, ligne ajoutée au tableau de reproductibilité. La v0.5 est intacte.
- **Q4, démontrée sous forme asymptotique.** Voir [q4_symetrique/bilan_q4.md](q4_symetrique/bilan_q4.md). Dans le cas « niveau 2 seul », toute F ayant un pôle impair vérifie L ≤ N/2 + O(1), donc K ≤ N/4 + O(1), pour tout s. L'observation 3.6 devient un théorème asymptotique, et seule la valeur exacte reste observée. Celle-ci, L_full ≈ s(N+1)/(2(s+1)), est exactement le comptage naïf, à démontrer par l'indépendance des familles.
- **Q1′ (petitesse d'un déterminant mixte) : non testée, et peu prometteuse.** Sans structure de Gram (mesure positive, Hankel), rien ne force |Δ| à être plus petit que le produit des formes. Un déterminant mixte générique fait alors au mieux K fois le Φ d'une forme seule, qui est déjà positif. Il faudrait une structure particulière (différences finies, comme chez Sun, ou contact de Taylor, comme chez OpenAI), donc une construction nouvelle, pas un test.
- **Q5 (explication de la perte de contenu sur les quarts) : non faite.** Une piste à vérifier : sur les entiers, les produits ∏(a_j² − a_k²) = ∏(j−k)(j+k) se recombinent en coefficients binomiaux entiers ; sur les quarts, (j−k)(2(j+k)−3)/2 fait apparaître des produits d'impairs en progression, sans cette intégralité.

---

## 9. Mise à jour du 06/12/2026 : Q5 puis Q3

- **Q5** (voir [q5_quarts/bilan_q5.md](q5_quarts/bilan_q5.md)). Le surcoût d'environ 4 h² sur les quarts se répartit ainsi : environ 2 h² de nouveaux premiers p ≡ 1 (4) ; environ 1,1 à 1,3 h² pour p = 2 ; environ 0,5 à 0,7 h² de petits premiers impairs, poste qui diminue avec h. La part 2-adique vient de l'identité a_j² − a_k² = (j−k)(2j+2k−3)/2 [démontré] : environ log 2 · h² asymptotiquement [heuristique confirmée par la mesure], et ce coût ne peut pas être éliminé par un changement d'échelle.
- **Q3** (voir `q3_lacunaire/bilan_q3.md`, §5). Pour s ≥ 4, Li₅(i) n'est plus tué par l'antisymétrie. Le Hankel sur les designs lacunaires reste à environ +2,6 à +3,8 par K et par N, contre −0,7 à −1,3 pour Apéry. Les dénominateurs valent environ 3,9 N, dont 0,75 N pour p = 2, et tous les premiers de ]N/2, N] apparaissent avec la valuation maximale. Il reste à démontrer la méthode du col et la minoration des dénominateurs.
- **Q3, suite (06/12).** Le lemme Q3.2 est démontré : pour p dans ]N/2, N], v_p(D) = s+1 si et seulement si p ne divise pas une somme de queue T_p. Il est vérifié dans 95 cas sur 95. La proposition Q3.3 en déduit Φ/N ≥ 3δ/2 − c > 0, sous deux hypothèses : la méthode du col (H1) et une densité suffisante des p qui ne divisent pas T_p (H2). Voir `q3_lacunaire/bilan_q3.md`, §6.
- **(H2), 06/12.** Forme fermée et réduction de T_p modulo p démontrées ; δ = 1 à une exception près sur 4 044 premiers jusqu’à N = 40 002 [certifié]. (H2) reste non démontrée en général (§7 de `q3_lacunaire/bilan_q3.md`).
- **(H1) et (H2), 06/12, suite.** (H1) : un seul col compte. Le schéma de preuve est complet, et l'accord avec le calcul exact est total (pente −5/2, phase Im Ψ(w₁), 85 valeurs de N). (H2) est réduite exactement à « p ∤ S(N−p) » pour une suite universelle S, mais elle reste ouverte pour tout N : c'est un problème de grands facteurs premiers. Contournement proposé : la part 2-adique des dénominateurs (≈ 0,75N > 0,54N). Voir `q3_lacunaire/bilan_q3.md`, §8.
- **Piste 2-adique, 06/12.** Une formule exacte donne −v₂(q) = N + 6 + 4s₂(L) − 2s₂(n) − v₂(T), où T est une somme binomiale entière explicite. On observe v₂(T) ≤ 19 jusqu'à N = 3202, d'où une part 2-adique ≥ 0,692N > 0,54N. (H2) est ainsi remplacée par v₂(T) = o(N), une hypothèse combinatoire bien plus accessible. Lacune trouvée : il faut aussi qu'aucun premier impair ne divise les trois numérateurs (observé, G = 1), et la preuve de Q3.3 l'utilisait implicitement. Voir `q3_lacunaire/bilan_q3.md`, §9.
- **v₂(T), 06/12, suite.** v₂(T) suit une règle binaire exacte : chaque chiffre de L ajoute +1, +2, 0 ou une valeur négative selon les derniers chiffres (observé pour L < 520). On en tire v₂(T) ≤ 2 log₂ N, égalité pour L = 2^r − 1, ce qui est bien plus que nécessaire. Le mécanisme ressemble à une congruence de type Lucas, qu'on démontrerait par les congruences de Jacobsthal ; la preuve n'est pas faite. Voir `q3_lacunaire/bilan_q3.md`, §10.
- **Fin de la cascade Q3, 06/12.**
  - T n'a pas de forme close (grands facteurs premiers). La règle binaire de v₂(T) relève de l'automaticité des diagonales (Rowland–Yassawi), mais une borne uniforme demande une congruence de Lucas raffinée, non faite.
  - (H3) est de même nature que (H2) ; on vérifie G = 1 jusqu'à N = 382.
  - Conclusion : l'échec est certifié pour chaque N testé, et asymptotique sous (H1) et des hypothèses arithmétiques explicites.

  Voir `q3_lacunaire/bilan_q3.md`, §11.
