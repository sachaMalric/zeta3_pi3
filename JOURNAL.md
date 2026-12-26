# Journal de recherche sur ζ(3)/π³

> Ce fichier était le `README.md` du dépôt jusqu'au 26/12/2026. Quand un script, un bilan ou une ancienne version de la note cite « le README » et une de ses parties, il s'agit de ce journal. Les lettres d'accompagnement qu'il mentionne (`note/lettre_professeurs*.md`) ne sont plus dans le dépôt.
>
> **Avertissement.** Ce fichier est en grande partie un **journal historique** (parties datées, conservées avec leurs corrections). Pour les énoncés mathématiques, la numérotation et les notations définitives, se reporter à la dernière version de la note, **`note/note_obstruction_v09.pdf`** ; les versions antérieures (`note_obstruction.pdf` = v0, puis v05, v06, v07, v071, v08) sont des archives non modifiées. Changements de numérotation de la v0.9 : voir `RELECTURE_v09.md` (lemme des quarts = lemme 5.7 en v0.9).
>
> **Correspondance des numéros** (numérotation de la note v0.8). obstruction.md / journal → note : Théorème 7 = Théorème 3.3 ; Observation 8 (moments symétriques) = Théorème 3.6 pour la borne asymptotique K ≤ N/4 + O(1), **démontrée depuis le 29/11** (`pistes_29-11/q4_symetrique/`), et Observation 3.7 pour la valeur exacte du seuil, qui reste observée ; Théorème 9 = Théorème 5.2 et Proposition 5.3 ; Lemme 10 = Lemme 5.5 (Lemme 6.1 dans la note v0 `note_obstruction.pdf`, Lemme 5.4 de la v0.5 à la v0.7).
>
> **Deux conventions pour N.** Dans la note et dans les énoncés théoriques (`obstruction.md`, `obstruction_general.py`, `calibrage.py`, `th8_etendu.py`), **N est la borne des indices de pôles** : pôles possibles en 0, −1, …, −N (N + 1 emplacements, certains éventuellement inoccupés). Dans le journal expérimental (familles A, B, C, D, L, Q, Q2, W, twists, tableau unifié ci-dessous), **N est l'échelle arithmétique** : le plus grand entier qui apparaît dans les sommes partielles, qui fixe les dénominateurs. Les deux coïncident quand les pôles occupent 0..N sans dilatation ; ils diffèrent pour les familles à pôles sur 2ℤ ou 4ℤ.

## État au 15/12/2026 (à lire en premier)
- **Note v0.8** : `note/note_obstruction_v08.tex` et `.pdf` (16 pages), lettre `note/lettre_professeurs_v08.md`. Elle reprend la v0.7.1 (Carella, Davidson–Raja, schéma dual, proposition 5.4) et ajoute le §2.2 : le 12/12/2026, OpenAI a annoncé l'indépendance algébrique de π, ζ(3), ζ(5), … (dépôt `openai/math`, commit 2c4c41bc2, formalisation Lean, statut de relecture « unchecked »). Sous la seule hypothèse « π et ζ(3) algébriquement indépendants sur ℚ », ζ(3)/π³ est irrationnel et même transcendant ; preuves détaillées dans `note/corollaire_independance.pdf`. Cette preuve ne donne **aucune mesure d'irrationalité** : la note est recentrée sur la question des constructions effectives.
- **Pistes en cours** : voir `PISTES_EN_COURS.md`.
- **Note v0.9 (26/12)** : relecture critique de la v0.8 par quatre lecteurs (des instances de Claude), remarques revérifiées. Une erreur d'énoncé corrigée (moments symétriques : les F à pôles sur 2ℤ atteignent K ≈ 3N/8 pour s ≥ 3), borne exacte ⌊N/4⌋+1 du théorème A, rôle de la décroissance (facteur 2 sur 4), preuve complète du théorème 3.6, écriture formelle au §5, observation de rang du schéma dual, test de Catalan dans la classe de Fauzan, contexte OpenAI au conditionnel (compilation de Sutherland, exposant 2 des périodes de courbes). Détail dans `RELECTURE_v09.md`.
- **Corrections du 15/12** : liste complète dans `CORRECTIONS_v08.md`. Tous les scripts ont été relancés (`run_all.py` et scripts des pistes) : les journaux sont identiques aux précédents, aux dates et durées près.

## État du dossier au 28/11/2026, 18 h
Les parties 1 à 6 ci-dessous sont le **journal chronologique** de la matinée, conservé tel quel à quelques corrections près (marquées **[Correction 28/11 soir]**). Ce résumé les remplace pour l'état actuel.

1. **Réduction (démontrée, §1).** Il suffit d'approximations simultanées de ζ(3) et π³ à dénominateur commun, avec Q < 0. Li₃(i) = −(3/32)ζ(3) + iπ³/32 permet de les obtenir par une seule somme pondérée par iᵐ.
2. **Constructions.** Neuf familles donnent des formes **exactes** en {1, ζ(3)} / {1, π³} à coefficient commun (A après élimination, B, C, D, L, Q, Q2, W, twist). Aucune n'atteint Φ < 0.
3. **Meilleure base (forme seule, K = 1), choix honnête :** famille Q2, **Φ/N ≈ +2,25 (N = 20) et +2,40 (N = 30)**. L'ancien chiffre +1,86 venait d'une sélection qui utilisait la valeur de ζ(3)/π³ (corrigé, voir §Corrections).
4. **Hankel n'aide dans aucune famille pour ζ(3)/π³.** Pour chacune, Φ est minimal en K = 1 et croît avec K. Il aide en revanche fortement pour ζ(3) seul (contrôles Apéry et Lai).
5. **Seuil de sauvetage mesuré (`rescue_seuil.py`).** Contre une perte purement arithmétique uniforme, Hankel sauve une base d'Apéry jusqu'à **Φ/N ≈ +3,0** (n = 20 et 24, sans zéros). Les bases pour ζ(3)/π³ se situent entre +2,25 et +8 : celles qui sont sous ce seuil (Q, Q2, L) échouent quand même, à cause du coût en degré des conditions imposées moment par moment, que ce modèle ne couvre pas.
6. **Obstruction (le résultat principal, `obstruction.md`).** Pour une fonction à N pôles d'ordre ≤ s et la pondération iᵐ, le coefficient commun coûte **2s conditions par moment au lieu de s − 1**. C'est **démontré** pour tout s (Théorème 7, qui contient la formule 2N + 2 − 4(M+1) pour s = 2), et cela force **K ≤ N/4 + O(1)**. Pour les moments symétriques, la même borne est **vérifiée exactement** hors fonctions lacunaires (Observation 8). **[Précision du 29/11 : la borne asymptotique est démontrée depuis (Théorème 3.6 de la note, `pistes_29-11/q4_symetrique/`) ; seule la valeur exacte du seuil reste observée.]** Le régime de Lai (K ≈ N/2) est donc inaccessible dans ces classes.
7. **Ce qui reste ouvert :** deux fonctionnelles indépendantes partageant le coefficient de ζ(3) (hors de portée de l'obstruction), et le passage « budget de paramètres ⇒ Φ > 0 » (non démontré). **[Précision du 29/11]** Ce passage n'a de sens que pour les constructions sans oracle : par le théorème de Dirichlet, des F admissibles construites à partir des approximations de ζ(3) et π³ donnent Φ arbitrairement négatif dès N = 4 (note v0.6, remarque 6.1 ; `pistes_29-11/q3_lacunaire/`).

### Tableau unifié (toutes familles, même normalisation)
**N = échelle arithmétique** : plus grand entier u qui apparaît dans les sommes partielles Σ_{u≤p} w(u)u^{−s}, c'est-à-dire le plus grand pôle dans la variable de sommation. C'est lui qui fixe les dénominateurs (d_N³). Φ = log(dénominateur exact) + log|forme ou déterminant| (logarithme népérien) ; il faut Φ → −∞.

| Famille | Nombre | N (échelle) | Base K = 1 : Φ/N | Hankel | Log |
|---|---|---|---|---|---|
| Apéry/Ball, Z = n (contrôle) | ζ(3) | n | −1,25 (n = 24) | −1,07·N² (K = n) ✅ | `rescue_n24`, `hankel_apery` |
| Apéry sans zéros, Z = 0 (contrôle) | ζ(3) | n | +1,94 (n = 24) | −0,99·N² (K = n) ✅ | `rescue_n24` |
| L, s = 1, à la Lai (contrôle) | ζ(3) | 6n | — | −0,54·N² (n = 3, K = 3n) ✅ | `famille_L_s1` |
| **Q2** (pôles 0..N, correcteur, choix analytique) | ζ(3)/π³ | N | **+2,25 (N = 20), +2,40 (N = 30)** | K = 2 : +0,34·N², +0,27·N² ; pire que K = 1 ❌ | `famille_Q2` |
| L, s = 4 (pôles sur 4ℤ) | ζ(3)/π³ | 4·6n = 24n | +2,6 à +2,8 (n = 2 à 4) | K = 12 : +0,23·N² ; pire que K = 1 ❌ | `famille_L_s4_K1`, `famille_L_s4` |
| Q (correcteur, sans zéros) | ζ(3)/π³ | N | +2,9 (N = 20), +3,1 (N = 30) | K = 2 : +0,35·N², +0,27·N² ❌ | `famille_Q` |
| B (pôles sur 4ℤ) | ζ(3)/π³ | 4n | +3,4 (n = 24) | Φ croît avec K (+0,29·N² à K = n) ❌ | `hankel_z3pi3` |
| Twist par quart (Ball–Rivoal en m/4) | ζ(3)/π³ | 4n | +3,7 (n = 14) | — | `twist` |
| D (dérivée, pôles sur 2ℤ) | ζ(3)/π³ | 2n | +3,9 (n = 24) | Φ croît avec K (+0,53·N² à K = n/2) ❌ | `famille_D` |
| Twist F₂ = twist(F₁), sans condition | ζ(3)/π³ | N pôles ; 2N pour L₂ (demi-entiers) | +7,8 à +9,0 par N pôles, soit +3,9 à +4,5 par 2N | K = 3, 4 : +0,7 à +1,1·N² ❌ | `twist3` |
| C (pôles sur 2ℤ, élimination) | ζ(3)/π³ | 2n | +5,3 (n = 20) | — | `04_famille_C` |
| W (Padé tourné) | ζ(3)/π³ | N | +5,8 (N = 24), +6,8 (N = 32) | K = 2, 3 : +0,65 à +0,97·N² ❌ | `famille_W` |
| A (pôles entiers, élimination) | ζ(3)/π³ | n | +7,9 (n = 28) | — | `03_famille_A` |
| Twist avec petitesse imposée | ζ(3)/π³ | N | +28 à +37 | K = 2 : +2,5·N² ❌ | `twist2` |

Lecture : « pire que K = 1 » signifie que Φ (non normalisé) est plus grand à K = 2 qu'à K = 1. Tous les logs sont dans `logs/` et se régénèrent par `python run_all.py`.

## Révision après la relecture critique (28/11/2026, soir)
- `note/note_obstruction.tex` réécrite autour des deux résultats de comptage (Th. 3.3, Prop. 4.1, Th. 5.2, Prop. 5.3), avec normalisation explicite du coefficient commun (facteur −3), N défini comme borne des indices, portée limitée aux moments monomiaux, preuve de surjectivité détaillée, borne Catalan démontrée, mesure de Fauzan–Prévost définie et formule μ(1/(t+a²)) démontrée, numérique en annexe avec son statut, références classiques ajoutées.
- `certif.py` (nouveau) : encadrement rigoureux de ζ(3) (série d'Apéry alternée) et de π, évaluation de Horner en intervalles. `fauzan_paire.py` l'utilise : les marges du tableau A de la note sont certifiées.
- Tableau « remarque → modification » : `note/reponse_rapport.md`.

## Étapes vers la note pour les professeurs (28/11/2026, 18 h 45)
Plan suivi : Claude Doc « ζ(3)/π³ — étapes avant le document pour tes professeurs ». Résultat : **`note/note_obstruction.pdf`** (8 pages, LaTeX, en français) et **`note/lettre_professeurs.md`** (brouillon de lettre d'accompagnement).
1. **Calibrage (`calibrage.py`).** Dans la classe 𝒞_N^s, ζ(3) seul permet K ≈ N (cohérent avec Apéry et Lai). **Catalan subit exactement la même borne K ≤ N/4 + O(1) que ζ(3)/π³.** Comme G est annoncé irrationnel par une autre méthode (OpenAI, déterminant mixte), l'obstruction n'est pas contredite, mais elle décrit une limite de la classe, pas une difficulté propre à ζ(3)/π³. La note le dit explicitement. La variante où la construction dépend de r = ζ(3)/π³ supposé donne les mêmes dimensions (266/266).
2. **Observation 8 (moments symétriques)** : vérification étendue à 48 cas supplémentaires (`th8_etendu.py`) ; toujours énoncé comme observation (le cas « niveau 2 seul » n'est pas démontré).
3. **Classe de Fauzan (`fauzan_paire.py`, `fauzan_mixte.py`).** Nouveau théorème démontré : avec nœuds entiers et en quarts, le schéma à coefficient commun impose h ≤ (nombre de nœuds)/2, contre h = nombre de pôles chez Fauzan. Test d'une famille au bord de la borne : marge +6,3 h² (contrôle ζ(3) : −1,42 h²).
4. **Réseau des quarts (`o2_quarts.py`).** Lemme démontré : log ppcm{4v+1 : v < J} = (8/3)J + o(J). C'est une borne supérieure ; la borne inférieure pour toute forme reste ouverte.
5. **Déterminant mixte** : non testé, décrit comme piste ouverte. **Bibliographie** : revérifiée par recherche web ; zbMATH et MathSciNet n'étaient pas accessibles.

## Corrections du 28/11 au soir (liste complète)
1. **Normalisations.** Les anciens chiffres Φ/n² divisaient par le paramètre n de chaque famille, alors que N vaut n, 2n, 4n ou 24n selon la famille. Exemples : « famille L, +131 par n² » vaut +0,23 par N² ; « famille D, +1,4 par n² » vaut environ +0,35 par N². Le tableau ci-dessus remplace toutes les comparaisons.
2. **Hankel pour la famille B.** L'ancien tableau de la Partie 2 juxtaposait Φ/n (K = 1) et Φ/n² (K grand), ce qui suggérait une amélioration (13,6 → 4,7). En réalité Φ croît avec K : Hankel aggrave les choses.
3. **Sélection dépendant de θ*.** `famille_Q2.py`, `famille_W.py` et `twist2.py` gardaient, parmi les vecteurs LLL, celui qui minimisait Φ calculé en ζ(3)/π³. Ils gardent maintenant le vecteur de plus petite norme analytique (`selection.py`). L'ancien comportement reste disponible avec `--oracle`, pour comparaison. Effet mesuré : Q2 (N = 20, K = 1) passe de +1,86 à **+2,25** ; Q2 (N = 30) de +2,31 à +2,40 ; W et twist2 changent de moins de 0,2. `famille_Q_lll.py` (artefact documenté) porte maintenant un avertissement en tête.
4. **Sauvetage d'Apéry.** La base sans zéros vaut **+1,92 à +1,94 par n** (n = 20 et 24 : `logs/rescue_n20.log`, `logs/rescue_n24.log`), et non +2,3. Le seuil de sauvetage est désormais mesuré (`rescue_seuil.py`).
5. **Conclusion de la Partie 6.** « Hankel n'amplifie que si la base est proche du seuil (+0,7) » est contredit par le sauvetage d'Apéry à +1,9. L'explication correcte est le coût en degré des conditions par moment (Partie 4), formalisé par le Théorème 7.
6. **« Exactement d_{4N}³ » (Partie 3).** Le rapport mesuré des dénominateurs est 227/67 ≈ 3,4, pas 4.
7. **Catalan.** La docstring de `hankel.py` disait « prouvé 2026 ». La preuve de Sun (arXiv:2609.04176, math.GM) est contestée par Wachs (arXiv:2609.22339), qui la juge incomplète sans rien conclure sur G. Lai mentionne par ailleurs une formalisation Lean d'OpenAI. Le statut reste à confirmer. **[Précision du 29/11, confirmée le 15/12]** La note cite la preuve d'OpenAI du 24/09/2026 (prépublication et formalisation Lean, dépôt `openai/math`), distincte de celle de Sun ; c'est elle qui sert de calibrage (section 4 de la note).
8. **Twist : échelle arithmétique.** La forme L₂ est une somme sur les demi-entiers : en variable m = 2t, ses pôles vont jusqu'à 2N et ses dénominateurs sont les impairs ≤ 2N + 1. Elle n'est donc pas « à l'échelle N » au sens des dénominateurs, contrairement à ce qu'affirme la Partie 5.
9. **Dépendances.** `fpylll` (et `cysignals`) est nécessaire pour quatre scripts : voir `requirements.txt`.

## Travaux du 28/11 au soir
- **Théorème 7 et Observation 8** (`obstruction.md`, vérifiés par `obstruction_general.py`) : voir le point 6 du résumé.
- **Seuil de sauvetage** (`rescue_seuil.py`) : si l'on divise toutes les entrées de Hankel par e^{cN}, Φ_K augmente exactement de cNK. Le seuil c* = max_K(−Φ_K/(NK)) vaut 1,1 à 1,9 selon le nombre de zéros, et le seuil de base correspondant atteint **+3,0 par N** au mieux (Z = 0, n = 20 et 24).
- **Valuations p-adiques, famille B** (`padique_B.py`) : comme le dénominateur est calculé exactement, tout gain « à la Zudilin » est déjà inclus dans Φ ; cette mesure ne peut donc pas changer le verdict. Seule la tranche de premiers ]n, 2n] montre v_p = 2 au lieu de 3 (gain ≈ 1,2/n, alors qu'il faudrait ≈ 14/n). Le découpage par premier dépend de la normalisation : le contrôle sur Apéry est inclus.
- **Non-dégénérescence Δₙ ≠ 0** (`delta_check.py`) : exactement non nul pour toutes les paires consécutives testées des familles B, D, L (s = 4) et twist. Le rapport p′ₙ/pₙ tend vers π³/ζ(3), comme attendu. Pour Hankel, P(θ*) ≠ 0 dans tous les calculs.
- **Bibliographie** : voir la fin de `obstruction.md`. Lai (arXiv:2610.06838) écrit que ζ(3)/π³ « remains open ». Aucune obstruction du type des Théorèmes 4, 7 et 8 n'a été trouvée dans les sources consultées, ce qui ne prouve pas la nouveauté.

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
`forms.py` (le moteur), puis les scripts `01` à `06`, chacun lançable indépendamment : `python 05_famille_B_pas4.py 4 1 8,16,24`.
**[Mis à jour 28/11 soir]** Installation : `pip install -r requirements.txt` (sympy, mpmath, fpylll, cysignals ; sous Windows, fpylll passe plus facilement par conda ou WSL). Tous les résultats se régénèrent par `python run_all.py` (un log par commande dans `logs/`, avec la commande exacte en en-tête ; `python run_all.py --list` affiche les commandes). Les anciens logs de la matinée sont conservés à la racine (`calib.log`, `z3pi3.log`, `famille_D2.log`, `famille_L4.log`).
**Historique git.** [Mis à jour le 28/11/2026, nuit] L'historique de référence est celui du dépôt GitHub (`git log` pour la liste à jour des commits). Le fichier `historique_git.bundle` n'est **pas** versionné (il est exclu par `.gitignore`) : c'était un moyen de transport ponctuel vers l'ordinateur, sans objet une fois le dépôt publié. Le dossier `_originaux_28-11-matin/` (copie des fichiers du matin) n'est pas non plus versionné.
**Fichiers ajoutés après ce journal :** `PISTES_EN_COURS.md`, `CORRECTIONS_v08.md`, les dossiers `pistes_29-11/` et `pistes_15-12/` (chacun avec ses bilans et journaux), `calibrage.py`, `th8_etendu.py`, `o2_quarts.py`, `fauzan_mixte.py`, `fauzan_paire.py`, `certif.py`, et le dossier `note/` (notes LaTeX et PDF v0 à v0.8, lettres, réponses aux relectures, `corollaire_independance`). `run_all.py` régénère tous les journaux de `logs/`.
Nouveaux fichiers : `selection.py` (choix sans θ*), `obstruction_general.py` (Théorème 7 et Observation 8), `rescue_seuil.py`, `padique_B.py`, `delta_check.py`, `famille_L_K1.py`, `run_all.py`, `requirements.txt`.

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
| **Sauvetage** : Apéry *sans aucun zéro* (Z=0, `rescue.py`) | **+1,9** (échoue) **[Correction 28/11 soir : +1,92 à +1,94 mesuré, pas +2,3]** | **−0,99 à −1,01** | ✅ Hankel sauve une base qui échoue |
| Famille B, ζ(3) seul | ≈ +5 | ≈ +1,3 | ❌ |
| Famille B, Catalan | ≈ +10 | ≈ +3,0 | ❌ |
| Famille B, Catalan/π² (le test) | ≈ +11 | ≈ +3,4 | ❌ |
| Famille B, **ζ(3)/π³** | ≈ +13,6 | ≈ +4,7 | ❌ |
| **Famille D** (nouvelle, `famille_D.py`), **ζ(3)/π³** | ≈ +7,7 | **≈ +1,4** (K ≈ n/4) | ❌, mais 3× moins loin |

(n va jusqu'à 28-32. Les tendances sont stables, mais ce ne sont pas des asymptotiques prouvées.)

**[Correction 28/11 soir]** Les deux colonnes ne sont pas comparables (Φ/n contre Φ/n²) et n n'a pas le même sens d'une famille à l'autre. Pour les familles B et D, Φ est en fait **minimal en K = 1** et croît avec K : Hankel n'améliore rien. Voir le tableau unifié en tête du fichier.

## Ce qu'on apprend
1. **Hankel est un vrai amplificateur.** Sur la famille d'Apéry volontairement affaiblie, il transforme une base qui échoue (+1,9 par n **[corrigé, était +2,3]**) en succès quadratique (−0,94 par n² **[Correction 15/12 : −0,99 à −1,10 par n² selon n = 24 à 12, `logs/rescue_n*.log` ; la valeur −0,94 ne figure dans aucun journal]**). C'est cohérent avec Fauzan, dont les formes de base pour ζ(5) échouaient elles aussi.
2. **Mais il ne sauve pas tout.** Nos familles « propres » pour ζ(3)/π³ échouent trop fortement. Le diagnostic (`diag.py`) montre que le déterminant décroît aussi vite que chez Apéry. Ce sont les **dénominateurs** qui sont 3 à 4 fois trop gros, à cause du réseau impair (mod 4) qu'il faut parcourir pour faire apparaître π³ : les sommes partielles vont jusqu'à 2n ou 4n au lieu de n.
3. **Famille D (nouvelle) : astuce de la dérivée.** On place des pôles en 2ℤ (les phases sont réelles) et on prend S = T′ : une dérivée n'a aucun résidu simple, donc log 2 et π disparaissent d'eux-mêmes. On obtient des formes exactement en {1, ζ(3)} / {1, π³}, de rapport −1/3, à l'échelle arithmétique 2n au lieu de 4n. C'est la meilleure construction à ce jour : +1,4 par n².

## Prochaines étapes
1. **Trouver le seuil de sauvetage.** Jusqu'à quel Φ/n de base Hankel sauve-t-il la famille d'Apéry ? On l'a vu marcher à +2,3 **[Correction 15/12 : +1,9 ; le seuil a été mesuré depuis, +3,0 par N, `rescue_seuil.py`]**. Il faut pousser l'affaiblissement plus loin (pôles d'ordre 3, facteurs parasites) pour repérer où ça casse. Cela donne la cible chiffrée pour la famille D, aujourd'hui à +7,7.
2. **Faire baisser la base de la famille D :** zéros simples sur une partie et doubles ailleurs, ordre des pôles 4, autre variable x, poids des pôles différents selon la classe mod 4.
3. **Lattice p-adique de Fauzan.** Le dénominateur exact de P est intrinsèque *pour la fonctionnelle choisie*. Le seul vrai levier est de changer de fonctionnelle, par exemple une fonctionnelle en deux variables ou une fonctionnelle multiple.

---

# Partie 3 — Tentatives supplémentaires et diagnostic (28/11/2026)

## Recherche : comment Lai obtient 1, ζ(3), ζ(4) (arXiv:2610.06838)
- **Construction.** Rₙ(t) = (t−2n)³₂ₙ/(t)²₆ₙ₊₁ : pôles **doubles** sur 6n+1 points, zéros **triples** en t = 1…2n. La fonctionnelle est −3a·Σ(RP)′ + b·Σ(RP)″, et le déterminant de Hankel est de taille 3n.
- **L'astuce.** Σ(RP)′ et Σ(RP)″ ont le **même** coefficient S = Σ (coefficients des pôles doubles) devant ζ(3) et devant ζ(4). Sous l'hypothèse aζ(3) + bζ(4) = c, la combinaison devient rationnelle. C'est notre lemme du dénominateur commun, réalisé par des dérivées d'ordres différents.
- **Les marges.** Arithmétique ≥ −30,83 n², analytique ≤ −31,61 n² : marge de 0,78 n² seulement. La non-annulation passe par des premiers q ≡ 1 (mod 9).
- **ζ(3)/π² est irrationnel** parce que 1, ζ(2), ζ(3) sont linéairement indépendants (formalisation Lean de Q. Tang). ζ(3)/π³ reste ouvert d'après Lai. **[Précision 15/12 : l'annonce d'OpenAI du 12/12/2026 (indépendance algébrique de π, ζ(3), ζ(5), …) en donnerait l'irrationalité ; voir l'état au 15/12 en tête de fichier.]**
- **Catalan.** La preuve de Zhi-Wei Sun (arXiv:2609.04176, math.GM) est contestée par une note de Wachs (2609.22339). Lai cite par ailleurs une formalisation Lean d'OpenAI. Le statut est à vérifier avant de s'appuyer dessus. **[Précision 15/12 : voir le point 7 des corrections du 28/11 ; la note s'appuie sur la preuve d'OpenAI du 24/09/2026.]**

## Famille L (« à la Lai », `famille_L.py`)
On prend F = Π (m−k)³ / Π (m+s·j)², et la fonctionnelle Σ w(m)(FP)′(m).
- **s = 1, w = 1 (contrôle ζ(3)) :** Φ/n² ≈ **−19,5** (avec N = 6n). ✅ Très fort.
- **s = 4, w = iᵐ :** les formes sont exactement de la forme −2S·Li₃(i) + ρ, **sans symétrie nécessaire**, avec coefficient commun pour ζ(3) et π³. ✅ Structure. Mais Φ/n² ≈ **+131** pour ζ(3)/π³ (et +45 pour ζ(3) seul avec cette famille). ❌
- **Diagnostic.** La décroissance est la même dans les deux cas (log|P|/n² entre −90 et −120). Seuls les dénominateurs changent : environ 67 n² pour s = 1, contre 227 n² pour s = 4. Cela correspond au passage de d_N³ à d_{4N}³ par ligne **[Correction 28/11 soir : le rapport mesuré est 227/67 ≈ 3,4 et non 4 ; « exactement » était trop fort]**.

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
  **[Correction 28/11 soir]** Ces deux chiffres venaient d'un choix final « plus petit Φ », qui utilise θ*. Avec le choix par norme analytique seule : **+2,25 (N = 20) et +2,40 (N = 30)**. La base d'Apéry affaiblie vaut +1,9 et non +2,3.
- **Mais Hankel n'en profite pas :** Φ/N² ≈ +0,27 à +0,34 (K = 2), en hausse avec K. Chaque moment supplémentaire impose 3 conditions, soit environ 6K de degré. La matrice de Hankel ne peut donc pas grandir sans tout détruire.

## Diagnostic de la piste 1
Le problème n'est plus l'échelle arithmétique, qui est réglée : on est bien à l'échelle N. Le problème est le **coût en degré des conditions imposées moment par moment**. Il faut une fonction F qui satisfasse ces conditions **pour tous les polynômes P à la fois, par construction**. De façon équivalente, les « parties polaires tordues » de F doivent décroître très vite à l'infini :
- W_E(t) = Σ_{p pair} (−1)^{p/2}[a_{p,1}/(t+p) + a_{p,2}/(t+p)²] = O(t^{−M}),
- de même pour la partie impaire W_O, et pour W_I = Σ_{p impair} ±a_{p,2}/(t+p).
C'est un problème d'approximation de Padé simultanée à **quatre classes modulo 4**. C'est ce problème qu'il faut résoudre de façon explicite, avec des coefficients binomiaux, et non par un système linéaire brut.

---

# Partie 5 — Épuisement des pistes actuelles (28/11/2026, ~09:25)

## Piste 1 : partager S à l'échelle N — **structure résolue, petitesse non** (`twist_pp.py`, `twist2.py`, `twist3.py`)
- **Construction tordue (nouvelle).** **[Correction 28/11 soir : L₂ vit sur les demi-entiers, donc ses dénominateurs sont les impairs ≤ 2N+1 ; l'échelle arithmétique de L₂ est 2N, pas N.]**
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
   **[Correction 28/11 soir]** Meilleure base honnête : +2,25 par N (Q2). Les chiffres Hankel mélangeaient n et N ; dans toutes les familles pour ζ(3)/π³, Φ est minimal en K = 1. Voir le tableau unifié.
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

**[Correction 28/11 soir]** La phrase sur le seuil est contredite par nos propres données : Hankel sauve une base d'Apéry à +1,9 par N, et le seuil mesuré (`rescue_seuil.py`) atteint +3,0 par N. Les bases Q et Q2 (+2,25 à +3,1) sont sous ce seuil et échouent pourtant : la vraie cause est le coût en degré des conditions par moment, démontré par le Théorème 7 de `obstruction.md`. La meilleure base honnête est +2,25 par N, pas +1,9.

**Conjecture d'obstruction (énoncé de travail).** Pour toute famille de formes rationnelles Lₙ = Aₙ + Bₙζ(3), Mₙ = A′ₙ − (Bₙ/3)π³ issue d'une fonction rationnelle à N pôles (pondération mod 4), on aurait liminf (1/N) log(Dₙ max(|Lₙ|, |Mₙ|)) ≥ c > 0. Démontrer ou réfuter cet énoncé (par exemple par une analyse de point col du problème de Padé en deux points 1 et i) est la prochaine étape naturelle.


