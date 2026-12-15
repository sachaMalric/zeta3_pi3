# Q3 : du budget de paramètres à la petitesse, cas lacunaire (29/11/2026)

Les étiquettes sont les mêmes que dans `../bilan.md` : **[démontré]**, **[certifié]** (exact sur ℚ), **[observé]** (numérique, ou nombre fini de cas), **[heuristique]** (argument non rigoureux).

Fichiers de ce dossier :

| Fichier | Rôle | Journal |
|---|---|---|
| `moteur.py` | formes exactes E = Σ_{m≥1} w^m F′(m), avec w = i ou w = 1 | — |
| `test_moteur.py` | contrôle du moteur par sommation directe : accord à 10⁻³⁰ près | — |
| `q3_dirichlet.py` | proposition Q3.1 | `logs/q3_dirichlet.log` |
| `scan1.py`, `conv.py` | designs lacunaires et contrôle Apéry | `logs/scan1.log`, `logs/conv.log` |
| `col.py`, `col_opt.py` | prédictions par point col | `logs/col_opt.log` |

---

## 1. La question 3 telle que posée a une réponse négative

### Proposition Q3.1 [démontré ; la seule étape de calcul est certifiée]
Fixons N = 4 : trois pôles doubles 0, −2, −4, qui sont tous pairs, donc on est bien dans le cas lacunaire. Considérons les formes à un seul moment (K = 1). Alors il existe des F admissibles avec Φ(F) aussi négatif qu'on veut.

*Preuve.* On utilise trois fractions :
- F₁ = t⁻² ;
- F₂ = (t+2)⁻² ;
- F₃ = t⁻¹ − (t+4)⁻¹.

Ces trois fractions sont admissibles : décroissance, pas de Li₂(i), coefficient de Li₃(i) réel. Elles donnent pour (q, Re ρ/3, −Im ρ) les vecteurs suivants :
- (−1/16, 0, 0) ;
- (1/16, 1/12, 2) ;
- (0, 1/16, 8/9).

Le déterminant vaut 11/3456 ≠ 0, ce qui est calculé exactement. Tout triplet d'entiers (Q, P, P′) est donc le triplet de coefficients d'une F rationnelle de la classe. Or, par le théorème de Dirichlet, il existe une infinité de Q tels que max(‖Qζ(3)‖, ‖Qπ³‖) < Q^{−1/2}. ∎

**[certifié]** Exemple : Q = 1 666 486 donne Φ(F) = −8,05. La fraction F correspondante est explicite, et ses formes, recalculées par le moteur exact, sont bien Qζ(3) − P et Qπ³ − P′.

**Lecture.** Une borne inférieure de Φ « pour toutes les F admissibles » est impossible, à N fixé et dans n'importe laquelle des classes de la note : il suffit que la classe atteigne trois vecteurs indépendants. Cela ne contredit rien : une telle F est construite *à partir* des approximations de ζ(3) et π³ (un oracle), et la difficulté se reporte entièrement sur Δ_n ≠ 0. C'est exactement la raison pour laquelle les sélections du dépôt n'utilisent jamais la valeur de ζ(3)/π³ (`selection.py`).

**Conséquence pour la note.** La question 3 doit être reformulée. Une version correcte : *pour les constructions sans oracle, définies par un profil de zéros et de pôles indépendant de N (un « design »), Φ/N tend vers une limite calculable ; il s'agit de la minorer sur tous les designs de la classe lacunaire.*

---

## 2. Designs lacunaires : mesures exactes [certifié, puis observé]

Design antisymétrique, avec N = 2n et n impair :

F = (t+n) · ∏_{j=1}^{L} ((t−j)(t+N+j))^r / ∏_{q=0}^{n} (t+2q)^s.

Pour s ≤ 3, l'antisymétrie t ↦ −N−t annule automatiquement les coefficients de Li₂(i) et de Li₄(i), ce qui est démontré par c_{N−p,j} = −(−1)^j c_{p,j}. Le coefficient de Li₃(i) est réel, puisque les pôles sont pairs. Il n'y a donc aucune condition à imposer. Le moteur vérifie exactement l'absence de parasites dans chaque cas.

Le contrôle est Apéry, calculé par le même moteur sans torsion : pôles doubles sur tous les entiers, zéros doubles en 1..N.

| Design | N | log(D/g)/N | log\|E_brut\|/N | Φ/N |
|---|---|---|---|---|
| Apéry (contrôle ζ(3)) | 60 | +2,76 | −3,62 | **−0,86** |
| tordu s = 2, r = 2 | 122 / 242 / 362 | +3,92 / +3,99 / +3,91 | −0,63 / −0,59 / −0,58 | **+3,29 / +3,40 / +3,34** |
| tordu s = 3, r = 2 | 122 | +4,77 | −0,86 | **+3,91** |
| tordu s = 3, r = 3 | 122 | +5,39 | −0,82 | **+4,57** |

Le contrôle réussit, avec Φ < 0, et la décroissance mesurée est celle d'Apéry, (√2−1)⁴ = e^{−3,53}. Les designs tordus échouent tous nettement.

Le défaut principal **n'est pas arithmétique**. Les dénominateurs sont environ 1,4 fois plus gros qu'au contrôle (3,9 contre 2,8). En revanche, la forme tordue ne décroît que comme e^{−0,6N}, contre e^{−3,6N} pour Apéry, soit une décroissance environ six fois plus faible.

## 3. Pourquoi la forme tordue décroît si peu [heuristique, confirmée numériquement]

On écrit Σ_m i^m F′(m) comme une intégrale de contour avec le noyau K(z) = π e^{−iπz/2}/sin(πz), dont les résidus en z = m valent i^m. Dans le demi-plan supérieur, K(z) ≈ e^{iπz/2}. Avec z = Nw, l'exposant est

Ψ(w) = r ∫₀^λ [log(w−u) + log(w+1+u)] du − (s/2) ∫₀¹ log(w+v) dv + iπw/2,   avec λ = L/N.

Le poids s/2 traduit le fait que les pôles n'occupent que la moitié du réseau : c'est le cas lacunaire. Le point col donne la décroissance prévue Re Ψ(w*).

**Confrontation au calcul exact.**
- Pour s = 2, r = 2 : le col prévoit −0,540. Les valeurs exactes jusqu'à N = 362, ajustées en a + b·log N/N, donnent a = −0,539.
- Pour s = 3, r = 3 : le col prévoit −0,656, et l'ajustement donne a ≈ −0,68.

**Optimisation sur le profil [heuristique]** (`col_opt.py`). On fait varier λ, avec des zéros maximaux (2rλ = σ) et, éventuellement, des zéros aux entiers impairs négatifs (σ = (s − r′)/2). La meilleure décroissance obtenue reste comprise entre 0,48 et 0,78 par N, pour s ≤ 3. De son côté, le dénominateur naturel contient au moins le ppcm des sommes partielles H₃(p), soit e^{3N}.

On attend donc Φ/N ≥ 3 − 0,8 > 2 pour tout design lacunaire sans condition supplémentaire. C'est une heuristique : ni la minoration des dénominateurs ni le choix du col ne sont démontrés en général.

**Interprétation.** Dans le cas lacunaire, la torsion i^m sépare les pôles pairs, qui sont occupés, des sommes partielles, qui parcourent tous les entiers. On paie l'arithmétique du réseau complet (d_N³) avec le budget analytique d'un demi-réseau. Le terme iπw/2 du noyau ne compense pas cette perte. C'est la version « petitesse » du dédoublement décrit au §4 de la note.

## 4. Ce qui reste ouvert
1. Rendre rigoureuse l'asymptotique du point col pour un design donné. C'est standard (méthode du col sur une intégrale de Barnes), mais pas fait ici.
2. Minorer les dénominateurs du design, en montrant que le contenu g ne peut pas compenser plus de o(N).
3. Pour les designs s ≥ 4, qui imposent des conditions supplémentaires (parasites Li₅, …), et pour le Hankel construit sur ces designs : à mesurer. C'est la seule voie lacunaire où l'amplification quadratique pourrait jouer.

---

## 5. Suite du 06/12/2026 : pôles d'ordre s ≥ 4, Hankel, dénominateurs

Scripts : `s4_parasites.py`, `hankel_designs.py` et `denom_design.py`. Journaux du même nom dans `logs/`.

**Pôles d'ordre s ≥ 4 [certifié].** L'antisymétrie tue encore Li₂(i) et Li₄(i), mais **pas Li₅(i)** (testé pour s = 4 et 5, n = 7 et 11). Un design d'ordre s ≥ 4 demande donc une condition linéaire par moment. On retombe sur la situation des familles à correcteur (Q, W), qui échouaient toutes. Je ne l'ai pas poussé plus loin.

**Hankel sur les designs lacunaires [observé, évaluation numérique non certifiée].** Pour le schéma tordu, on prend des moments pairs u^{2m} (l'antisymétrie est conservée, aucun parasite) et on calcule P(X) = det[−α/3 − Xβ], exact sur ℚ, évalué en ρ = ζ(3)/π³. La marge est log|P_prim(ρ)|. Le contrôle Apéry est calculé avec le même code.

| Construction | marge / (K·N) |
|---|---|
| Apéry (ζ(3)), K = 1, 4, 6, 8 | −1,30 ; −1,15 ; −1,26 ; −0,73 |
| tordu s = 2, r = 2, K = 1 à 6 (N jusqu'à 82) | +3,05 → +2,60 à +2,71 |
| tordu s = 3, r = 2 | +3,60 → +3,20 à +3,37 |
| tordu s = 3, r = 3 | +4,27 → +3,76 à +3,82 |

Hankel ne gagne qu'environ 0,4 par N et par ligne, contre un défaut de départ d'environ 3. La marge reste **linéaire en K et positive**. Le déterminant ne sauve pas les designs lacunaires, comme on l'avait déjà vu pour les familles B, D et L.

**Dénominateurs du design s = 2 [certifié pour N = 122 et 242].** On a log(D/g)/N ≈ 3,9 à 4,0. Ce coût se décompose ainsi :
- 0,75 N pour p = 2, qui vient de la torsion (1/32 et termes pairs de H₃) ;
- 0,3 à 0,4 N pour 3 ≤ p ≤ √N ;
- 1,4 N pour √N < p ≤ N/2 ;
- 1,3 à 1,5 N pour N/2 < p ≤ N.

**Tous** les premiers de ]N/2, N] apparaissent avec la valuation maximale 3 (35 premiers sur 35), et aucun premier au-delà de N n'apparaît.

Pour une minoration rigoureuse, il resterait à montrer que, pour p dans ]N/2, N], le coefficient de 1/p³ (une somme de queue des résidus d'ordre 2, Σ_{q≥p} ε_q c_{q,2}) n'est pas divisible par p. Ce n'est pas fait : les c_{q,2} peuvent eux-mêmes contenir p en dénominateur, ce qui complique l'argument.

**Méthode du col rigoureuse : non faite.** Elle est standard (intégrale de Barnes, un col simple), mais longue à rédiger. Vu les chiffres ci-dessus, elle ne changerait pas la conclusion pour ces designs : le défaut est d'environ 3 par N, bien au-delà de toute erreur d'arrondi de la heuristique.

---

## 6. Vers un énoncé démontré pour les designs (06/12/2026, suite)

Script : `critere_Tp.py`. Journal : `logs/critere_Tp.log`.

### Lemme Q3.2 : critère exact pour les grands premiers [démontré]
On considère un design tordu lacunaire : pôles d'ordre s aux entiers pairs 0, …, N, zéros entiers, numérateur à coefficients entiers. Soit p un premier de ]N/2, N].

(a) Les coefficients c_{q,j} de la partie polaire sont p-entiers.

(b) Le seul terme de la forme qui puisse contenir p^{−(s+1)} est le terme en 1/p^{s+1} des sommes partielles H_{s+1} (partie imaginaire).

(c) On a donc v_p(dénominateur de la forme primitive) = s + 1 si et seulement si p ne divise pas T_p := Σ_{q pôle, q ≥ p} ε_q c_{q,s}.

*Preuve.*

(a) Les c_{q,j} sont les coefficients de Taylor en −q de A(t)/∏_{q′≠q}(t+q′)^s. A est à coefficients entiers. Les différences q′ − q sont paires et de valeur absolue au plus N < 2p, donc premières à p, puisque p est impair.

(b) Un entier u ≤ N divisible par p est égal à p, puisque 2p > N. L'entier p est impair, donc il n'apparaît que dans les parties imaginaires de H_k. Le coefficient de 1/p^k y vaut ±k Σ_{q≥p} ε_q c_{q,k−1}. La plus grande puissance est k = s + 1. Les autres composantes de la forme, q = C/32 et Re ρ, sont p-entières.

(c) Si p ne divise pas T_p, l'entrée Im ρ a une valuation exactement −(s+1). Après mise au dénominateur commun, cette entrée est une unité p-adique, donc le contenu g n'est pas divisible par p. ∎

**Vérification [certifié].** Le critère coïncide avec la valuation mesurée dans 95 cas sur 95 (s = 2 et 3, N de 122 à 362). Pour s = 2, p ne divise jamais T_p (65 cas sur 65). Pour s = 3, il le divise dans 5 cas sur 30.

### Proposition Q3.3 : conditionnelle [démontré sous deux hypothèses]
Soit un design tordu lacunaire avec s = 2. Faisons deux hypothèses :
- **(H1)** la méthode du col est rigoureuse : |E_brut| = e^{−cN + o(N)}, où c est le col de `col.py` (c = 0,540 pour r = 2, λ = 1/4) ;
- **(H2)** la proportion δ des premiers p de ]N/2, N] qui ne divisent pas T_p vérifie δ > 2c/3.

Alors Φ/N ≥ 3δ/2 − c + o(1) > 0, et le design échoue.

Avec δ = 1, qui est la valeur observée, on obtient Φ/N ≥ 1,5 − 0,54 ≈ +0,96. C'est une borne inférieure, sous les mesures exactes (+3,3) puisqu'elle ignore les petits premiers.

*Preuve.* Par le lemme Q3.2, log(D/g) ≥ 3 Σ_{p∈]N/2,N], p∤T_p} log p, et ce terme est au moins 3δ·(N/2)(1 + o(1)) par le théorème des nombres premiers. La forme primitive vaut (D/g)·E_brut. On applique (H1). ∎

### Ce qui manque pour un théorème
- **(H1).** La représentation de départ est Σ_{m≥1} i^m F′(m) = (1/2πi) ∫ π e^{−iπz/2}/sin(πz) · F′(z) dz, sur une droite verticale entre 0 et 1, qu'on referme vers la droite. On pose ensuite z = Nw, on applique Stirling ou une somme de Riemann à log F(Nw) uniformément hors des segments de zéros et de pôles, et l'on fait passer le contour par le col retenu.
  - C'est standard, mais il faut montrer que ce col domine. Il y a deux cols conjugués symétriques, w ≈ −1,24 + 0,17i et w ≈ 0,24 + 0,17i, de même partie réelle de Ψ, qui contribuent avec des phases différentes.
  - Il faut aussi exclure une compensation exacte entre ces deux cols. Le calcul exact jusqu'à N = 362 n'en montre aucune.
  - Ce n'est pas rédigé.
- **(H2).** Il faudrait un argument sur T_p mod p. Pour s = 2, T_p s'écrit avec des produits du type ∏(q+j)²/∏(q′−q)², qu'on peut réduire modulo p via le théorème de Wilson. C'est une piste concrète, pas encore tentée.

---

## 7. L'hypothèse (H2) pour s = 2 (06/12/2026)

Script : `h2_Tp_modp.py`. Journal : `logs/h2_Tp_modp.log`.

### Forme fermée [démontré]
On note N = 2n, et 2k (0 ≤ k ≤ n) les pôles. Le design est F = (t+n) ∏_{j≤L} ((t−j)(t+N+j))^r / ∏_k (t+2k)². On a :

c_{2k,2} = (−1)^{rL} (n−2k) · [(2k+L)!/(2k)!]^r · [(N−2k+L)!/(N−2k)!]^r / (4^n (k!)² ((n−k)!)²)

T_p = Σ_{2k ≥ p} (−1)^k c_{2k,2}

*Preuve.* c_{2k,2} = A(−2k)/∏_{k′≠k}(2k′−2k)², et ∏_{k′≠k}(k′−k)² = (k!)²((n−k)!)². ∎

### Réduction modulo p [démontré]
Soit p un premier de ]N/2, N]. Les facteurs k!, (n−k)!, 4^n et n − 2k sont des unités modulo p.

Un terme est nul modulo p dès qu'un multiple de p tombe dans ]2k, 2k+L] ou dans ]N−2k, N−2k+L]. Il reste donc la fenêtre

max(p+1, N+L−p) ≤ 2k ≤ min(N, 2p−L−1),

et T_p est congru, modulo p, à une somme finie d'unités explicites sur cette fenêtre.

Si la fenêtre contient un seul pôle, p ne divise pas T_p. Cela ne se produit que pour O(1) premiers près de N/2 et de N, ce qui ne suffit pas pour une proportion.

### Vérification à grande échelle [certifié : arithmétique modulaire exacte]
La forme fermée réduite modulo p coïncide avec le moteur exact dans 35 cas sur 35 (N = 122 et 242). Pour r = 2 et L ≈ N/4, on obtient :

| N | p de ]N/2, N] ne divisant pas T_p |
|---|---|
| 1 002 | 72/73 (seule exception : p = 947) |
| 2 002 | 135/135 |
| 5 002 | 302/302 |
| 10 002 | 560/560 |
| 20 002 | 1 033/1 033 |
| 40 002 | 1 941/1 941 |

Au total, on trouve δ = 1 à une exception près sur 4 044 premiers.

### Statut
- **(H2) n'est pas démontrée.** Elle est très largement vérifiée : δ = 1 jusqu'à N = 40 002. Le comportement observé est celui d'un modèle aléatoire, où p diviserait T_p avec probabilité 1/p. Ce modèle prédit Σ_{p∈]N/2,N]} 1/p ≈ log 2/log N diviseurs, donc δ → 1.
- **Ce qu'il faudrait pour une preuve.** Une identité qui ferme la somme de la fenêtre, par exemple par une hypergéométrique terminante modulo p ou une congruence de type Lucas. Je n'en ai pas trouvé.
- **Conséquence.** Sous (H1) seule, la proposition Q3.3 donne Φ/N ≥ 3δ(N)/2 − 0,54 + o(1), qui est > 0 dès que δ(N) > 0,36 et vaut ≈ +0,96 quand δ(N) = 1. C'est le cas de tous les N pairs de la forme 2n, n impair, testés jusqu'à 40 002 dans ce tableau, mais ce n'est pas une démonstration pour tout N. **[Correction 15/12]** L'ancienne phrase disait « Φ/N ≥ +0,96 pour tous les N tels que δ(N) ≥ 0,36 », ce qui confondait les deux seuils. Voir aussi la lacune (H3) du §9, qui s'applique ici.

---

## 8. (H1) puis (H2), poussées jusqu'au bout (06/12/2026)

Scripts : `h1_chemin.py`, `h1_exact.py`, `h2_reduction.py`, `h2_facteurs.py`. Journaux du même nom dans `logs/`.

### (H1) : la méthode du col pour le design s = 2, r = 2, λ = 1/4

**Un seul col compte [observé sur 85 valeurs exactes, N = 62 à 398].** La crainte du §6 était une compensation entre les deux cols conjugués w₁ ≈ 0,2408 + 0,1721i et w₂ = −1 − w̄₁. Elle ne se produit pas.
- |E_N| est parfaitement régulier : log|E_N| + 0,5402 N suit −(5/2) log N + 1,94 à 10⁻³ près sur toute la plage (pente mesurée −2,500 entre N = 62 et 398).
- arg E_N tourne de 0,6861 par unité de N, ce qui est exactement Im Ψ(w₁) = 0,686075.

Le col w₂ n'est donc pas sur le chemin d'intégration, et il n'y a aucun battement.

**Schéma de preuve.**
1. *Forme exacte.* F(t) = (t+n) [Γ(t)/Γ(t−L) · Γ(t+N+L+1)/Γ(t+N+1)]^r / (4^{n+1} [Γ(t/2+n+1)/Γ(t/2)]²). On en déduit, par Stirling, log|F(Nw)| = N Ψ_F(w) + O(log N), uniformément hors de voisinages fixes des segments de zéros et de pôles. Sur le segment des zéros, on passe par la réflexion Γ(z)/Γ(z−L) = (−1)^L Γ(L+1−z)/Γ(1−z) [standard].
2. *Représentation intégrale.* E_N = (1/2πi) ∫ π e^{−iπz/2}/sin(πz) · F′(z) dz, sur un contour qui coupe l'axe réel en un point arbitraire de ]0, L+1[. C'est permis parce que F′ s'annule aux entiers 1, …, L (zéros doubles de F), ce qui compense les pôles du noyau [démontré].
3. *Chemin* (`h1_chemin.py`) [vérifié numériquement, sans arithmétique d'intervalles].
   - La ligne de plus grande pente issue de w₁ monte vers i∞ (Re Ψ → −∞) et descend jusqu'au segment des zéros, qu'elle atteint en x₀ ≈ 0,1875 avec Re Ψ(x₀) ≈ −0,85.
   - Re Ψ décroît strictement le long des deux branches (contrôlé à chaque pas).
   - Sous l'axe, la demi-droite Re w = x₀ a un maximum de Re Ψ_inf égal à −0,83 < −0,54.
4. *Méthode de Laplace en w₁.* E_N = A N^{−5/2} e^{N Ψ(w₁)}(1 + O(N^{−1/2})), avec A ≠ 0 : le préfacteur contient Ψ_F′(w₁) = −iπ/2 ≠ 0. Le reste du chemin est en e^{−0,83N}, donc négligeable.

**Statut de (H1).** L'énoncé est désormais précis : |E_N| = e^{−0,5402N + O(log N)}, avec un seul col. La preuve est complète dans sa structure. Deux étapes restent à durcir pour un texte publiable : écrire les constantes de Stirling uniformes, et certifier par intervalles les inégalités du chemin (point 3). Ce sont des vérifications de routine, pas un obstacle. L'accord avec le calcul exact est total : pente −5/2 et vitesse de phase identiques sur 85 valeurs de N.

### (H2) : réduction exacte à une suite universelle

**Proposition [démontré].** Pour p premier dans ]N/2, N], posons m = N − p, qui est impair. On a T_p ≡ u_p · S(m) (mod p), avec u_p une unité modulo p, et

S(m) = Σ_{k=0}^{(m−1)/2} (−1)^k (m/2 − 2k) · C(ℓ+2k, 2k)² · C(ℓ+m−2k, m−2k)² · 4^{c_k} / ((2c_k−1)!!)² / (k!)²,

où ℓ = (m−2)/4 et c_k = (m−2k+1)/2. Donc p divise T_p si et seulement si p divise le numérateur de S(m). **S(m) ne dépend pas de N.**

*Preuve.*
- Par l'antisymétrie, la queue {q ≥ p} devient la tête {q′ = N − q ≤ m}.
- On réduit les factorielles modulo p : (n − k′)! ≡ ((p−1)/2)! · (2c′−1)!!/2^{c′} par le théorème de Wilson, avec ((p−1)/2)!² ≡ ±1 ; puis 4^n ≡ 2^{m+1}, n − q′ ≡ m/2 − q′ et L ≡ ℓ.
- On factorise (L!)⁴, qui est une unité : (L+q′)!/q′! = L! · C(L+q′, q′) ≡ L! · C(ℓ+q′, q′).

*Contrôles [certifié].* L'équivalence des zéros tient dans 208 cas sur 208 (N = 1002 et 2002), et le rapport terme à terme est constant pour chaque p. Par exemple, le seul premier « mauvais » connu, p = 947 pour N = 1002, divise bien S(55).

**Pourquoi ça ne se démontre pas plus loin [observé].**
- log|num S(m)| ≈ 7m. Le numérateur se décompose en une partie « structurée » (des premiers ≤ 3m environ, issus des binômes en ℓ = (m−2)/4) et une grande partie sans structure apparente, par exemple 947 | S(55) ou un facteur premier de 102 chiffres dans S(55).
- La partie structurée ne peut pas produire de mauvais premier. Un premier p = N − m ≡ 2 − m (mod 4) ne peut pas être égal à m − 2 + 4i, qui est ≡ m − 2, puisque m est impair. Et 3p > 3m dépasse les valeurs atteintes. Cet argument est esquissé, pas rédigé complètement.
- Il reste donc à montrer que, pour tout N assez grand, au moins 36 % des m < N/2 vérifient (N − m) ∤ S(m), où S(m) a une partie « aléatoire » d'environ 7m nats. C'est un énoncé de divisibilité de type « les grands facteurs premiers d'une suite explicite évitent une progression ». Aucune technique connue ne le donne pour tout N.
- Un argument en moyenne sur N échoue aussi : le nombre de couples (N, p) mauvais est majoré par Σ_m ω_{>m}(S(m)) ≲ 7X²/(8 log X), soit environ 14 fois le nombre total de couples.

**Statut de (H2).**
- Démontré : la réduction p | T_p ⇔ p | S(N−p).
- Observé : δ_N ≥ 0,986 pour chacun des N testés jusqu'à 40 002 (minimum 72/73 pour N = 1 002), et un seul mauvais premier sur 4 044 au total ; heuristiquement δ → 1, avec environ log 2/log N mauvais premiers attendus. **[Correction 15/12 : la version précédente indiquait δ ≥ 0,9986, ce qui ne vaut que pour la proportion globale.]**
- **Non démontrable avec les outils actuels** sous la forme « pour tout N ».

### Conclusion en cascade pour Q3 (design lacunaire s = 2)

| Énoncé | Statut |
|---|---|
| Lemme Q3.2 (critère p-adique) | démontré |
| (H1) : \|E_N\| = e^{−0,5402N + O(log N)}, un seul col | schéma de preuve complet ; Stirling uniforme et chemin à certifier par intervalles (routine) |
| (H2) réduite à S(m), suite universelle | réduction démontrée |
| (H2) elle-même, pour tout N | ouverte : problème de divisibilité arithmétique, pas un manque de calcul |
| Φ_N/N ≥ 3δ_N/2 − 0,54 | démontré, une fois (H1) rédigée |
| Φ_N > 0, c'est-à-dire échec du design | certifié par le calcul exact complet pour N ≤ 382 (§11) ; pour les N testés jusqu'à 40 002, seulement sous (H1) et (H3) ; asymptotiquement conditionnel à (H2) **[Correction 15/12 : l'ancienne ligne disait « certifié jusqu'à 40 002 » sans mentionner (H1) ni (H3)]** |

**Réponse.** On ne peut pas aller plus loin sans un résultat nouveau sur la divisibilité de S(m). Il existe une façon de contourner (H2) : minorer les dénominateurs par une autre source que les grands premiers, par exemple la part 2-adique (≈ 0,75N mesurés, ce qui suffirait seul puisque 0,75 > 0,54). Cela demande de comprendre la valuation 2-adique de C = Σ ε_q c_{q,2}, que je n'ai pas encore attaquée. C'est la prochaine question de la cascade, et la plus prometteuse.

---

## 9. Contourner (H2) par la part 2-adique (06/12/2026)

Script : `deux_adique.py`. Journal : `logs/deux_adique.log`.

**Point de départ [démontré].** Notons x = (q, re/3, im) le vecteur des coefficients et λ le facteur qui le rend primitif et entier. On a λ = ppcm(dénominateurs)/pgcd(numérateurs), et v_p(λ) = −min_i v_p(x_i) pour tout premier p. En particulier, v₂(λ) ≥ −v₂(q).

**Formule exacte pour q [démontré, contrôlée sur 12 valeurs de N contre le moteur].** On a c_{2k,2} = (n−2k)(L!)⁴ C(n,k)² C(2k+L,L)² C(N−2k+L,L)² / (4ⁿ n!²). Il en résulte :
- q = −(L!)⁴ T / (16·4ⁿ·n!²), où T = Σ_k (−1)^k (n−2k) [C(n,k) C(2k+L,L) C(N−2k+L,L)]² est un **entier** ;
- avec 4L = N − 2 et la formule de Legendre, **−v₂(q) = N + 6 + 4s₂(L) − 2s₂(n) − v₂(T)**, où s₂ est la somme des chiffres binaires.

Donc log λ ≥ (N − v₂(T) + O(log N))·log 2 + (contribution des premiers impairs).

**Valuation de T [observé, N = 62 à 3202, 786 valeurs].**
- v₂(T) ≤ 19 partout, et v₂(T)/N ≤ 0,13. Pour battre la décroissance, il suffirait de v₂(T) < 0,22N, et en fait v₂(T) = O(log N).
- On a donc −v₂(q) ≥ 0,998N, et la part 2-adique seule donne log λ/N ≥ 0,692 > 0,5402.
- **Structure.** Par Kummer, la valuation de chaque terme vaut deux fois le nombre de retenues. Soit m la valeur minimale de ce nombre, S l'ensemble des k qui l'atteignent, et σ = Σ_{k∈S} (−1)^k (n−2k). On observe, dans 786 cas sur 786 :
  - m ≤ 8 ;
  - |S| est un multiple de 4 (4 à 96) ;
  - v₂(T) = 2m + v₂(σ), avec v₂(σ) entre 2 et 6.
- **Ce qui est démontré.** Les termes vont par paires égales (k ↔ n−k), d'où v₂(T) ≥ 2m + 1. Chaque terme vaut 2^{2m} × (impair)² × (−1)^k(n−2k), avec (impair)² ≡ 1 mod 8, donc T ≡ 2^{2m}·σ modulo 2^{2m+2}. Cela démontre v₂(T) = 2m + v₂(σ) quand v₂(σ) ≤ 1. Ce cas ne se produit jamais : |S| est toujours divisible par 4. Pour v₂(σ) ≥ 2, les termes de valuation 2m+2 peuvent interférer, et il faudrait les contrôler aussi.

**Ce qui reste pour un théorème.**
1. **(H2₂) : v₂(T) = o(N).** La marge est énorme (il suffit de < 0,22N, on observe ≤ 19). Une preuve passerait par une étude chiffre par chiffre de la somme : S est un « cube » de positions binaires, donc σ se factorise, et il faut contrôler les classes suivantes. C'est un problème de congruences binomiales 2-adiques, de nature combinatoire. Il est **bien plus accessible que (H2)**, qui portait sur de grands facteurs premiers sans structure.
2. **(H3) : pas de facteur commun impair.** Il faut que λ ne perde rien sur les premiers impairs, c'est-à-dire qu'aucun premier ne divise à la fois les numérateurs de q, re/3 et im. On observe G = pgcd(numérateurs) = 1 pour les 23 valeurs N = 22, 30, …, 198 testées. **Attention : cette hypothèse est aussi utilisée implicitement dans la preuve de la proposition Q3.3.** Celle-ci minore log(D/g) par la seule contribution des p ∈ ]N/2, N], ce qui suppose qu'aucun premier n'a de contribution négative. C'est une lacune à signaler, que je n'ai pas encore comblée. Une version plus faible suffit : log G = o(N).

**Énoncé obtenu.** Sous (H1), (H2₂) et (H3), Φ_N/N ≥ log 2 − 0,5402 + o(1) ≈ +0,15 > 0 : le design échoue. La part 2-adique remplace donc (H2), un énoncé sur de grands facteurs premiers sans structure, par une hypothèse 2-adique combinatoire et très peu exigeante. Le prix est la lacune (H3), commune aux deux approches.

---

## 10. v₂(T) chiffre binaire par chiffre binaire (06/12/2026)

Script : `v2T_automate.py`. Journal : `logs/v2T_automate.log`.

On a toujours L = (n−1)/2, donc T ne dépend que de L. On note v(L) = v₂(T(L)).

**Règle binaire [observé pour tous les L < 520, c'est-à-dire N ≤ 2082].** L'écart v(L) − v(⌊L/2⌋) ne dépend que des derniers chiffres binaires de L :

| fin de L | v(L) − v(⌊L/2⌋) |
|---|---|
| …01 | +1 |
| …10 ou …11 | +2 |
| …000 | 0 |
| …100 | négatif (−2 à −5, selon les chiffres précédents) |

Par exemple, v(2^a) = 2, et v(2^r − 1) = 2r. Chaque chiffre ajouté augmente v d'au plus 2. Comme v(1) = 2, on en déduit **v₂(T) ≤ 2·(nombre de chiffres binaires de L) ≤ 2 log₂ N** [observé : l'égalité est atteinte pour L = 2^r − 1 ; aucun dépassement jusqu'à N = 3202]. On a donc −v₂(q) ≥ N − O(log N), c'est-à-dire que la part 2-adique des dénominateurs est (1 − o(1))·N·log 2.

**Origine probable.** C'est le comportement typique d'une congruence de type Lucas, T(2L+e) ≡ 2^c·u·T(L), où u est un facteur impair qui ne dépend que de quelques chiffres. Il y a des indices partiels : le rapport des parties impaires T(2L+e)/T(L) est constant modulo 16 dans trois classes sur huit (L ≡ 0 mod 4 avec e = 1 ; L ≡ 1 ou 3 mod 4 avec e = 0). On le démontrerait en coupant k = 2k′ + i et en utilisant les congruences de Jacobsthal pour les coefficients binomiaux à indices pairs, modulo une puissance de 2. Ce n'est pas fait : c'est le dernier pas technique de la piste 2-adique.

**Bilan de la cascade (H2) → 2-adique.**

| Énoncé | Statut |
|---|---|
| −v₂(q) = N + 6 + 4s₂(L) − 2s₂(n) − v₂(T) | démontré |
| v₂(T) ≤ 2 log₂ N (règle binaire) | observé (N ≤ 3202), mécanisme identifié (congruence de type Lucas), preuve à écrire |
| (H3) : aucun premier impair commun aux trois numérateurs | observé (N ≤ 198), non démontré |
| Φ_N/N ≥ log 2 − 0,5402 ≈ +0,15 | démontré sous (H1), v₂(T) = o(N) et (H3) |

---

## 11. Les deux dernières pièces : nature et limite (06/12/2026)

Script : `h3_contenu.py`. Journal : `logs/h3_contenu.log`.

**T n'a pas de forme close [certifié].** T(L) contient de grands facteurs premiers sans structure : 77 018 681 pour L = 3, un premier de 26 chiffres pour L = 9. Une somme hypergéométrique sommable n'aurait que des facteurs ≤ ~8L. On ne peut donc pas lire v₂(T) sur des factorielles, et la règle binaire du §10 doit venir d'une congruence. (Le signe de T(L) est (−1)^L, observé pour L ≤ 12.)

**Cadre pour la règle binaire [références, non vérifiées ici en détail].**
- T est une somme binomiale multiple dont les arguments sont linéaires en L. C'est donc la diagonale d'une fraction rationnelle (Bostan–Lairez–Salvy, *Multiple binomial sums*, J. Symbolic Comput. 2017).
- Pour toute diagonale de ce type et toute puissance 2^α fixée, la suite T(L) mod 2^α est 2-automatique (Rowland–Yassawi, J. Théor. Nombres Bordeaux 2015). Cela explique la règle binaire observée, et l'automate se calcule pour chaque α fixé.
- Cela ne suffit pas pour un théorème. Il faut une borne v₂(T(L)) < 0,88L **uniforme** en L, alors que v₂(T) n'est pas borné (v₂(T(2^r − 1)) = 2r). Il faudrait montrer que la suite v₂(T(L)) est 2-régulière avec un accroissement ≤ 2 par chiffre, ce qui demande une congruence de Lucas raffinée (Jacobsthal). Le problème est bien posé mais long, et je ne l'ai pas résolu.

**(H3) est du même type que (H2) [argument].** Pour un premier p > N, aucun dénominateur ne contient p. Que p divise les trois numérateurs revient alors à trois congruences indépendantes sur des sommes explicites. Il n'y a pas d'obstruction structurelle, et heuristiquement la probabilité vaut 1/p³ par premier : c'est un énoncé de type « grands facteurs premiers », comme (H2). La sommation partielle tronquée à M = p − 1 − N redonne seulement une identité, sans contradiction. Une mesure d'irrationalité de ζ(3) ne suffit pas non plus : elle donne une minoration de λ inférieure à 1.

On a vérifié G = 1 pour 33 valeurs, N = 22 à 382 [certifié]. Seule une forme faible est nécessaire : log G < 0,15N.

**Conclusion de la cascade Q3 (design lacunaire s = 2).**
1. Pour chaque N donné, l'échec du design est **certifiable par calcul**. C'est fait pour tous les N testés (jusqu'à 382 par le calcul complet, et sous (H1) jusqu'à 40 002).
2. Asymptotiquement, toutes les routes (dénominateurs en ]N/2, N], ou part 2-adique) aboutissent à un énoncé de non-conspiration arithmétique :
   - (H2) ou (H3) : de grands facteurs premiers de suites explicites ne tombent pas là où il ne faut pas ;
   - pour la voie 2-adique, en plus, une congruence de type Lucas.

   Aucun de ces énoncés n'est accessible sans un travail de recherche dédié.
3. Pour la note, la formulation honnête est donc la suivante : **Q3 est réfutée telle que posée (Dirichlet) ; pour les designs lacunaires, l'échec est certifié pour chaque N testé, et il est démontré asymptotiquement sous (H1) et des hypothèses arithmétiques explicites.** Le §9 donne la version la plus faible de ces hypothèses : v₂(T) = o(N) et log G = o(N).
