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
