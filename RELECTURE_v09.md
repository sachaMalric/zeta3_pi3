# Relecture critique de la note v0.8 et passage à la v0.9 (26/12/2026)

La note v0.8 a été relue par quatre lecteurs critiques indépendants, tous des instances de Claude (Anthropic) : aucun mathématicien ne l'a encore lue. Les quatre angles étaient :

1. les preuves de la page 1 et des sections 2 à 4 ;
2. les preuves de la section 5, la section 6 et l'annexe A ;
3. l'état de l'art et les sources au 26 décembre 2026 ;
4. la lecture d'un professeur sceptique : clarté, structure, affirmations, typographie.

Chaque remarque importante a ensuite été revérifiée, par calcul exact ou par lecture de la source, avant d'être intégrée. Le résultat est `note/note_obstruction_v09.tex` et `.pdf` (19 pages). La v0.8 et les versions antérieures ne sont pas modifiées. La note compagnon `note/corollaire_independance` a été mise à jour sur place, avec sa date.

Scripts de la relecture : `relecture_v09/preuves/` (sections 2 à 4) et `relecture_v09/fauzan/` (section 5). Ils sont indépendants des scripts du dépôt : les conditions y sont reconstruites à partir de $(-i)^p$, et non de $\varepsilon_p$. Les calculs du 26/12 sur le schéma dual et Catalan sont dans `pistes_26-12/`.

## Verdict

- **Aucune erreur dans les preuves des énoncés principaux.**
  - Le théorème A, le théorème 3.3 et sa preuve par dualité, la proposition 4.1 (Catalan) sont exacts. C'est confirmé par calcul exact indépendant pour $s = 2,\dots,5$ et $N \le 30$, y compris les cas limites $M+1 = m_\pm$, $n_2 = 0$ et les petits $N$.
  - Le lemme 5.1, le théorème 5.2, les propositions 5.3, 5.4 et 5.7 et le lemme 5.5 sont exacts.
- **Une erreur d'énoncé** en page 1, sur les moments symétriques (point 1 ci-dessous).
- **Plusieurs lacunes et imprécisions**, corrigées dans la v0.9.
- **Le contexte OpenAI** était écrit à l'indicatif. Il est mis au conditionnel et complété.

## Corrections intégrées dans la v0.9

Numérotation de la v0.8, puis de la v0.9 entre parenthèses quand elle change.

| # | Où (v0.8) | Gravité | Problème | Vérification | Correction v0.9 |
|---|---|---|---|---|---|
| 1 | p. 1, résultat secondaire 4 | **Erreur** | « $K \le N/4 + O(1)$ vaut aussi pour les moments symétriques » est faux tel quel. Pour $s \ge 3$ et $\tau\sigma = -1$, des $F$ symétriques à pôles sur $2\mathbb Z$ atteignent $L \approx 3N/4$, soit $K \approx 3N/8$. | Recalcul exact : $N = 16$, $s = 3$ donne $L = 12$, soit $K = 7 > 5$. Le journal `logs/obstruction_general.log` montrait déjà `L_max=24` pour $s = 3$, $N = 32$. Les coefficients formels de $\mathrm{Li}_2(i)$ et $\mathrm{Li}_4(i)$ sont nuls, celui de $\mathrm{Li}_3(i)$ est réel et non nul. | Énoncé restreint aux $F$ ayant un pôle en $-p$, $p$ impair. Nouvelle remarque 3.7 « pôles sur $2\mathbb Z$ ». Réserve ajoutée à « Ce que la note ne démontre pas ». |
| 2 | Théorème A, déf. 2.3, §4.3 | Lacune | L'hypothèse de décroissance $F = O(t^{-M-2})$ n'est pas impliquée par le coefficient commun, et elle compte pour un facteur 2 sur les 4. | Sans décroissance, calcul exact : $K_{\max} = 7, 9$ pour $N = 12, 16$ ($= \lfloor N/2 \rfloor + 1$), contre $4, 5$ avec. Pour Catalan, sans décroissance, aucune borne ($F = 1/t$). | Nouvelle remarque 2.4 « rôle de la décroissance ». Le facteur 4 est décomposé en $2 \times 2$. Phrase ajoutée en page 1 et au §4.3. |
| 3 | Théorème A, théorème 3.3 | Imprécision | La borne peut être rendue exacte. | On a $m_+ = 2n_0 = 2\lfloor N/4 \rfloor + 2$. Le témoin $F = \prod_{0 \le 4q \le N}(t+4q)^{-2}$ atteint $M = 2\lfloor N/4 \rfloor$, et $M+1$ échoue ($N \in \{5, 8, 12, 13, 19, 24\}$, $s = 2, 3, 4$). | Théorème A : $M \le 2\lfloor N/4 \rfloor$ et $K \le \lfloor N/4 \rfloor + 1$, avec le témoin. « Coefficients formels » au lieu de « ne fasse intervenir aucun $\mathrm{Li}_k(i)$ ». |
| 4 | Théorème 3.6 | Lacune | L'hypothèse « $N$ pair » manquait. « Pôle impair » était ambigu. La preuve n'était qu'une esquisse (« à une unité près »). | Preuve complète par un lemme de descente (Hermite en $x = u^2$), relue ligne à ligne. Elle est cohérente avec le calcul exact : pour $N = 16$, le maximum observé est $L = 6 = n_o - 2$. | Énoncé et preuve complets : (1) $\tau\sigma = -1$ et pôle impair donnent $L \le n_o - 2$, ce qui démontre l'ancienne observation dans ce cas ; (2) $\tau\sigma = 1$ et $F \ne 0$ donnent $L \le n_e - 2$. |
| 5 | Observation 3.7 (3.8) | Forme | « 78 cas » sans source. | $48$ cas viennent de `th8_etendu.log` et $30$ de `obstruction_general.log`. | Liste des $N$ et des scripts. |
| 6 | Corollaire 3.4(b) | Imprécision | « $N = 6n$ emplacements » contredisait la convention ($N + 1$ emplacements), et « $K \approx N/2$ » était vague. | Découle du point 3. | « Pôles en $0,\dots,-6n$ » ; aucune $F$ dès que $K \ge \lfloor N/4 \rfloor + 2$. |
| 7 | Corollaire 3.8 (3.9) | Lacune | La zone grise $m_- < K < m_+$ n'était pas traitée. | Preuve à la main : $N + 1 - 2m_- \in \{0, 1, 2\}$. | $K \le \max(s(N+1)/(2s+1), 2s)$, avec la preuve. |
| 8 | Remarque 4.2 (4.3) | Lacune logique | « Hors d'un ensemble fini $E_{N,M}$ » ne suffit pas : $r$ est fixé, alors que $N$ varie. « Les constructions utiles doivent dépendre de $r$ de façon affine » ne suivait pas. | Recherche exacte des racines rationnelles des mineurs : aucun $r$ rationnel exceptionnel pour $s \in \{2, 3\}$, $4 \le N \le 18$. | La limite est dite explicitement. Le résultat du calcul est donné. La conclusion sur la dépendance affine est retirée. |
| 9 | §5.1, théorème 5.2, proposition 5.4 | Lacune logique | « Partie rationnelle » et « absence de $\zeta(3)$ » supposaient implicitement $1, \zeta(3), \pi^3$ linéairement indépendants. C'est faux dans une preuve par l'absurde. | Relecture. | Paragraphe « Écriture formelle » ($\mathcal W_A$, formes $r_e, \alpha_e, \beta_e$). Hypothèses explicites dans le théorème 5.2, qui vaut aussi pour $\mathbb Z + \tfrac12$. |
| 10 | Remarque 5.6 (5.8), question 1 | Lacune | « Aucun gain » pour le déterminant mixte de Fauzan reposait sur des vecteurs $b$ indépendants. Avec la seule condition analogue au théorème 5.2 et des parties polynomiales libres, le comptage ne donne que $\lvert A \rvert \ge h+1$. | `relecture_v09/fauzan/mixte.py` : (4,4,0), $h = 7$ donne $\dim V = 1$, avec $b \ne 0$. | La remarque distingue les deux conditions. Question 1 : « sous une condition de non-dégénérescence naturelle ». |
| 11 | Commentaire après prop. 5.4, question 2 | Imprécision importante | Le gain $\tfrac23$ du schéma dual était présenté comme disponible. D'après le calcul du 26/12, il exige un poids qui croît comme $t^{h/2}$. | Rang plein sans partie polynomiale dans 186 cas sur 186 ($h \le 9$, `pistes_26-12/`). Confirmé par 12 tirages indépendants. Rang plein avec partie polynomiale dans 9 cas ($h \le 4$). | Nouvelle observation 5.6. Question 2 réécrite : (a) prouver le rang plein, (b) ou exhiber une construction à poids croissant et marge négative. |
| 12 | Section 5 | Ajout | Calibrage Catalan dans la classe de Fauzan. La mesure de poids 2 donne $\mu_2(1/(t+a^2)) = \tfrac a2 \zeta(2,a) - \tfrac1{4a} - \tfrac12$, ainsi que $\zeta(2,\tfrac14) = \pi^2 + 8G$ et $\zeta(2,\tfrac34) = \pi^2 - 8G$. | Contrôle numérique à $10^{-31}$, par deux calculs indépendants. | Remarque 5.3 : la borne $\tfrac12$ vaut aussi pour $G/\pi^2$ et pour $G$ seul. La classe de Fauzan ne passe pas non plus le test de Catalan. |
| 13 | Après prop. 5.4 | Lacune mineure | Le point (1) ne garantit pas $P \not\equiv 0$. « Valeurs fixes non nulles » n'était pas justifié. | Relecture et calcul. | Une phrase pour chacun : $T_a\rho + S_a = \zeta(3,a_0)/\pi^3 > 0$. |
| 14 | §5.5, « $c(f') > 8/3$ » | Lacune mineure | Vérifié seulement numériquement. | Preuve en deux lignes relue : on distingue $3 \mid f'$ et $f' = 2^k$. | Preuve ajoutée. Formulation corrigée pour « seuls caractères ». |
| 15 | Lemme 5.5 (5.7) | Imprécision | « contient les dénominateurs » ; le point (3) compare $3J$ nœuds à $J$. | Formule de $k_p$ et constantes $8/3$ et $4$ recontrôlées. | Formulations précisées. |
| 16 | Question 3 | Imprécisions chiffrées | « $+3{,}3$ à $+4{,}6$ » ; « (H3) pour $N \le 382$ » ; « certifié » appliqué à des évaluations flottantes. | Confrontation aux journaux `q3_lacunaire/logs/`. | « $+3{,}1$ à $+4{,}6$ ($N \ge 42$) » ; « 33 valeurs de $N$ » ; « vérifié par calcul exact des dénominateurs et évaluation en haute précision » ; (H2) nommée. |
| 17 | Question 5 | Imprécision | La « part 2-adique qui tend vers $(\log 2) h^2$ » n'est qu'un modèle. | `q5_deux_adique.log` : de 1,62 à 0,99 pour $h = 16,\dots,28$. | Mesure donnée, modèle signalé comme modèle. |
| 18 | Annexe A, test « un seul réseau de quarts » | Reproductibilité | Les valeurs « $-1{,}29\,h^2$ » et « marge jusqu'à $h = 40$ » ne se retrouvent dans aucun journal du dépôt. | `pistes_29-11/bilan.md` §4 donne seulement $h = 20, 24$ (+3,9 $h^2$). | Chiffres non retrouvés retirés. Renvoi à `fq.py` et `bilan.md`. |

## Contexte et sources (vérifiés le 26/12)

- **Annonce OpenAI du 12/12.** Le manuscrit est inchangé jusqu'au dernier commit du dépôt (19/12). Il n'y a ni erratum, ni relecture humaine publiée, ni version arXiv.
  - Le statut « unchecked » est un champ global du catalogue des formalisations, pas propre à ce résultat.
  - A. Sutherland a compilé la formalisation indépendamment et l'outil `comparator` l'accepte (https://math.mit.edu/~drew/leopoldt/), avec cette réserve : ces contrôles ne disent pas si les énoncés formels correspondent aux articles.
  - Dans la v0.9, l'annonce est **au conditionnel**, avec ces informations.
- **Description de la méthode.** Le manuscrit ne se présente pas comme une preuve de la conjecture des périodes de Grothendieck en général. Il démontre l'injectivité de l'application période sur l'algèbre des MZV motiviques de Brown, à partir d'une borne d'orbite 2-adique tirée d'un manuscrit compagnon non relu. La v0.9 reprend cette description.
- **Point nouveau : exposant d'irrationalité 2.** Le même ensemble d'annonces contient `CurvePeriods.irrationality_exponent`, démontré dans le dépôt : tout réel irrationnel du corps des périodes de courbes affines lisses a un exposant d'irrationalité égal à 2.
  - Le dépôt **ne démontre pas** que $\zeta(3)$ appartient à ce corps. C'est l'hypothèse `CubicPair` d'un énoncé auxiliaire.
  - Si c'est le cas, l'annonce donnerait $\mu(\zeta(3)/\pi^3) = 2$, sans constante explicite.
  - La v0.9 le dit. Elle reformule l'objectif en « mesure d'irrationalité **effective** », la seule chose qui reste ouverte dans tous les cas.
- **Références corrigées.**
  - FLSZ : ce n'est pas une « proportion » de valeurs irrationnelles, mais au moins $c\sqrt{s \log\log s/\log s}$.
  - Davidson–Raja : déposé le 3 décembre, résultat « annoncé ». Le record publié est celui de Rhin–Viola, environ 5,51. Leurs déterminants sont des « Pearson determinants ».
  - Brown : 22 avril 2026.
  - Dauguet–Zudilin : publié dans J. Number Theory 2014.
  - Lai : v2 du 15 octobre.
  - Carreira : titre du dépôt.
  - Persiflage : URL.
  - Whittaker–Watson : édition.
- **Références ajoutées.** Rivoal–Zudilin 2003 (formes tordues par $\chi_{-4}$, le chemin inverse du nôtre), Calegari–Dimitrov–Tang (arXiv:2408.15403), Rhin–Viola, la page de vérification de Sutherland, les énoncés OpenAI sur les périodes de courbes.
- **Aucun travail antérieur trouvé** qui énoncerait déjà une obstruction de comptage pour $\zeta(3)/\pi^3$, ou des formes à coefficient commun via $\mathrm{Li}_3(i)$.

## Typographie et rédaction

- « En trois phrases » devient « En bref ».
- Corrections de langue : « et rien de plus », « termes parasites », « élimine » au lieu de « tue », citation anglaise en italique, « Avant l'annonce du 12 décembre ».
- Notation : $\mathcal C_N^s$ partout, $0,\dots,N$, séparateurs de milliers.
- Le pied de page affichait « Date: » en anglais : il est remplacé par « Version 0.9 ».
- Les familles de l'annexe A sont rattachées aux scripts. Le décompte est corrigé : huit familles et deux contrôles, pas « neuf familles ».

## Non appliqué : choix laissés à Sacha

Ces remarques sont fondées, mais elles changent la forme ou l'identité de la note.

1. **Titre.**
   - Le lecteur « professeur » trouve « Deux obstructions de comptage… » opaque, et regrette que « déterminants de Hankel » n'y figure pas.
   - Il propose : « Un comptage de paramètres pour les déterminants de Hankel à coefficient commun en $\zeta(3)$ et $\pi^3$ ».
2. **Longueur.** La v0.9 fait 19 pages, contre 16 : les preuves complétées en ajoutent trois. Pistes pour revenir vers 12 pages :
   - réduire le §2.2 (déductions immédiates) à une remarque ;
   - réduire la question 3 à quelques lignes ;
   - supprimer l'espacement élargi autour des énoncés (environ une page) ;
   - déplacer la remarque « oracle » au §2.1 ;
   - placer la remarque 5.8 après le théorème 5.2.
3. **Conflits de notation.**
   - $\pi$ désigne aussi une parité et un produit.
   - $G$ désigne à la fois la constante de Catalan, $G_e$ et un pgcd.
   - $r$ a quatre sens.
   - $M$ désigne à la fois un degré et $M_n$.
4. **Jargon à définir ou remplacer** : « design », « oracle », « budget », « fenêtres factorielles ».
5. **Auteur** : « Sacha » sans nom, alors que l'URL du dépôt contient le nom de famille.
6. **Litsey** : la note cite « $27\zeta(3) \pm \pi^3$ », alors que $\zeta(3,\tfrac14) = 28\zeta(3) + \pi^3$. La source est bloquée depuis l'environnement de relecture : à vérifier dans le PDF.
7. **Références possibles, non ajoutées faute de vérification complète** :
   - Davidson, arXiv:2612.06858 (seconde preuve pour $\zeta(5)$) ;
   - Leibtag et al., arXiv:2610.27799 ;
   - Giraudin, arXiv:2611.01708 ;
   - Fischler–Sprang–Zudilin.

## Ce qui n'a pas changé

Le cœur de la note est confirmé par une vérification indépendante : les bornes de comptage, le test de Catalan, la classe de Fauzan, le lemme des quarts et la remarque Dirichlet. Les chiffres de la remarque 6.1 et du tableau A.1 concordent exactement avec les journaux.
