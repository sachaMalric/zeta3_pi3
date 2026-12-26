# Schéma dual à trois réseaux et calibrage Catalan (26/12/2026)

Ce bilan répond à la question 2 de la note v0.8 (« schéma dual à trois réseaux », proposition 5.4) et la calibre sur la constante de Catalan. **La note n'est pas modifiée.**

Statuts : [démontré], [certifié] (calcul exact), [observé] (calcul exact sur des cas finis), [non certifié] (évaluation numérique en précision finie).

Scripts (dans ce dossier, journaux dans `logs/`) :
- `dual_trois_reseaux.py` : construction, degré utile, signe du poids, marge ;
- `rang_sans_polynome.py` : rang du système des parties rationnelles sans partie polynomiale ;
- `catalan_dual.py` : mesure de poids 2, schéma dual pour G/π², schéma « G seul ».

Ils réutilisent `../pistes_15-12/moteur_dual.py`.

## 1. Résultat principal : le gain 2/3 exige un poids qui croît comme t^{h/2}

On écrit le poids W = N(t)/D_A(t), avec D_A = ∏_{a∈A}(t + a²). On note g = deg N − |A| sa croissance :
- g ≥ 0 : W a une partie polynomiale de degré g ;
- g = −k < 0 : W = O(t^{−k}).

On impose que les moments μ(t^eW), pour e ≤ 2h−2, n'aient pas de partie rationnelle.

**Proposition D1.**
1. *[démontré]* Le degré utile est deg R ≤ min(h, (m−1)(|A|−h)), par la proposition 5.4. Un degré par nœud > 1/2 exige donc |A| < 2h.
2. *[observé, 186 ensembles de nœuds sur 186, h ≤ 9]* Sans partie polynomiale (g ≤ −1), le système des parties rationnelles est de rang plein |A| dès que |A| ≤ 2h−1. Les ensembles testés comprennent des répartitions variées sur les trois réseaux et des tirages au hasard. Il faut donc |A| ≥ 2h, et le degré par nœud vaut au plus 1/2.
3. *[conséquence]* Si ce rang plein est vrai en général, un degré par nœud égal à 2/3 − ε exige une partie polynomiale de degré g ≥ 2h−1−|A| ≈ h/2. Un poids borné ou décroissant, comme celui de Fauzan ou de Davidson–Raja, retombe à 1/2 + O(1/h).

**Pourquoi c'est rédhibitoire.** Dans ces schémas, la petitesse vient d'un poids qui décroît (beaucoup de pôles, peu de zéros). Un poids qui croît comme t^{h/2} multiplie chaque moment μ(t^{e+g}) par un facteur factoriel. Le gain 2/3 est donc payé exactement là où il faudrait gagner.

**Mesures [certifié pour les degrés, non certifié pour les marges].** Pour h = 4, 6, 8 et chaque croissance g, avec |A| = 2h−1−g :

| h | g | \|A\| | deg R | degré/nœud | marge/h² |
|---|---|---|---|---|---|
| 8 | −3 | 18 | 8 | 0,44 | +57,5 |
| 8 | −1 | 16 | 8 | 0,50 | +56,9 |
| 8 | 0 | 15 | 8 | 0,53 | +56,1 |
| 8 | +3 | 12 | 8 | 0,67 | +51,8 |

- La borne de la proposition 5.4 est atteinte dans tous les cas.
- Trois réseaux font mieux que deux à |A| égal : pour h = 8 et |A| = 12, la marge vaut +51,8 contre +56,9, et le degré par nœud 0,67 contre 0,33.
- Toutes les marges restent énormes : le schéma échoue nettement.
- La marge suit presque exactement log(dén.)/h² : |P(ρ)| n'est pas petit, puisque ces constructions n'ont ni zéros ni fenêtres.
- Le signe du poids sur [0, ∞) varie d'un cas à l'autre. La positivité n'est pas imposée par le schéma, il faudrait l'ajouter.

**Remarque.** Le réseau Z + ½ ne donne pas de quatrième facteur. Comme ζ(3, ½) = 7ζ(3), son facteur est X, comme pour Z. On a donc m ≤ 3 même sur tout le réseau des quarts (¼)Z.

## 2. Une identité utile [démontré]

Quand les parties rationnelles sont nulles, les moments de W·μ jusqu'à l'ordre 2h−2 coïncident avec ceux de la mesure discrète ν = Σ_a c_a a² ζ(3, {a}) δ_{−a²}, portée par les nœuds. Le déterminant de Hankel est donc celui de ν, et c'est exactement la formule de Cauchy–Binet de la proposition 5.4. Si W ≥ 0 sur [0, ∞), la forme quadratique p ↦ Σ_a ν_a p(−a²)² est définie positive sur les polynômes de degré < h, donc au moins h des ν_a sont positifs. La petitesse de det H_h(ν) ne peut alors venir que de compensations entre les termes de Cauchy–Binet. Je n'en tire pas de borne inférieure.

## 3. Calibrage Catalan

**Mesure de poids 2 [démontré, contrôlé à 10⁻⁴¹].** On pose μ₂(R) = ∫₀^∞ R(y²)(−y² f′(y)) dy, avec f = 1/(e^{2πy} − 1). Le poids −y²f′ est positif. On a :
- μ₂(tᵉ) = (−1)ᵉ B_{2e+2}/2 ;
- μ₂(1/(t+a²)) = (a/2) ζ(2,a) − 1/(4a) − 1/2. On l'obtient par une intégration par parties, puis par la formule de Hermite pour s = 2.

Avec ζ(2, ¼) = π² + 8G, ζ(2, ¾) = π² − 8G et ζ(2, 1) = π²/6, les nœuds portent les facteurs 1/6 (Z), 1 + 8Y (Z + ¼) et 1 − 8Y (Z + ¾), où Y = G/π². C'est la copie exacte du cas ζ(3)/π³, avec la constante Y = G/π² à la place de ρ.

**Ce que voit la classe de Fauzan :**

| constante | schéma | degré par nœud | statut |
|---|---|---|---|
| ζ(3) | Fauzan, nœuds entiers | 1 | connu |
| ζ(3)/π³ | coefficient commun (Th. 5.2) | ≤ 1/2 | démontré |
| ζ(3)/π³ | dual, poids borné ou décroissant | ≤ 1/2 | observé (rang plein) |
| ζ(3)/π³ | dual, poids croissant en t^{h/2} | ≤ 2/3 | démontré, atteint |
| **G** | « G seul » (parties π² tuées) | **≤ 1/2** | démontré : π² est présent sur les trois réseaux, et Vandermonde impose \|A\| ≥ 2h (rang contrôlé pour h ≤ 8) |
| **G/π²** | dual | ≤ 1/2 (poids borné) ; 2/3 (poids croissant) | même comportement que ζ(3)/π³ : borne atteinte, marges +56,9 à +58,2 pour h = 8 |

**Lecture.**
- La constante de Catalan G, dont l'irrationalité est annoncée par une autre voie (le déterminant mixte d'OpenAI), ne dépasse pas 1/2 dans cette classe : la classe de Fauzan ne la distingue pas de ζ(3)/π³.
- Cela prolonge à la classe de Fauzan le message de la proposition 4.1 de la note (même borne N/4 dans 𝒞_N) : la borne 1/2 mesure la classe, pas une difficulté propre à ζ(3)/π³.
- Le schéma dual ne peut pas viser G seul. Tuer à la fois les parties rationnelles et les parties en π² ne laisse que des multiples de G : le déterminant vaut alors G^h fois un rationnel, et ne contient aucune information.
- G/π², dont l'irrationalité est ouverte, est le jumeau exact de ζ(3)/π³ : mêmes facteurs, même borne, mêmes marges.

## 4. Réponse à la question 2 et suite

- **Réponse proposée.** Le gain 2/3 du schéma dual à trois réseaux est réel, mais seulement pour un poids qui croît comme t^{h/2}. Avec un poids borné ou décroissant, le degré par nœud retombe à 1/2. C'est observé sur 186 cas : le rang plein du système des parties rationnelles reste à démontrer. Sans zéros, toutes les constructions testées échouent nettement (marges de +17 h² à +66 h²).
- **Ce qui manque pour en faire un énoncé de la note :** une preuve du rang plein. On pourrait la chercher par un argument p-adique sur les sommes de Hurwitz partielles : le plus grand dénominateur premier n'apparaît que dans un nœud.
- **Calibrage Catalan :** G ≤ 1/2 dans la classe de Fauzan (démontré), et G/π² se comporte comme ζ(3)/π³. Cela peut entrer comme une remarque dans une future v0.9, si Sacha le souhaite.
