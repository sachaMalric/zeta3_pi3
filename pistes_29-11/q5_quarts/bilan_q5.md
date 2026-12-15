# Q5 : où le schéma de Fauzan perd-il son contenu sur les quarts ? (06/12/2026)

Étiquettes : celles de `../bilan.md`. Le schéma étudié est le Hankel de Fauzan à un seul réseau (`../fq.py`). Il compare les nœuds entiers (cible ζ(3)) aux nœuds j − 3/4 (cible ζ(3,¼) = 28ζ(3) + π³). Le surcoût total, mesuré le 29/11, est d'environ +4 h².

| Script | Journal |
|---|---|
| `q5_par_premier.py` | `logs/q5_par_premier.log` |
| `q5_deux_adique.py` | `logs/q5_deux_adique.log` |

## 1. Décomposition du surcoût [certifié : valuations exactes, pour h = 20 et 24]

Le surcoût d'environ 4 h² se décompose en trois parts. Les deux premières sont des petits premiers (p ≤ K), la troisième des premiers moyens.

| Part | Contribution | Commentaire |
|---|---|---|
| p = 2 | +1,32 h² (h = 20) ; +1,11 h² (h = 24) | la plus grosse part des petits premiers |
| p impairs ≤ K | +0,74 h² ; +0,46 h² | 3, 5 et 7 surtout, parce que le contenu disparaît ; ce poste diminue quand h croît |
| premiers p ≡ 1 (4), K < p ≤ 4K | ≈ +2 h² | coût naturel du lemme 5.4 de la v0.5 (5.5 dans la v0.8), aucune compensation |

## 2. La part 2-adique s'explique par les différences de nœuds

**Identité [démontré].** On compare les différences de nœuds sur les deux réseaux :
- sur les entiers, a_j² − a_k² = (j − k)(j + k) ;
- sur les quarts, avec a = j − ¾, a_j² − a_k² = (j − k)(2j + 2k − 3)/2.

Le facteur 2j + 2k − 3 est impair. Chaque paire de nœuds perd donc environ 1 + v₂(j + k) ≈ 2 unités 2-adiques par rapport aux entiers. Ces différences sont celles qui figurent dans les résidus de Lagrange 1/∏(x_a − x_b).

**Modèle [heuristique] et mesure [certifié].** Si l'on somme cette perte sur les paires de pôles, on prédit un écart 2-adique d'environ log 2 · h² ≈ 0,69 h² asymptotiquement. Le modèle donne 0,58 à 0,65 h² pour les h testés.

| Cas | Écart 2-adique mesuré | Prédiction du modèle |
|---|---|---|
| N = 2, h = 10 et 14 | 0,80 et 0,62 h² | 0,58 et 0,60 h² |
| N = 4, h = 16 à 28 | 1,62 → 0,99 h² | 0,62 à 0,65 h² |

Pour N = 4, l'excès sur le modèle vaut à peu près une constante divisée par h² : environ 265 nats, quel que soit h. C'est un effet de bord des zéros d'ordre 4, sans incidence sur la limite [observé].

**Le coût est intrinsèque [démontré].** Un changement d'échelle t ↦ λt multiplie P(X) par une constante. Il ne change donc pas la normalisation primitive, et l'écart 2-adique ne peut pas être éliminé par un choix de variable.

## 3. Bilan et réponse à Q5

**Ce qui est expliqué.** Le surcoût asymptotique attendu est d'environ 2 h² (nouveaux premiers, sans compensation) + log 2 · h² ≈ 2,7 h². L'éventuel reste des petits premiers impairs semble tendre vers 0 [observé]. C'est plus que la marge négative de Fauzan pour ζ(3) (≈ −1,4 h²). Pour ce schéma, aucun phénomène de type Zudilin n'est donc visible.

**Ce qui n'est pas démontré.** Il manque une borne inférieure valable pour toute construction sur les quarts. Le modèle des paires ne vaut que pour ce schéma à nœuds réguliers. Q5 reste ouverte sous sa forme générale (question 4 de la v0.6). En revanche, la part 2-adique a désormais une cause identifiée.
