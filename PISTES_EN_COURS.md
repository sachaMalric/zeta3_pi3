# Pistes en cours (mis à jour le 26/12/2026)

- **Version la plus récente de la note** : v0.9 du 26/12 (`note/note_obstruction_v09.tex` et `.pdf`), issue de la relecture critique de la v0.8 (`RELECTURE_v09.md`), avec le corollaire `note/corollaire_independance.pdf` mis à jour. La lettre v0.9 est hors du dépôt public. Les professeurs ne sont pas encore contactés.
- **Contexte (§1.1 et §2.2 de la v0.9)** : annonce d'OpenAI (12/12/2026) sur l'indépendance algébrique de π, ζ(3), ζ(5), …, compilée indépendamment par A. Sutherland mais sans relecture humaine au 26/12. Le même dépôt annonce un exposant d'irrationalité 2 pour les périodes de courbes, ce qui donnerait μ(ζ(3)/π³) = 2 si ζ(3) est dans ce corps (non démontré dans le dépôt), sans constante. Reste ouvert dans tous les cas : une mesure d'irrationalité effective de ζ(3)/π³.
- Sources : `pistes_29-11/bilan.md`, `pistes_29-11/q3_lacunaire/bilan_q3.md`, `q4_symetrique/bilan_q4.md`, `q5_quarts/bilan_q5.md`. Le dossier `pistes_15-12/` (schéma dual de la proposition 5.4, scripts `moteur_dual.py` et `schema_dual.py`) n'a pas encore de bilan.

## Tableau des pistes

| Piste | Sujet | État | Résultat principal |
|---|---|---|---|
| Q1 | Déterminant mixte, comptage | fermée | 𝒞_N : K ≤ s(N+1)/(2s+1) + O(1) [démontré], égalité dans 8 cas [certifié]. Fauzan : il faut \|A\| ≥ 2h, aucun gain sur Hankel [démontré]. Ne sépare pas ζ(3)/π³ de Catalan. |
| Q1′ | Déterminant mixte, petitesse | ouverte | Non testée ; peu prometteuse sans structure de Gram (il faudrait une construction nouvelle). |
| Q2 | Autres nœuds (tiers, etc.) | fermée | Seul χ₋₄ donne π³ avec coefficient rationnel (P2.1) [démontré] ; le réseau des quarts est le seul sans parasite et le moins coûteux, c(4) = 8/3 (P2.2) [démontré]. |
| Q3 | Budget ⇒ petitesse, design lacunaire | en cours | Q3 telle que posée est fausse (Dirichlet) [démontré]. Lemme Q3.2 [démontré], Q3.3 conditionnelle [démontré sous hypothèses]. Échec certifié pour N ≤ 382 (G = 1) [certifié] ; asymptotique sous (H1) et v₂(T) = o(N). v₂(T) ≤ 2 log₂ N [observé]. Reste : congruence de type Lucas pour v₂(T). |
| Q4 | Moments symétriques, niveau 2 seul | en cours | K ≤ N/4 + O(1) pour toute F ayant un pôle impair (Q4.1) [démontré ; preuve complète en v0.9, th. 3.6 : L ≤ n_o − 2 si τσ = −1]. Les F à pôles sur 2ℤ atteignent K ≈ 3N/8 pour s ≥ 3 (rem. 3.7) [observé]. Seuil exact L_full ≈ s(N+1)/(2(s+1)) [observé], indépendance des s+1 familles à démontrer. |
| Q5 | Dénominateurs sur les quarts | en cours | Surcoût ≈ 4 h² : ≈ 2 h² de nouveaux premiers p ≡ 1 (4) [certifié] + part 2-adique ≈ log 2 · h², intrinsèque [démontré / heuristique confirmée]. Pas de phénomène de Zudilin visible. Reste : une borne inférieure. |
| Q6 (sect. 6, question 2) | Schéma dual à trois réseaux | en cours | Bilan du 26/12 dans `pistes_26-12/bilan_dual_catalan.md` : sans partie polynomiale, rang plein (186/186, h ≤ 9) ⇒ degré par nœud ≤ ½ ; le gain ⅔ exige un poids en t^{h/2} [observé] (observation 5.6 de la v0.9). Reste : démontrer le rang plein. Catalan : même schéma pour G/π² (remarque 5.3). |
| L | Deux fonctionnelles à la Lai (1, ζ(3), β(3)) | ouverte | Cœur ouvert (README, piste 3). |
| C | Statut de la preuve de Catalan | à vérifier | Vérifier que la note cite une preuve vérifiée (bilan §5). |
| — | r non affine ; viser ζ(3,¼)/ζ(3,¾) | fermées | Remarque 4.2 ; le quotient vaut (28x+1)/(28x−1) avec x = ζ(3)/π³. |

## Modifié depuis le dernier push

Note v0.9, `RELECTURE_v09.md`, dossiers `pistes_26-12/` et `relecture_v09/`, corollaire mis à jour (26/12).

## Prochaines actions (reprises de la mise à jour du 15/12)
- Sacha : lire `RELECTURE_v09.md` (choix laissés : titre, longueur, notations, nom d'auteur), relire la v0.9, choisir les destinataires, compléter et envoyer la lettre v0.9.
- Suivre le statut de l'annonce du 12/12.
- Écrire le bilan de `pistes_15-12/` (schéma dual), piste prioritaire.
