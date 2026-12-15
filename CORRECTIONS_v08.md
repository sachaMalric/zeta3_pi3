# Corrections et vérifications du 15/12/2026 (version 0.8)

Revue de tous les fichiers du dossier avant la v0.8. Principe : les versions archivées de la note et des lettres (`note_obstruction.tex` = v0, `_v05`, `_v06`, `_v07`, `_v071`, et leurs lettres) **ne sont pas modifiées** ; leurs erreurs connues sont listées ici et corrigées dans la v0.8. Les documents de travail (README, obstruction.md, bilans) sont corrigés sur place, avec une mention **[Correction 15/12]** ou **[Précision 15/12]** à l'endroit concerné.

## 1. Ce qui a été revérifié
- **Les 42 commandes de `run_all.py`** ont été relancées (Python 3, sympy 1.14, mpmath 1.3, fpylll, python-flint 0.9). Les 42 journaux sont **identiques** aux journaux versionnés, aux dates et durées d'exécution près. Les journaux de `logs/` n'ont donc pas été remplacés.
- **Les 25 scripts des pistes** (`pistes_29-11/`, sous-dossiers `q3_lacunaire`, `q4_symetrique`, `q5_quarts`, et `pistes_15-12/`) ont été relancés : sorties identiques aux journaux. Pour `h1_chemin.py`, le journal ne garde que la fin de la sortie (l'import de `col.py` imprime d'abord sa propre démonstration) ; cette fin est identique.
- **Contrôles indépendants** : formule μ(1/(t+a²)) = a²ζ(3,a) − 1/(2a) − 1/2 du lemme 5.1 par intégration numérique (accord à 10⁻²⁹ pour a = 1, 2, ¼, ¾) ; ζ(3,¼) = 28ζ(3) + π³ et ζ(3,¾) = 28ζ(3) − π³ (à 10⁻²⁹ près) ; déterminant 11/3456 de la remarque 6.1 ; constantes c(f′) de la proposition P2.2 ; table ⌊s(N+1)/(2s+1)⌋ de P1.1 ; identité de Li₃(i).
- Le dossier du PC correspond au commit c1b7a97 de GitHub, plus les fichiers nouveaux du 15/12 (note v0.7.1, lettre v0.7.1, corollaire, `pistes_15-12/`).

## 2. Erreurs corrigées
| # | Fichier(s) | Erreur | Correction |
|---|---|---|---|
| 1 | note v0.7.1, question 3 ; `bilan_q3.md` §8 | « δ_N ≥ 0,998 pour tous les N testés » (ou « δ ≥ 0,9986 ») : faux pour N = 1 002, où δ = 72/73 ≈ 0,986. Le chiffre 0,999… est la proportion globale (1 mauvais premier sur 4 044). | « δ_N ≥ 0,986 pour chacun des N testés, un seul premier exceptionnel sur 4 044 » (note v0.8 et bilan). |
| 2 | note v0.7.1, question 3 ; `bilan_q3.md` §8 (tableau) | « L'échec du design est certifié pour chaque N testé (jusqu'à 40 002) » : le calcul exact complet ne va que jusqu'à N = 382 ; au-delà, la conclusion suppose (H1) et (H3). | Portée précisée dans la note v0.8 et dans le tableau du bilan. |
| 3 | `bilan_q3.md` §7 | « Φ/N ≥ +0,96 pour tous les N tels que δ(N) ≥ 0,36 » confond deux seuils : δ > 0,36 donne Φ > 0, et +0,96 correspond à δ = 1. | Remplacé par Φ/N ≥ 3δ/2 − 0,54, avec renvoi à la lacune (H3). |
| 4 | `pistes_29-11/bilan.md`, `bilan_q5.md` | « lemme 6.1 » pour le lemme des quarts : c'est le numéro de la note v0 ; dans la v0.5 (à laquelle ces bilans se réfèrent) c'est le lemme 5.4, et 5.5 dans la v0.8. | Numéros corrigés (3 occurrences + 1). |
| 5 | `README.md`, `obstruction.md` (correspondances) | « Lemme 10 = Lemme 6.1 » et « Observation 8 = Observation 3.6, pas un théorème » : obsolète depuis la v0.6 (borne asymptotique démontrée le 29/11 : Th. 3.6 ; valeur exacte observée : Obs. 3.7). | Correspondances mises à jour, avec la numérotation de chaque version. |
| 6 | `README.md`, `obstruction.md` | Renvoyaient à `note/note_obstruction.pdf` (v0, 8 pages) comme version de référence. | Renvoi à `note/note_obstruction_v08.pdf` ; versions antérieures signalées comme archives. |
| 7 | `README.md`, partie 2 | « succès quadratique (−0,94 par n²) » : cette valeur ne figure dans aucun journal ; les journaux donnent −0,99 à −1,10 (n = 24 à 12). | Correction en place. |
| 8 | `README.md`, partie 2 | « On l'a vu marcher à +2,3 » non marqué, alors que la valeur corrigée est +1,9. | Correction en place, avec le seuil mesuré (+3,0). |
| 9 | `README.md` (partie 3, point 7 des corrections) | Statut de Catalan laissé « à confirmer » alors que la note s'appuie depuis la v0.5 sur la preuve d'OpenAI du 24/09/2026. | Précision ajoutée. |
| 10 | note v0.7.1 et lettre v0.7.1 | « ζ(3)/π³, dont l'irrationalité est ouverte » : dépassé par l'annonce du 12/12/2026. | v0.8 : motivation recentrée sur la mesure d'irrationalité effective, nouveau §2.2 ; lettre v0.8. |
| 11 | note v0.7.1 | Références Brown et Carreira présentes dans la bibliographie mais jamais citées. | Citées dans la question 3 de la v0.8 (terme « design », problèmes d'équilibre). |
| 12 | note v0.7.1 | Quatre lignes trop longues (jusqu'à 14,6 pt dans la marge). | `\emergencystretch` dans la v0.8 ; il reste deux dépassements de moins de 5 pt. |
| 13 | `note/corollaire_independance.tex` | Renvoyait au « §2.2 de la note v0.7.1 » (la fonctionnelle d'hypothèse est au §2.3 dans la v0.8) ; avertissement LaTeX (résumé après le titre). | Renvois mis à jour, PDF recompilé. |

## 3. Erreurs connues dans les archives (non modifiées)
- **Lettre v0.7** : parlait de « question 3 » pour la question du budget, qui était la question 2 dans la v0.7 (corrigé dans la lettre v0.7.1).
- **Notes v0.5 à v0.7.1 et lettres correspondantes** : « l'irrationalité est ouverte » (dépassé, voir n° 10).
- **Note v0.7.1** : erreurs n° 1, 2, 11 et 12 ci-dessus.
- **Note v0** (`note_obstruction.tex`) : numérotation différente (quarts = lemme 6.1, moments symétriques = observation 3.6), conservée pour l'historique.
