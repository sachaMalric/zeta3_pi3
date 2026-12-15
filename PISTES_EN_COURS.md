# Pistes en cours (mis à jour le 15/12/2026)

Ce fichier résume où en est la recherche et ce qui reste à faire. Il est mis à jour à chaque séance de travail ; l'historique détaillé est dans `README.md`, `pistes_29-11/bilan.md` et `CORRECTIONS_v08.md`.

## Où on en est
- **Note v0.8** (`note/note_obstruction_v08.pdf`, 16 pages) et **lettre v0.8** (`note/lettre_professeurs_v08.md`). Les professeurs ne sont pas encore contactés.
- **Nouveau contexte (12/12/2026).** OpenAI annonce que π, ζ(3), ζ(5), … sont algébriquement indépendants sur ℚ̄ (dépôt `openai/math`, commit 2c4c41bc2 ; formalisation Lean dont l'énoncé est fidèle et la preuve sans `sorry`, non compilée par nous ; aucune relecture humaine publiée, statut « unchecked »). Méthode : conjecture des périodes de Grothendieck pour les motifs de Tate mixtes sur ℤ, via un théorème d'orbite pour la monodromie 2-adique et un argument de densité.
- **Conséquence démontrée ici** (`note/corollaire_independance.pdf`, et §2.2 de la note) : sous la seule hypothèse « π et ζ(3) algébriquement indépendants sur ℚ », ζ(3)/π³ est irrationnel et même transcendant, 1, ζ(3), π³ sont linéairement indépendants sur ℚ̄, et Li₃(i) est transcendant.
- **Ce qui reste ouvert même si l'annonce est confirmée** : une **mesure d'irrationalité** de ζ(3)/π³ (la preuve annoncée n'est pas effective), et tout ce qui concerne la constante de Catalan (période de niveau 4, non couverte).

## Pistes ouvertes
| Piste | Contenu | État |
|---|---|---|
| **A. Note centrée sur la mesure effective** | Recadrer la motivation : pourquoi les constructions de Hankel à coefficient commun, qui donneraient une mesure, sont bloquées dans 𝒞_N et dans la classe de Fauzan. | **Faite dans la v0.8** (§1.1, §2.2, préambule de la section 6). À relire par Sacha. |
| B. ζ(3) période de courbe ? | L'énoncé Lean `CurvePeriodApproximation` du même dépôt donne l'exposant d'irrationalité 2 pour les périodes de courbes. Si ζ(3)/π³ s'y ramenait, on aurait μ = 2. Rien n'indique que ce soit le cas. | Non commencée, spéculative. |
| C. Niveau 4 (Catalan) | Étendre la méthode d'OpenAI au niveau 4 donnerait la transcendance de G. Obstacle identifié : densité 2-adique dans le cas non ramifié. | Non commencée, hors de portée probable. |

## Questions ouvertes de la note (section 6)
1. **Déterminant mixte** : construction structurée dans 𝒞_N (noyau sur ℤ pour ζ(3), noyau tordu par χ₋₄ pour β(3)) dont on mesure la petitesse.
2. **Schéma dual à trois réseaux** (proposition 5.4) : seul cas où le degré par nœud peut dépasser 1/2 (jusqu'à 2/3). Tester une construction avec zéros ou fenêtres et un poids positif.
3. **Budget ⇒ petitesse, sans oracle** : pour le design lacunaire s = 2, l'échec est certifié par calcul exact pour N ≤ 382 et démontré asymptotiquement sous (H1), v₂(T) = o(N) et log G = o(N). Prochaine étape : congruence de type Lucas pour v₂(T) (`pistes_29-11/q3_lacunaire/bilan_q3.md`, §10–11).
4. **Moments symétriques** : démontrer le seuil exact (indépendance des s+1 familles quand τσ = 1).
5. **Dénominateurs sur les quarts** : borne inférieure ; la part 2-adique est expliquée (`pistes_29-11/q5_quarts/bilan_q5.md`).

## Prochaines actions
- Sacha : relire la v0.8 (surtout §1.1, §2.2 et la section 6), puis choisir les destinataires et envoyer la lettre v0.8.
- Suivre le statut de l'annonce du 12/12 (relecture, compilation indépendante du Lean) et mettre à jour §1.1 et §2.2 en conséquence.
- Si une piste de recherche est reprise : question 2 (schéma dual à trois réseaux) en priorité, c'est la seule où le comptage laisse une marge.
