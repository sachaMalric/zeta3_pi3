# Réponse au compte rendu critique, remarque par remarque

Version révisée : `note/note_obstruction.tex` / `.pdf` (9 pages). Numéros de la nouvelle note.

## Priorités 1 à 7

| Remarque | Ce qui a changé | Où |
|---|---|---|
| **P1. Coefficient commun : expliciter le facteur −3 et la normalisation** | Suivie. Nouvelle sous-section : si C est le coefficient réel de Li₃(i) et q = C/32, alors −(1/3)Re E = −α/3 + qζ(3) et Im E = β + qπ³ ont le même coefficient q. La « fonctionnelle d'hypothèse » Re E + 3r Im E = α + 3rβ est écrite explicitement. | §2.2 |
| **P2. Portée : moments monomiaux seulement** | Suivie. Le théorème principal est énoncé pour les moments tᵉ. Les moments symétriques ont leur propre sous-section, avec une observation limitée aux 78 cas calculés et l'indication de ce qui est démontré ou non. Les déterminants mixtes, les autres pondérations et les sommes multiples sont explicitement exclus. | §1.4 (point 3), §3.3, Obs. 3.6 |
| **P3. Détailler l'interpolation et la surjectivité** | Suivie. La preuve du Th. 3.3 fait maintenant une page : liste des 2s familles, formule explicite (3.1) des coefficients, structure triangulaire en r, puis injectivité et surjectivité étape par étape (Hermite sur les classes 0 et 2, Lagrange ailleurs), avec le décompte des conditions à chaque étape. La proposition de dimension donne aussi la bijection résidus ↔ numérateurs. | Prop. 3.2, Th. 3.3 |
| **P4. Catalan : démontrer ou présenter comme calibrage** | Démontrée. La borne Catalan découle de la même dualité (Prop. 4.1, preuve de 6 lignes). La section reste courte et présentée comme un calibrage ; la description de la preuve d'OpenAI tient en une phrase. | §4, Prop. 4.1 |
| **P5. N = borne des indices, pas nombre de pôles ; prudence sur les moments symétriques** | Suivie. N est défini comme la borne des indices (N+1 emplacements, éventuellement inoccupés). La comparaison avec Lai parle d'« emplacements de pôles ». Pour les symétriques, la formulation reprend celle du rapport : « une borne analogue est observée dans les cas calculés ». | §2.3, Cor. 3.4, Obs. 3.6 |
| **P6. Qualifier le numérique** | Suivie, et renforcée. Annexe A avec paragraphe « Statut » : rangs et dénominateurs exacts, évaluations numériques. Les marges du tableau Fauzan sont désormais **encadrées rigoureusement** (arithmétique d'intervalles, nouveau `certif.py`), alors que les familles de 𝒞_N restent marquées « non certifiées ». Le test de positivité par échantillonnage a été supprimé et aucune positivité n'est revendiquée. Il est écrit qu'un nombre fini de paramètres ne prouve rien d'universel. | Annexe A, §1.4 (point 5) |
| **P7. Références classiques et définition de la mesure** | Suivie. Ajouts : Apéry, Beukers, Ball–Rivoal, Zudilin (approche déterminantale), Dauguet–Zudilin, Prévost, Prévost–Rivoal, Whittaker–Watson. La mesure est définie (w(y) = y³f″(y), positive), et le Lemme 5.1 **démontre** μ(tᵉ) et μ(1/(t+a²)) par deux intégrations par parties et la formule de Hermite. | §1.2, §5.1, bibliographie |

## Résumé proposé (§10 du rapport)

Repris presque mot pour mot. Trois ajouts : la borne Catalan y est mentionnée (puisqu'elle est maintenant démontrée), « la borne est atteinte » pour la classe de Fauzan, et la dernière phrase précise que ces obstructions ne valent que pour les classes étudiées.

## Autres remarques

| Remarque | Ce qui a changé |
|---|---|
| Recentrer sur le comptage, titre | Nouveau titre : « Deux obstructions de comptage pour les approximations simultanées de ζ(3) et π³ à coefficient commun ». La liste des contributions met le comptage en tête. |
| Raccourcir les descriptions des travaux extérieurs | §1.2 ramené à un paragraphe. Toledo et Leibtag et al. ne sont plus cités (non nécessaires au propos). |
| Ajouter un encadré « ce que la note ne démontre pas » | §1.4, cinq points. |
| Numérique en annexe | Fait. Le corps de la note ne contient plus que des énoncés démontrés et une observation signalée comme telle. |
| Fauzan : séparer le théorème des exemples | Th. 5.2 (borne), Prop. 5.3 (atteinte), puis une phrase renvoyant au test numérique en annexe. |
| Fauzan : ne pas affirmer l'atteinte pour tout h sans preuve | L'atteinte est maintenant **démontrée pour tout h** (Prop. 5.3 : construction explicite avec πₐ = ∏(xₐ − x_b) et Vandermonde). |
| « agree test » numérique | Supprimé. L'identité P(ρ) = det[μ(t^{i+j}(W₁ − ρW₂))] est algébrique : les contraintes sont vérifiées exactement (assert sur ℚ), il n'y a plus rien à tester numériquement. |
| Chiffres de Litsey | Présentés comme « observations numériques, hors de sa preuve formelle », en annexe seulement. |
| Lemme des quarts | Inchangé sur le fond, mais l'énoncé dit maintenant explicitement qu'il s'agit d'une borne supérieure des dénominateurs naturels. |

## Points non suivis (ou suivis partiellement)

- **Observation sur les moments symétriques** : non transformée en théorème, car le cas où seul le niveau 2 est actif n'est pas démontré. Elle reste une observation et figure dans les questions ouvertes.
- **Variante dépendant de r** : conservée en remarque (Rem. 4.2) plutôt que supprimée. C'est la réponse naturelle à l'objection « une preuve par l'absurde peut dépendre de r ». Elle est démontrée hors d'un ensemble fini de r, et cette limite est dite.
