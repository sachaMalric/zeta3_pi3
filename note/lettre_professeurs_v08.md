# Lettre d'accompagnement, version 0.8 (brouillon à adapter)

Deux variantes du premier paragraphe : l'une pour votre ancien professeur de prépa, l'autre pour le professeur du magistère de Nancy. Le reste est commun. Remplacez les crochets.

---

**Objet : trois questions sur une note de travail autour de ζ(3)/π³**

Bonjour [Madame / Monsieur] [Nom],

*Variante prépa :* J'ai été votre élève en [classe, année]. Je travaille depuis quelque temps, en dehors de tout cadre officiel, sur une question de théorie des nombres, et j'aimerais beaucoup avoir votre avis sur une courte note.

*Variante magistère :* Je me permets de vous écrire au sujet d'une courte note de théorie des nombres que j'ai rédigée de façon indépendante. J'aimerais avoir l'avis d'un mathématicien avant d'aller plus loin.

La question de départ est simple à énoncer : les déterminants de Hankel ont donné en 2026 l'irrationalité de ζ(5) (Fauzan) et l'indépendance de 1, ζ(3), ζ(4) (Lai). Pourquoi la même méthode ne s'adapte-t-elle pas à ζ(3)/π³ ? Le contexte a changé le 12 décembre : OpenAI a annoncé l'indépendance algébrique de π, ζ(3), ζ(5), …, avec une formalisation Lean mais sans relecture publiée à ce jour. Si ce résultat est confirmé, ζ(3)/π³ est transcendant (la note le déduit en une page, §2.2). Mais cette preuve est qualitative : elle ne donne aucune mesure d'irrationalité, alors que la méthode des déterminants en fournirait une. **La note ne prétend donc ni démontrer l'irrationalité, ni construire une telle mesure.** Elle démontre que, dans deux classes naturelles de constructions, exiger des approximations de ζ(3) et de π³ à coefficient commun divise le budget de paramètres (Théorème A, en première page). Elle montre aussi que la constante de Catalan, annoncée irrationnelle cette année par une autre méthode, subit exactement la même borne : l'obstruction décrit donc une limite de la méthode, pas une difficulté propre à ζ(3)/π³. Cette comparaison est l'objet de la section 4.

Plutôt qu'une relecture générale, je vous serais reconnaissant de votre avis sur trois questions précises :

1. **La généralité des énoncés.** Le Théorème A et le Théorème 5.2 sont-ils formulés avec la généralité exacte que leurs preuves autorisent ? Je crains d'avoir soit restreint inutilement les classes, soit énoncé plus que ce qui est démontré. En particulier, un « schéma dual » (proposition 5.4), qui annule les parties rationnelles au lieu des parties transcendantes, échappe au Théorème 5.2. Il retrouve une perte analogue par une factorisation, mais avec trois réseaux de nœuds la perte n'est plus d'un facteur deux. C'est là que la généralité de mes énoncés me paraît la plus fragile.
2. **La nouveauté.** L'adaptation du schéma de Fauzan à deux constantes à coefficient commun (section 5) apporte-t-elle quelque chose par rapport à la littérature (Prévost, Zudilin, Dauguet–Zudilin, et les déterminants à fenêtres de Davidson et Raja, parus en décembre 2026 sur la même mesure) ? Je n'ai pas pu consulter zbMATH ni MathSciNet.
3. **La forme.** Ces résultats justifient-ils une note autonome, ou leur intérêt est-il surtout méthodologique, par exemple comme section d'un travail plus large ou comme point de départ d'une des questions ouvertes de la section 6 ?

Même une réponse courte à l'une de ces trois questions m'aiderait beaucoup. Les deux premières pages suffisent pour se faire une idée de l'ensemble.

Si l'annonce du 12 décembre vous paraît changer l'intérêt de ces questions, je serais aussi très heureux de le savoir.

Je préfère être transparent sur la méthode : les calculs exacts, une partie des preuves et la rédaction ont été faits avec l'aide d'un assistant d'IA (Claude, d'Anthropic). J'ai vérifié chaque énoncé, et tous les résultats numériques se reproduisent avec les scripts du dépôt (annexe B). Deux relectures critiques indépendantes ont déjà conduit à corriger la certification numérique, à préciser le statut de chaque énoncé et à réorganiser la note. Les marges numériques de l'annexe A sont maintenant certifiées par arithmétique d'intervalles, ce qui prouve l'échec des constructions testées, et de rien de plus.

La section 6 indique aussi, pour chaque question ouverte, ce qui est déjà acquis. Pour la question 3 (constructions sans oracle), l'échec des constructions étudiées est certifié par le calcul pour chaque paramètre testé, et démontré asymptotiquement sous des hypothèses arithmétiques explicites que je ne sais pas établir. Si l'une d'elles vous paraît accessible, ou au contraire hors de portée, votre avis me serait précieux.

Je joins la note, suivie de ses annexes et des références.

Avec mes remerciements et mes respectueuses salutations,

Sacha [Nom]
[adresse électronique]
