# Deux obstructions de comptage pour ζ(3)/π³

*[English summary below](#english-summary)*

En 2026, les déterminants de Hankel ont donné l'irrationalité de ζ(5) (Fauzan) et l'indépendance linéaire de 1, ζ(3), ζ(4) (Lai). Ce dépôt étudie pourquoi la même méthode ne s'adapte pas directement à ζ(3)/π³.

**À lire en premier : [la note, version 0.9 (PDF, 19 pages)](note/note_obstruction_v09.pdf).** Les deux premières pages suffisent pour se faire une idée.

## Résultat principal

Exiger des approximations de ζ(3) et de π³ à coefficient commun, par le trilogarithme au point i, réduit la taille possible du déterminant :

| Dans la classe étudiée | Taille K du déterminant |
|---|---|
| ζ(3) seul | jusqu'à N + 1 |
| Preuve de Lai pour 1, ζ(3), ζ(4) (même géométrie de pôles) | N/2 |
| ζ(3) et π³ à coefficient commun | au plus ⌊N/4⌋ + 1, borne atteinte (théorème A) |
| Constante de Catalan | au plus N/4 + O(1) (proposition 4.1) |

La constante de Catalan, annoncée irrationnelle en 2026 par une autre méthode, subit la même borne. L'obstruction décrit donc une limite de la méthode, pas une difficulté propre à ζ(3)/π³.

## Ce que ce dépôt ne démontre pas

- **L'irrationalité de ζ(3)/π³.** Elle découlerait de l'indépendance algébrique de π, ζ(3), ζ(5), …, annoncée par OpenAI le 12 décembre 2026 et sans relecture humaine publiée au 26 décembre (§1.1 et §2.2 de la note). Cette annonce ne donne aucune mesure d'irrationalité effective, et c'est la question que vise la note.
- **L'échec de toute construction par déterminants.** Les théorèmes bornent un nombre de paramètres dans deux classes précises.

La note indique le statut de chaque énoncé : démontré, certifié par le calcul ou seulement observé.

## Refaire les calculs

Il faut Python 3.10 ou plus.

```
pip install sympy mpmath python-flint
python 01_validation.py          # contrôle du moteur exact, quelques secondes
python run_all.py --list         # liste des 41 commandes
python run_all.py o2_quarts      # une seule commande
python run_all.py                # tout, 5 à 10 minutes sur 4 cœurs
```

`run_all.py` écrit un journal par commande dans `logs/`. Quatre scripts demandent aussi `fpylll` : sous Windows, l'installer par conda ou WSL. `run_all.py` signale comme « SAUTÉE » une commande dont une dépendance manque. Les versions testées sont dans [requirements.txt](requirements.txt).

## Où trouver quoi

| Chemin | Contenu |
|---|---|
| [`note/`](note/) | La note (LaTeX et PDF) et le [corollaire sur l'indépendance algébrique](note/corollaire_independance.pdf). La v0.9 fait foi ; `note_obstruction` (v0) et v05 à v08 sont des archives. |
| [`obstruction.md`](obstruction.md) | Énoncés et preuves en version de travail. |
| [`PISTES_EN_COURS.md`](PISTES_EN_COURS.md) | État de chaque piste : ouverte, en cours ou fermée. |
| [`RELECTURE_v09.md`](RELECTURE_v09.md) | Relecture critique de la v0.8 et corrections de la v0.9. |
| [`CORRECTIONS_v08.md`](CORRECTIONS_v08.md) | Vérifications et erreurs corrigées avant la v0.8. |
| [`JOURNAL.md`](JOURNAL.md) | Journal détaillé des essais : familles testées, tableau des mesures, impasses. |
| `forms.py`, `hankel.py`, `certif.py` | Moteur exact, déterminants de Hankel, encadrements par intervalles. |
| `obstruction_check.py`, `obstruction_general.py`, `calibrage.py`, `th8_etendu.py` | Vérification exacte des énoncés de comptage. |
| `fauzan_paire.py`, `fauzan_mixte.py`, `o2_quarts.py` | Classe de Fauzan et réseau des quarts. |
| `01_…` à `06_…`, `famille_*.py`, `twist*.py`, `rescue*.py` | Constructions testées et contrôles sur ζ(3) et Catalan. |
| `pistes_29-11/`, `pistes_15-12/`, `pistes_26-12/` | Explorations datées, avec leurs journaux. |
| `relecture_v09/` | Scripts indépendants de la relecture du 26/12. |

## English summary

In 2026, Hankel determinants gave the irrationality of ζ(5) (Fauzan) and the linear independence of 1, ζ(3), ζ(4) (Lai). This repository studies why the method does not carry over directly to ζ(3)/π³. We prove that asking for approximations of ζ(3) and π³ with a common coefficient limits the determinant to size ⌊N/4⌋ + 1, against N + 1 for ζ(3) alone in the same class and N/2 in Lai's proof. Catalan's constant meets the same bound, so the obstruction is a limit of the method and not of the number. The repository does **not** prove that ζ(3)/π³ is irrational. The [note](note/note_obstruction_v09.pdf) is in French, and the scripts regenerate the computations it cites.

## Auteur

Sacha Malric. Les calculs exacts, une partie des preuves et la rédaction ont été faits avec l'aide de Claude (Anthropic).
