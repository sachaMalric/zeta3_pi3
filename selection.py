"""
Sélection d'un vecteur dans un noyau par un critère qui NE DÉPEND PAS de θ* = ζ(3)/π³.

Après réduction LLL de la matrice [Id | W·v_i] (v_i = vecteur des valeurs analytiques de la i-ème
base du noyau), chaque ligne réduite est (c, W·Σ c_i v_i). On trie les lignes par la norme de la
partie analytique ||Σ c_i v_i||², qui ne fait intervenir que la fonction rationnelle elle-même.

Mode « oracle » (ancien comportement, conservé uniquement pour comparaison) : parmi les candidats,
on garde celui qui minimise Φ, ce qui utilise la valeur numérique de θ*. Ce mode est biaisé et ne doit
pas servir de résultat.
"""

def candidates_by_analytic_norm(A_, D):
    """A_ : IntegerMatrix réduite par LLL, D colonnes de coefficients puis colonnes analytiques.
    Renvoie la liste des vecteurs de coefficients c (non nuls), triés par norme analytique croissante."""
    rows = []
    for i in range(A_.nrows):
        c = [int(A_[i, j]) for j in range(D)]
        if all(x == 0 for x in c):
            continue
        norm = sum(int(A_[i, j]) ** 2 for j in range(D, A_.ncols))
        rows.append((norm, i, c))
    rows.sort(key=lambda t: (t[0], t[1]))
    return [c for _, _, c in rows]
