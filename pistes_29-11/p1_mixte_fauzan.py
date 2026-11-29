"""
Piste Q1 (déterminant mixte), volet COMPTAGE, dans la classe de Fauzan à nœuds entiers et en quarts (section 5 de la note).

Ligne i du déterminant mixte : un couple (W1_i, W2_i) de poids à pôles simples en x_a = -a^2, a in A,
de résidus normalisés rho1_a, rho2_a, tel que pour e = 0..h-1 (colonnes t^e) :
  (i)   pas de zeta(3) dans W2 :   sum_a T_a rho2_a x_a^e = 0
  (ii)  pas de pi^3 dans W1 :      sum_a S_a rho1_a x_a^e = 0
  (iii) coefficient commun :       sum_a T_a rho1_a x_a^e = sum_a S_a rho2_a x_a^e   (= b_e)
(T,S) = (1,0) sur Z, (28,1) sur Z+1/4, (28,-1) sur Z+3/4.
Hankel : mêmes conditions pour e <= 2h-2 et UN seul couple ; mixte : h couples indépendants, conditions pour e <= h-1.
On calcule exactement dim V (solutions) et dim de l'image b = (b_0..b_{h-1}) ; seules les lignes à b non nul portent
l'information transcendante. Comptage seulement : rien sur la petitesse.
"""
from flint import fmpq, fmpq_mat

def nodes(nZ, nQ):
    A = [(fmpq(j), 1, 0) for j in range(1, nZ + 1)] + [(fmpq(j) - fmpq(3, 4), 28, 1) for j in range(1, nQ + 1)]
    return A

def system(A, E):
    n = len(A)
    rows = []
    for e in range(E):
        r = [fmpq(0)] * (2 * n)
        for k, (a, T, S) in enumerate(A):
            r[n + k] = T * (-a * a) ** e            # (i) sur rho2
        rows.append(r)
        r = [fmpq(0)] * (2 * n)
        for k, (a, T, S) in enumerate(A):
            r[k] = S * (-a * a) ** e                # (ii) sur rho1
        rows.append(r)
        r = [fmpq(0)] * (2 * n)
        for k, (a, T, S) in enumerate(A):
            r[k] = T * (-a * a) ** e; r[n + k] = -S * (-a * a) ** e   # (iii)
        rows.append(r)
    return rows

def rank(rows, ncols):
    if not rows:
        return 0
    return fmpq_mat(len(rows), ncols, [x for r in rows for x in r]).rank()

def dims(nZ, nQ, E):
    A = nodes(nZ, nQ); n = len(A)
    S = system(A, E)
    dV = 2 * n - rank(S, 2 * n)
    # sous-espace b = 0 : on ajoute les lignes b_e = sum S rho2 x^e = 0
    B = []
    for e in range(E):
        r = [fmpq(0)] * (2 * n)
        for k, (a, T, Sa) in enumerate(A):
            r[n + k] = Sa * (-a * a) ** e
        B.append(r)
    d0 = 2 * n - rank(S + B, 2 * n)
    return dV, dV - d0

print("nZ = nQ = m nœuds de chaque sorte ; E = nombre de moments contraints")
print(" m |  Hankel : plus grand h avec un couple b≠0 (E=2h-1) |  mixte : plus grand h avec dim(image b) >= h (E=h)")
for m in range(1, 13):
    hH = 0
    while dims(m, m, 2 * (hH + 1) - 1)[1] >= 1:
        hH += 1
    hM = 0
    while dims(m, m, hM + 1)[1] >= hM + 1:
        hM += 1
    print(f"{m:2d} | Hankel h_max = {hH:2d} (borne Th. 5.2 : {m}) | mixte h_max = {hM:2d}", flush=True)
