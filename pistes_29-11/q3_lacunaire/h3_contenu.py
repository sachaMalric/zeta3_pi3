"""Q3, hypothèse (H3) : aucun premier ne divise à la fois les numérateurs de q, re/3 et im (design tordu lacunaire s = 2, r = 2).
Calcul exact de G = pgcd des trois numérateurs. Contrôle annexe : T(L) n'a pas de forme close (gros facteurs premiers)."""
import math
from math import comb
from sympy import factorint
from moteur import forms
from scan1 import design_tordu
print("G = pgcd(num q, num re/3, num im) :")
for n in list(range(11, 100, 4)) + list(range(101, 200, 10)):
    roots, poles, N, L = design_tordu(n, 2, 2)
    C, re, im, _ = forms(roots, poles, 2, True)
    G = 0
    for v in (C/32, re/3, im): G = math.gcd(G, abs(int(v.p)))
    print(f"   N={N:4d} : G = {G}", flush=True)
print("\nT(L) : plus grand facteur premier (une forme close n'aurait que des facteurs <= ~8L)")
for L in range(1, 13):
    n = 2*L + 1; Nn = 2*n
    t = sum((-1)**k*(n-2*k)*(comb(n,k)*comb(2*k+L,L)*comb(Nn-2*k+L,L))**2 for k in range(n+1))
    print(f"   L={L:2d} : signe {'+' if t > 0 else '-'}, plus grand facteur premier {max(factorint(abs(t)))}")
