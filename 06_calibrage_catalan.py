"""Même construction (famille B, a=3) : approximations simultanées de Catalan G et pi^2 (Li_2(i) = -pi^2/48 + iG)."""
from importlib import import_module
B = import_module("05_famille_B_pas4")
from forms import *
import mpmath as mp, math
for n in [8,16,24,32]:
    a, e = 3, 1
    Z = (a*(n+1)-2-e)//2
    P = B.build(n,a,Z,e)
    fr = reduce_pi(weighted_sum(P,B.RE)); fi = reduce_pi(weighted_sum(P,B.IM))
    g,p = (fr,fi) if 'beta(2)' in fr else (fi,fr)
    D = B.lcmden(g); D = D*B.lcmden(p)//math.gcd(D,B.lcmden(p)); G = 0
    for f in (g,p):
        for v in f.values(): G = math.gcd(G,(v*D).numerator)
    L = max(abs(numeric(g,1500)),abs(numeric(p,1500)))
    print(f"n={n}: base G={sorted(g)} / {sorted(p)}  ratio={p['pi^2']/g['beta(2)']}  Q={(math.log(D)-math.log(G)+float(mp.log(L)))/n:+.3f}")
