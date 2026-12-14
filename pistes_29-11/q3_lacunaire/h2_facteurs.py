"""(H2) : taille et facteurs premiers de S(m)."""
import sys; sys.argv=['x']
exec(open('h2_reduction.py').read().split('# test')[0])
from sympy import factorint
import math
for m in list(range(1, 40, 2)) + [55, 99, 151]:
    s = S(m)
    f = factorint(abs(s.numerator), limit=10**6)
    big = max(f) if f else 1
    print(m, "log|num|=%.1f" % math.log(abs(s.numerator)) if s.numerator else "ZERO", "plus grand facteur", big, " facteurs > m:", sorted(p for p in f if p > m)[:6], " dén:", factorint(s.denominator))
