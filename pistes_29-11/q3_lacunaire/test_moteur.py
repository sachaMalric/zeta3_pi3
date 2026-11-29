from moteur import *
from flint import fmpq
import mpmath as mp
Q = lambda x: mp.mpf(int(x.p)) / int(x.q)
# tordu : N = 6, pôles pairs, s = 2, antisymétrique
N = 6
roots = [(fmpq(-N, 2), 1), (fmpq(1), 1), (fmpq(-N - 1), 1)]
poles = [p for p in range(0, N + 1, 2)]
C, re, im, par = forms(roots, poles, 2, True)
print("parasites", par)
val = Q(C) * mp.polylog(3, 1j) + Q(re) + 1j * Q(im)
print("formule", val, " direct", direct_sum(roots, poles, 2, True))
roots = [(fmpq(-N, 2), 1), (fmpq(1), 2), (fmpq(-N - 1), 2)]
C, re, im, par = forms(roots, poles, 3, True)
print("s=3 parasites", par, Q(C) * mp.polylog(3, 1j) + Q(re) + 1j * Q(im), direct_sum(roots, poles, 3, True))
roots = [(fmpq(1), 2), (fmpq(2), 2)]
poles = [0, 1, 2]
C, re, im, par = forms(roots, poles, 2, False)
print("contrôle parasites", par, Q(C) * mp.zeta(3) + Q(re), direct_sum(roots, poles, 2, False))
