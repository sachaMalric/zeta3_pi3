"""Convergence de log|E_raw|/N (exact + évaluation haute précision) pour le design s=2, r=2 : comparaison au col (-0.5402)."""
import time
from scan1 import design_tordu
from moteur import forms, phi
for n in [31, 61, 91, 121, 181]:
    t = time.time()
    roots, poles, N, L = design_tordu(n, 2, 2)
    C, re, im, par = forms(roots, poles, 2, True)
    ln, ls, _ = phi(C, re, im, True)
    print(f"n={n} N={N} L={L}: Phi/N={ls/N:+.4f}  log(D/g)/N={ln/N:+.4f}  log|E_raw|/N={(ls-ln)/N:+.4f}  ({time.time()-t:.0f}s)", flush=True)
