"""(H1) : valeurs exactes de E_N (moteur exact, évaluation haute précision), design s=2, r=2 : log|E_N|/N + 0,5402 et arg E_N."""
import sys; sys.path.insert(0,'.')
from scan1 import design_tordu
from moteur import forms
import mpmath as mp
mp.mp.dps=60
Q=lambda x: mp.mpf(int(x.p))/int(x.q)
for n in range(31,200,2):
    roots,poles,N,L=design_tordu(n,2,2)
    C,re,im,par=forms(roots,poles,2,True)
    mp.mp.dps=60+int(N*1.5)
    E=Q(C)*mp.polylog(3,1j)+Q(re)+1j*Q(im)
    print(n,N,L, float(mp.log(abs(E))/N)+0.540184, float(mp.arg(E)))
