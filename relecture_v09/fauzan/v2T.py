from math import comb, log2
M=1<<120
def v2(x):
    x%=M
    if x==0: return 999
    return (x & -x).bit_length()-1
worst=[];cnt=0
for n in range(31,1602,2):
    N=2*n; L=(2*(n+1)-3)//4
    T=sum((-1)**k*(n-2*k)*(comb(n,k)*comb(2*k+L,L)*comb(N-2*k+L,L))**2 for k in range(n+1))
    v=v2(T); cnt+=1
    if v>2*log2(N): worst.append((N,v,2*log2(N)))
    if v>2*L.bit_length(): print('depasse regle binaire',N,v,L)
print(cnt,'valeurs; violations de v2(T)<=2log2N :',worst[:10], len(worst))
