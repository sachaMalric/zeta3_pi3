# Copie à l identique de zeta3_pistes/fq.py (29/11/2026), pour que pistes_29-11 soit autonome.
# Fauzan/Prevost positive measure nu_3, Hankel det with nodes a_j = j - s (s=0 integer, s=3/4 -> 1/4,5/4,...)
import sys, math, time
from flint import fmpq, fmpq_poly, fmpq_mat, fmpz
import mpmath as mp
def run(K,N,r,s,k=3):
    h=K-N
    a=[None]+[fmpq(j)-s for j in range(1,K+1)]
    a0=fmpq(1)-s
    # H_a = sum_{v=0}^{m-1} (a0+v)^-k for a=a0+m
    H=[None]*(K+1); acc=fmpq(0)
    for j in range(1,K+1):
        H[j]=acc; acc+= 1/(a[j]**k)
    DN=fmpq_poly([1])
    for j in range(1,N+1): DN*=fmpq_poly([a[j]**2,1])
    num0=DN**(r-1)
    Q=fmpq_poly([1])
    for j in range(N+1,K+1): Q*=fmpq_poly([a[j]**2,1])
    def mom(e):  # mu(t^e), k=3 general
        return (-1)**e*fmpq.bernoulli(2*e+2)*fmpq(math.factorial(2*e+k),math.factorial(k-1)*math.factorial(2*e+2))
    # residues of D_N^{r-1}/Q at -a_j^2
    dQ=Q.derivative()
    res={j: num0(-a[j]**2)/dQ(-a[j]**2) for j in range(N+1,K+1)}
    Aev=[];Bev=[]
    for e in range(2*h-1):
        num=num0*fmpq_poly([0]*e+[1])
        q,_=divmod(num,Q)
        A=fmpq(0);B=fmpq(0)
        for i,c in enumerate(q.coeffs()): A+=c*mom(i)
        for j in range(N+1,K+1):
            c=res[j]*(-a[j]**2)**e
            aj=a[j]
            B+=c*aj**(k-1)
            A+=c*(-aj**(k-1)*H[j]-1/(2*aj)-fmpq(1,k-1))
        Aev.append(A);Bev.append(B)
    # det(A+XB) via interpolation
    xs=list(range(h+1)); vals=[]
    for x in xs:
        M=fmpq_mat(h,h,[Aev[i+l]+x*Bev[i+l] for i in range(h) for l in range(h)])
        vals.append(M.det())
    return lagrange(xs,vals),h
def lagrange(xs,ys):
    P=fmpq_poly([0])
    for i,xi in enumerate(xs):
        L=fmpq_poly([1]); d=fmpq(1)
        for j,xj in enumerate(xs):
            if j!=i: L*=fmpq_poly([-xj,1]); d*=(xi-xj)
        P+=L*(ys[i]/d)
    return P

def margin(P,h,xi):
    cs=P.coeffs()
    from math import gcd, lcm
    D=1
    for c in cs: D=lcm(D,int(c.q))
    ints=[int(c.p)*(D//int(c.q)) for c in cs]
    g=0
    for v in ints: g=gcd(g,abs(v))
    ints=[v//g for v in ints]
    base=int(max(len(str(abs(v))) for v in ints if v))+len(ints)
    extra=60
    while True:
        mp.mp.dps=base+extra
        X=xi()
        val=mp.fsum(mp.mpf(v)*X**i for i,v in enumerate(ints))
        if val!=0 and -float(mp.log10(abs(val)))+base < base+extra-40: break
        extra*=2
    return float(mp.log(abs(val))), float(mp.log(abs(val)))/h**2, val>0
XI={'0':lambda: mp.zeta(3), '3/4':lambda: mp.zeta(3,mp.mpf(1)/4), '1/4':lambda: mp.zeta(3,mp.mpf(3)/4), '1/2':lambda: mp.zeta(3,mp.mpf(1)/2)}
if __name__=="__main__":
    import sys,time
    K,N,r=map(int,sys.argv[1:4]); ss=sys.argv[4]
    t=time.time()
    P,h=run(K,N,r,fmpq(ss))
    lv,m,pos=margin(P,h,XI[ss])
    print(f"s={ss} K={K} N={N} r={r} h={h}: log P(xi)={lv:.1f}  margin={m:+.4f}  pos={pos}  ({time.time()-t:.1f}s)",flush=True)
