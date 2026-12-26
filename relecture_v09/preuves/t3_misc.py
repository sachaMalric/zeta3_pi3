import lib
def system(N,s,M,target,dec=True):
    Ps=[lib.monomial(e) for e in range(M+1)]
    rows=lib.target_rows(N,s,Ps,target)
    if dec: rows+=lib.dec_rows(N,s,M)
    return rows
# Prop 3.2 : s=2, admissible sans décroissance
bad=[]
for N in range(1,25):
    n=lib.counts(N); ne=n[0]+n[2]; no=n[1]+n[3]
    for M in range(0,N+3):
        d=2*(N+1)-lib.rank(system(N,2,M,'z3pi3',dec=False),2*(N+1))
        pred=max(0,2*ne-M-1)+2*max(0,no-M-1)
        if d!=pred: bad.append((N,M,d,pred))
print('Prop3.2 anomalies',bad)
# Catalan Prop 4.1
bad=[];Kmax={}
for s in [2,3,4]:
    for N in range(1,26):
        n=lib.counts(N); ne=n[0]+n[2]; no=n[1]+n[3]
        for M in range(0,max(ne,no)+1):
            rows=system(N,s,M,'catalan'); nc=s*(N+1); rk=lib.rank(rows,nc)
            assert len(rows)==2*s*(M+1)
            if M+1<=min(ne,no) and rk!=len(rows): bad.append(('ind',s,N,M))
            if M+1>=max(ne,no) and rk!=nc: bad.append(('nul',s,N,M))
            if M%2==0 and rk<nc: Kmax[(s,N)]=M//2+1
print('Catalan anomalies',bad)
print('Catalan Kmax s=2 N=12,17,24:',Kmax[(2,12)],Kmax[(2,17)],Kmax[(2,24)])
# zeta3/pi3 Kmax for comparison
for N in [12,17,24]:
    K=1
    while True:
        M=2*K-2; rows=system(N,2,M,'z3pi3'); 
        if lib.rank(rows,2*(N+1))==2*(N+1): break
        K+=1
    print('z3pi3 Kmax N=',N,K-1)
