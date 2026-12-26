from dual import *
random.seed(1)
def tirage(nZ, n1, n3, borne=12):
    A = set()
    while len([a for a in A if a.q == 1]) < nZ: A.add(Q(random.randint(1, borne)))
    while len([a for a in A if a.q == 4 and (a*4) % 4 == 1]) < n1: A.add(random.randint(0, borne)+Q(1, 4))
    while len([a for a in A if a.q == 4 and (a*4) % 4 == 3]) < n3: A.add(random.randint(0, borne)+Q(3, 4))
    return sorted(A)
print('(i) rang sans partie polynomiale (degQ=-1), |A|<=2h-1 :')
for h in [2, 3, 4]:
    for _ in range(4):
        n = random.randint(h, 2*h-1); parts = [random.randint(0, n) for _ in range(2)]; parts.sort()
        A = tirage(parts[0], parts[1]-parts[0], n-parts[1])
        M = systeme(A, -1, h)
        print('  h=%d |A|=%d rang=%d (plein=%s)' % (h, len(A), M.rank(), M.rank() == len(A)))
print('(ii) rang combiné avec Q de degré g < 2h-1-|A| :')
for h in [3, 4]:
    for n in range(h, 2*h-1):
        for g in range(0, 2*h-1-n):
            A = tirage(n//3, n//3, n-2*(n//3))
            M = systeme(A, g, h)
            print('  h=%d |A|=%d g=%d inconnues=%d rang=%d' % (h, n, g, n+g+1, M.rank()))
print('(iii)-(iv) noyau à |A|+degQ+1=2h, Cauchy-Binet, nombre de c_a non nuls :')
for h in [2, 3, 4]:
    for n in [h, (3*h)//2, 2*h-1]:
        A = tirage(n//3, n//3, n-2*(n//3)); g = 2*h-1-n
        ns = systeme(A, g, h).nullspace()
        v = ns[0]; c = list(v[:n])
        Pd = P_direct(A, c, h); Pc = P_CB(A, c, h)
        fac = sp.factor_list(sp.Poly(Pd, X))
        print('  h=%d |A|=%d g=%d dimnoyau=%d c_a non nuls=%d CB ok=%s degP=%s facteurs=%s' % (
            h, n, g, len(ns), sum(1 for x in c if x != 0), sp.expand(Pd-Pc) == 0, sp.degree(Pd, X),
            [(str(f.as_expr()), m) for f, m in fac[1]]))
