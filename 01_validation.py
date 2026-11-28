from forms import *
import mpmath as mp
for n in [2,3,4]:
    A = ball_rivoal_pf(n, 4, 1)
    # integer t sums
    for name, w in [("Σ R(t)",[1,1,1,1]), ("Σ (-1)^t R(t)",[1,-1,1,-1]), ("Re Σ i^t R(t)",[1,0,-1,0][::-1] if False else [1,0,-1,0]), ]:
        pass
    tests = {
      "int  Σ R(t)": (A, [1,1,1,1]),
      "int  Σ(-1)^t R(t)": (A, [1,-1,1,-1]),   # w[t%4]: t%4=0 ->1, 1->-1 ...
      "int  Re Σ i^t R(t)": (A, [1,0,-1,0]),
      "int  Im Σ i^t R(t)": (A, [0,1,0,-1]),
      "half Σ R(k+1/2)": (to_m_variable(A), [0,1,0,1]),
      "half Σ(-1)^k R(k+1/2)": (to_m_variable(A), [0,1,0,-1]),
    }
    print("n =",n)
    for name,(P,w) in tests.items():
        f = weighted_sum(P,w)
        num = numeric(f); d = direct_sum(P,w)
        print(f"  {name:24s} err={mp.nstr(num-d,3):>8s}  basis={sorted(reduce_pi(f).keys())}")
