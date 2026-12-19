"""Scan: factor sum_s (-1)^s q^(a s^2 + b s) [2n; n+2s] for small (a,b).
Key finding: (a,b)=(3,+-1) gives (-q;q)_n (Slater C1, (B1)); (1,1) gives q^C(n,2)(-q;q)_n ((B1'));
(5,-1) (AvEH side) and (-1,1) (D1 side, see finite7.py) do not factor."""
from qlib import tee_output as _tee; _tee(__file__)
import sympy as sp
q=sp.symbols('q')
def qb(n,k):
    if k<0 or k>n: return 0
    return sp.Mul(*[(1-q**(n-i)) for i in range(k)])/sp.Mul(*[(1-q**(i+1)) for i in range(k)])
for a,b in [(3,1),(3,-1),(1,1),(1,0),(2,1),(5,-1),(4,1),(-1,1)]:
    print('alpha_{2s}=(-1)^s q^(%d s^2 + %d s)'%(a,b))
    for n in range(0,7):
        P=sp.expand(sp.cancel(sum(sp.Integer(-1)**s*q**(a*s*s+b*s)*qb(2*n,n+2*s) for s in range(-n,n+1))))
        print('  ',n,sp.factor(P))
