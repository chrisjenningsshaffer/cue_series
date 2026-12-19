"""Exact verification of the identifications of F_{1/n} through q^T."""
import sys, math, time
from fractions import Fraction as Fr
from ser import S, qpoch_inf, inv_qpoch_inf, rank1_nahm
from fser import cached
T = int(sys.argv[1]) if len(sys.argv) > 1 else 300
ns = [int(a) for a in sys.argv[2:]] or [1, 2, 4, 7]

def Fn(n):
    raw = cached(Fr(1, n), T); N = raw[0]; assert raw[1] == 0
    return N, S(N, T, raw[2])

def theta(N, a, cond=lambda m: True):
    """sum_{m in Z, cond} q^{a m^2}"""
    s = S(N, T); M = int(math.isqrt(int(T/a)+1)) + 2
    for m in range(-M, M+1):
        if cond(m) and a*m*m < T: s = s + S.mono(N, T, a*m*m)
    return s

def prod_pm(N, terms):
    """prod over (sign, a, step): sign=+1: (q^a;q^step)_oo ; -1: 1/(...) ; for (-q^a;q^step) use ('neg', a, step)."""
    s = S.mono(N, T, 0)
    for kind, a, step in terms:
        if kind == 1: s = s*qpoch_inf(N, T, a, step)
        elif kind == -1: s = s*inv_qpoch_inf(N, T, a, step)
        elif kind == 'neg':   # (-q^a; q^step)_oo = (q^{2a};q^{2step})/(q^a;q^step)
            s = s*qpoch_inf(N, T, 2*Fr(a), 2*Fr(step))*inv_qpoch_inf(N, T, a, step)
    return s

def check(n):
    N, F = Fn(n)
    if n == 1:
        R = rank1_nahm(N, T, 1, 0, lambda j: j % 2 == 0)
        name = "sum_{j even} q^{j^2/2}/(q)_j"
    elif n == 2:
        # (-q^{1/2};q)_oo G(-q^{1/2}) = prod_{m=3,5,7 mod 10}(1+t^m) / prod_{m = 4,6 mod 10}(1-t^m), t=q^{1/2}
        R = S.mono(N, T, 0)
        for r in (3, 5, 7):
            R = R*prod_pm(N, [('neg', Fr(r, 2), 5)])
        for r in (4, 6):
            R = R*prod_pm(N, [(-1, Fr(r, 2), 5)])
        name = "(-q^{1/2};q)_oo G(-q^{1/2})"
    elif n == 4:
        R = theta(N, Fr(5, 4))*inv_qpoch_inf(N, T)
        name = "sum_k q^{5k^2/4} / (q)_oo"
    elif n == 7:
        X0 = rank1_nahm(N, T, 1, 0, lambda j: j % 2 == 0)
        X1 = rank1_nahm(N, T, 1, 0, lambda j: j % 2 == 1)
        R = (X0*theta(N, Fr(1, 14), lambda m: m % 2 == 0) + X1*theta(N, Fr(1, 14), lambda m: m % 2 == 1))*inv_qpoch_inf(N, T)
        name = "(1/(q)_oo) sum_{j>=0, m = j mod 2} q^{j^2/2 + m^2/14}/(q)_j"
    elif n == 6:
        # (-q^{1/2};q)_oo [A7 - q A2 + 2 q^{2/3} A3] / (q)_oo,  A_a = (q^a, q^{15-a}, q^15; q^15)_oo
        A = lambda a: qpoch_inf(N, T, a, 15)*qpoch_inf(N, T, 15-a, 15)*qpoch_inf(N, T, 15, 15)
        R = (A(7) - A(2).shift(1) + A(3).shift(Fr(2,3)).scale(2))*prod_pm(N, [('neg', Fr(1,2), 1)])*inv_qpoch_inf(N, T)
        name = "(-q^{1/2};q)_oo [A_7 - q A_2 + 2q^{2/3} A_3]/(q)_oo, A_a = (q^a,q^{15-a},q^15;q^15)_oo"
    elif n == 3:
        B = lambda a: qpoch_inf(N, T, a, 21)*qpoch_inf(N, T, 21-a, 21)*qpoch_inf(N, T, 21, 21)
        R = (B(10) - B(4).shift(1) + B(3).shift(Fr(4,3)).scale(2))*inv_qpoch_inf(N, T)
        name = "[B_10 - q B_4 + 2q^{4/3} B_3]/(q)_oo, B_a = (q^a,q^{21-a},q^21;q^21)_oo  (RESULTS.md; proof pending elsewhere)"
    d = F - R
    print(f"n={n}: F_(1/{n}) = {name}:", "verified through q^%d" % T if d.is_zero() else f"FAILS at {d.first_nonzero()}")

t0 = time.time()
for n in ns: check(n)
print(f"({time.time()-t0:.1f}s)")
