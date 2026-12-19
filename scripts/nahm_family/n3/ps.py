"""Minimal exact power-series toolkit in p = q^(1/3) (integers), truncated at p^L.
A series is a Python list of ints of length L (coefficient of p^i)."""
import flint
L = 600  # default truncation in p (q^200)

def zero(L=L): return [0]*L
def trunc(c, L=L):
    c = list(c)[:L]; return c + [0]*(L-len(c))
def mul(a, b, L=L):
    return trunc([int(x) for x in (flint.fmpz_poly(a)*flint.fmpz_poly(b)).coeffs()], L)
def add(*ss, L=L):
    out = [0]*L
    for s in ss:
        for i, x in enumerate(s[:L]): out[i] += x
    return out
def scal(c, s): return [c*x for x in s]
def shift(s, e, L=L):
    """multiply by p^e (e>=0)"""
    assert e >= 0
    return trunc([0]*e + list(s), L)
def inv(a, L=L):
    """1/a, a[0]=+-1"""
    assert a[0] in (1, -1)
    r = flint.fmpz_poly(a)
    # Newton iteration via series inverse
    out = [0]*L; out[0] = a[0]
    # simple O(L^2) recursion
    for n in range(1, L):
        s = 0
        for k in range(1, min(n, len(a)-1)+1):
            if a[k]: s += a[k]*out[n-k]
        out[n] = -s*a[0]
    return out
def poch(e, step, n, L=L, sign=1):
    """prod_{i=0}^{n-1} (1 - sign*p^(e+i*step)); n=None for infinite"""
    out = [0]*L; out[0] = 1
    i = 0
    while (n is None or i < n):
        ex = e + i*step
        if ex >= L: break
        new = out[:]
        for j in range(ex, L): new[j] -= sign*out[j-ex]
        out = new; i += 1
    return out
def inv_poch_q(n, L=L):
    """1/(q;q)_n in p (q=p^3)."""
    out = [0]*L; out[0] = 1
    for i in range(1, n+1):
        st = 3*i
        for j in range(st, L): out[j] += out[j-st]
    return out
def jtrip(a, P, L=L):
    """j(q^a; q^P) = (q^a, q^{P-a}, q^P; q^P)_oo in p, a,P in q-units (a may be fraction with denominator 3)."""
    from fractions import Fraction as Fr
    a = Fr(a); P = Fr(P)
    ea = a*3; eP = P*3
    assert ea.denominator == 1 and eP.denominator == 1
    return mul(mul(poch(int(ea), int(eP), None, L), poch(int(eP-ea), int(eP), None, L), L), poch(int(eP), int(eP), None, L), L)

def nahm(b, L=L, extra=None):
    """f_{A,b}(q) for A=(1/3)[[8,1],[1,2]] as series in p, with exponent shift: returns (emin, coeffs)
    such that f = p^emin * sum coeffs[i] p^i.  b entries in (1/3)Z.  extra(n1,n2) optional weight filter."""
    from fractions import Fraction as Fr
    b1, b2 = Fr(b[0]), Fr(b[1])
    def E(n1, n2):  # exponent in p
        e = 4*n1*n1 + n1*n2 + n2*n2 + 3*(b1*n1 + b2*n2)
        assert e.denominator == 1
        return int(e)
    emin = min(E(i, j) for i in range(30) for j in range(30))
    out = [0]*L
    tabs = {}
    n1 = 0
    while E(n1, 0) - emin < L or n1 < 5:
        n2 = 0
        while True:
            e = E(n1, n2) - emin
            if e >= L and n2 > 5: break
            if e < L and (extra is None or extra(n1, n2)):
                for n in (n1, n2):
                    if n not in tabs: tabs[n] = inv_poch_q(n, L)
                prod = mul(tabs[n1], tabs[n2], L - e)
                for i, x in enumerate(prod):
                    out[e+i] += x
            n2 += 1
        n1 += 1
    return emin, out

def combine(terms, L=L):
    """terms: list of (coef, (emin, coeffs)); returns (emin, coeffs) on common grid"""
    em = min(t[1][0] for t in terms)
    out = [0]*L
    for c, (e, s) in terms:
        d = e - em
        for i, x in enumerate(s[:L-d]): out[i+d] += c*x
    return em, out
