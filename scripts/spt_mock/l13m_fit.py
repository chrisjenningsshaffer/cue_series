"""l = 13 mock classes: find G_k = M_k + (lam1 q^s1 A_{13,c1} + lam2 q^s2 A_{13,c2})/(q^13;q^13)
with M_k W_k a polynomial in e_r = 26 E(q^r; q^13) of degree K (an element of M_K(Gamma_1(13)))."""
import itertools
import json
import math
import random
import sys
from fractions import Fraction
sys.path.insert(0, "tests"); sys.path.insert(0, __import__("os").path.dirname(__import__("os").path.abspath(__file__)))
from flint import fmpq_mat, nmod_mat, fmpq
from test_spt_dissections import a_list
from cue_series import QSeries, GeneralizedEtaQuotient
from cue_series.mock import Mono
from dmock import E_series
from appell import appell
from l13_fit import _geq_integral_series
from l13m_keys import MOCK, shift
import l13_W

ELL = 13
PR = 2**61 - 1


def class_series(a, k, P):
    return QSeries([a[ELL * n + k] for n in range(P)], 0, P)


def e_series(P):
    return [E_series(Mono(1, r), Mono(1, ELL), P) * 26 for r in range(1, 7)]


def monomial_basis(K, P, dim, e, seed=0):
    """Greedy: degree-K monomials in e_1..e_6 whose q-expansions (first P coefficients) are independent."""
    mons = list(itertools.combinations_with_replacement(range(6), K))
    random.seed(seed)
    random.shuffle(mons)
    cache = {(): QSeries([1], 0, P)}

    def prod(m):
        m = tuple(sorted(m))
        if m not in cache:
            cache[m] = (prod(m[:-1]) * e[m[-1]]).truncate(P)
        return cache[m]

    chosen, vecs = [], []
    rank = 0
    for m in mons:
        v = [int(prod(m)[n]) for n in range(P)]
        M = nmod_mat(len(vecs) + 1, P, [x % PR for row in vecs + [v] for x in row], PR)
        if M.rank() > rank:
            rank += 1
            chosen.append(m)
            vecs.append(v)
            if rank == dim:
                break
    return chosen, vecs


def fit(k, W, K, apps, P, Pcheck, a):
    """apps: [(b, c)]; returns (lams, coeffs, ok) or None."""
    s0 = Fraction(24 * k - 1, 24 * ELL) + W.order_at_cusp(math.inf)
    assert s0.denominator == 1
    s0 = int(s0)
    Wser = _geq_integral_series(W, Pcheck + 2)
    E13 = QSeries([1], 0, Pcheck + 5)
    from cue_series.products import etaq
    E13 = etaq(13, prec=Pcheck + 5)

    def times_W(f):  # q^(s0) * f * Wser -> natural q-expansion of (f * W) (class var shifted)
        g = (f * Wser).truncate(Pcheck)
        v = int(g.valuation) if g.valuation != math.inf else 0
        return QSeries(g.coefficients(v, Pcheck), v + s0, Pcheck + s0).truncate(Pcheck)

    G = class_series(a, k, Pcheck)
    cols = []
    for b, c in apps:
        s = int(shift(k, b, c))
        T = (appell(b, c, ELL, Pcheck + 10) / E13) * QSeries([1], s, Pcheck + 10)
        cols.append(times_W(T.truncate(Pcheck)))
    target = times_W(G)
    e = e_series(Pcheck)
    dim = 7 * K - 1
    mons, _ = monomial_basis(K, P, dim, e)
    cache = {(): QSeries([1], 0, Pcheck)}

    def prod(m):
        if m not in cache:
            cache[m] = (prod(m[:-1]) * e[m[-1]]).truncate(Pcheck)
        return cache[m]

    basis = [prod(m) for m in mons]
    ncol = len(cols) + len(basis)
    lo = min([0] + [int(x.valuation) for x in cols + [target] if x.valuation != math.inf])
    rows = list(range(lo, lo + P))
    A = fmpq_mat(P, ncol + 1, [fmpq(Fraction(f[n]).numerator, Fraction(f[n]).denominator)
                                  for n in rows for f in cols + basis + [target]])
    R, rk = A.rref()
    # inconsistent if a pivot in the last column
    piv = []
    for i in range(rk):
        j = next(j for j in range(ncol + 1) if R[i, j] != 0)
        piv.append(j)
    if ncol in piv:
        return None
    if rk < ncol:
        print("   warning: solution not unique, rank", rk, "of", ncol)
    sol = [Fraction(0)] * ncol
    for i, j in enumerate(piv):
        sol[j] = Fraction(int(R[i, ncol].p), int(R[i, ncol].q))
    lams = sol[:len(cols)]
    coeffs = {tuple(r + 1 for r in m): sol[len(cols) + i] for i, m in enumerate(mons) if sol[len(cols) + i]}
    # check to Pcheck
    tot = QSeries([], 0, Pcheck)
    for lam, f in zip(lams, cols):
        tot = tot + f * QSeries([lam], 0, Pcheck)
    for i, f in enumerate(basis):
        if sol[len(cols) + i]:
            tot = tot + f * QSeries([sol[len(cols) + i]], 0, Pcheck)
    ok = (tot - target).truncate(Pcheck).is_zero()
    return lams, coeffs, ok, rk == ncol


if __name__ == "__main__":
    kk = [int(x) for x in sys.argv[1:]] or [0, 1, 4, 8, 11, 12]
    Pcheck = 700
    a = a_list(ELL * Pcheck + 14)
    out = {}
    for k in kk:
        c0 = MOCK[k]
        c1 = (2 * c0) % 13
        apps = [(13, c1), (13, 13 - c1)]
        (K, size), ex = l13_W.search(k)
        base = dict(ex)
        for extra in range(0, 4):
            ex2 = dict(base)
            ex2[(1, 0)] += 11 * extra
            ex2[(13, 0)] += extra
            W = GeneralizedEtaQuotient(ex2)
            K2 = K + 6 * extra
            P = 7 * K2 + 40
            r = fit(k, W, K2, apps, P, Pcheck, a)
            print(k, "W", {f"{d},{g}": v for (d, g), v in ex2.items() if v}, "K", K2, "->",
                  None if r is None else (r[0], len(r[1]), "check", r[2], "unique", r[3]), flush=True)
            if r is not None and r[2]:
                out[k] = dict(K=K2, W={f"{d},{g}": v for (d, g), v in ex2.items()}, apps=apps,
                              shifts=[int(shift(k, b, c)) for b, c in apps], lams=[str(x) for x in r[0]],
                              coeffs={str(m): str(c) for m, c in r[1].items()}, checked_through=Pcheck - 1)
                break
    print(json.dumps(out, default=str))
