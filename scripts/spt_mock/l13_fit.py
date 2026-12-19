"""l = 13, modular classes: G_k * W = P_k(E_1, ..., E_6), with E_r = E(q^r; q^13) the weight-1
Eisenstein series on Gamma_1(13), proved by the valence formula (Sturm bound 7K on Gamma_1(13))."""
import itertools
import json
import math
import sys
import time
from fractions import Fraction
sys.path.insert(0, "tests"); sys.path.insert(0, __import__("os").path.dirname(__import__("os").path.abspath(__file__)))
from test_spt_dissections import a_list, class_multiplier
from cue_series import QSeries, GeneralizedEtaQuotient, gamma1_cusps
from cue_series.mock import Mono
from dmock import E_series
from valence import generators
from l13_search import g_lower

ELL = 13


def rref_basis(vectors, n):
    """Greedy: indices of a maximal independent subset, with the reduced rows for solving."""
    rows, piv, chosen = [], [], []
    for idx, v in enumerate(vectors):
        w = list(v)
        for (r, p) in zip(rows, piv):
            if w[p]:
                f = w[p]
                w = [a - f * b for a, b in zip(w, r)]
        p = next((i for i, a in enumerate(w) if a), None)
        if p is None:
            continue
        inv = 1 / w[p]
        w = [a * inv for a in w]
        # keep rows fully reduced
        for i, r in enumerate(rows):
            if r[p]:
                f = r[p]
                rows[i] = [a - f * b for a, b in zip(r, w)]
        rows.append(w)
        piv.append(p)
        chosen.append(idx)
    return chosen, rows, piv


def solve(vectors, target):
    """target = sum c_i vectors[i]; returns {i: c_i} or None."""
    n = len(target)
    aug = [list(v) + [Fraction(int(j == i)) for j in range(len(vectors))] for i, v in enumerate(vectors)]
    # eliminate on the first n coordinates
    rows, piv = [], []
    for w in aug:
        for (r, p) in zip(rows, piv):
            if w[p]:
                f = w[p]
                w = [a - f * b for a, b in zip(w, r)]
        p = next((i for i in range(n) if w[i]), None)
        if p is None:
            continue
        inv = 1 / w[p]
        w = [a * inv for a in w]
        rows.append(w)
        piv.append(p)
    t = list(target) + [Fraction(0)] * len(vectors)
    for r, p in zip(rows, piv):
        if t[p]:
            f = t[p]
            t = [a - f * b for a, b in zip(t, r)]
    if any(t[:n]):
        return None
    return {i: -t[n + i] for i in range(len(vectors)) if t[n + i]}


def prove_class(k, K, ex, extra=20, verbose=True):
    t0 = time.time()
    W = GeneralizedEtaQuotient({tuple(map(int, key.split(","))): e for key, e in ex.items() if e})
    assert W.weight == K - Fraction(3, 2)
    # (1) multiplier of G_k W trivial on Gamma_1(13): phases of G_k and W cancel on generators
    gens = generators(ELL)
    sq1, ph1, or1, fa1 = W._transform((1, 0, 0, 1), 1)
    mult_ok = True
    for g in gens:
        sq, ph, order, fa = W._transform(tuple(g), 1)
        if fa != fa1 or order != or1 or sq != sq1:
            mult_ok = False
            break
        if (ph - ph1 + class_multiplier(ELL, k, g)) % 1 != 0:
            mult_ok = False
            break
    # (2) holomorphic at the cusps
    ords = {cu: W.order_at_cusp(cu) + g_lower(k, cu) for cu in gamma1_cusps(ELL)}
    holo = all(o >= 0 for o in ords.values())
    # (3) fit and check through the Sturm bound 7K (+ extra)
    s0 = Fraction(24 * k - 1, 24 * ELL) + W.order_at_cusp(math.inf)
    assert s0.denominator == 1
    s0 = int(s0)
    P = 7 * K + extra + 1
    a = a_list(ELL * P + k + 1)
    G = QSeries([a[ELL * n + k] for n in range(P)], 0, P)
    # W's q-expansion may have a fractional leading power; multiply the integral parts
    Wser = _geq_integral_series(W, P + 2)       # W * q^(-lead)
    F = (G * Wser).truncate(P)                  # = q^(-s0) G_k W
    F = QSeries(F.coefficients(0, P - s0), s0, P) if s0 else F
    E = [E_series(Mono(1, r), Mono(1, ELL), P) for r in range(1, 7)]
    mons = list(itertools.combinations_with_replacement(range(6), K))
    cache = {(): QSeries([1], 0, P)}

    def prod(m):
        if m in cache:
            return cache[m]
        v = (prod(m[:-1]) * E[m[-1]]).truncate(P)
        cache[m] = v
        return v

    vecs = [[Fraction(prod(m)[n]) for n in range(P)] for m in mons]
    chosen, _, _ = rref_basis(vecs, P)
    sol = solve([vecs[i] for i in chosen], [Fraction(F[n]) for n in range(P)])
    res = dict(k=k, K=K, W=ex, mult_ok=mult_ok, holomorphic=holo, dim=len(chosen), sturm=7 * K,
               checked_through=P - 1, fits=sol is not None)
    if sol is not None:
        res["P_k"] = {str(tuple(m + 1 for m in mons[chosen[i]])): str(c) for i, c in sol.items()}
        res["terms"] = len(sol)
    res["proved"] = mult_ok and holo and sol is not None and P - 1 >= 7 * K
    res["time"] = round(time.time() - t0, 1)
    return res


def _geq_integral_series(G, prec):
    """q^(-ord_oo G) * G as a QSeries (product of (1-q^n)^e)."""
    from cue_series.products import etaq
    out = QSeries([1], 0, prec)
    for (d, g), e in G.exponents.items():
        if g == 0:
            f = etaq(d, prec=prec)
        else:
            f = QSeries([1], 0, prec)
            for r in (g, d - g):
                m = r
                while m < prec:
                    f = f * QSeries([1] + [0] * (m - 1) + [-1], 0, prec)
                    m += d
        out = out * (f ** e if e >= 0 else f.inverse() ** (-e))
    return out.truncate(prec)


if __name__ == "__main__":
    Ws = json.load(open(__import__("os").path.join(__import__("os").path.dirname(__import__("os").path.abspath(__file__)), "l13_W.json")))
    out = {}
    for k, (K, ex) in Ws.items():
        r = prove_class(int(k), K, ex)
        print({key: v for key, v in r.items() if key != "P_k"}, flush=True)
        out[k] = r
    print(json.dumps(out, indent=1))
