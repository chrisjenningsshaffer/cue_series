"""Verify the l = 13 modular-class identities  N_k G_k W_k = sum_m c_m prod e_r  (e_r = 26 E(q^r; q^13)).

For each k in {2, 3, 5, 7, 9, 10}: (1) G_k W_k has trivial multiplier on Gamma_1(13) (phases cancel on generators);
(2) it is holomorphic at every cusp (cusp lower bound for G_k from SPT_DISSECTIONS.md); (3) the stored integral
polynomial (l13_integral.json) matches N_k G_k W_k beyond the Sturm bound 7K for M_K(Gamma_1(13)).
Run from the repo root: .venv/bin/python scripts/spt_mock/verify13.py
"""
import ast
import json
import math
import os
import sys
from fractions import Fraction

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, "tests")
sys.path.insert(0, HERE)
from test_spt_dissections import a_list, class_multiplier  # noqa: E402
from cue_series import QSeries, GeneralizedEtaQuotient, gamma1_cusps  # noqa: E402
from cue_series.mock import Mono  # noqa: E402
from dmock import E_series  # noqa: E402
from valence import generators  # noqa: E402
from l13_search import g_lower  # noqa: E402
from l13_fit import _geq_integral_series  # noqa: E402

ELL = 13


def verify(k, K, ex, data, extra=20):
    W = GeneralizedEtaQuotient({tuple(map(int, key.split(","))): e for key, e in ex.items() if e})
    assert W.weight == K - Fraction(3, 2)
    sq1, ph1, or1, fa1 = W._transform((1, 0, 0, 1), 1)
    mult = True
    for g in generators(ELL):
        sq, ph, order, fa = W._transform(tuple(g), 1)
        if fa != fa1 or order != or1 or sq != sq1 or (ph - ph1 + class_multiplier(ELL, k, g)) % 1:
            mult = False
            break
    holo = all(W.order_at_cusp(cu) + g_lower(k, cu) >= 0 for cu in gamma1_cusps(ELL))
    s0 = int(Fraction(24 * k - 1, 24 * ELL) + W.order_at_cusp(math.inf))
    P = 7 * K + extra + 1
    a = a_list(ELL * P + k + 1)
    G = QSeries([a[ELL * n + k] for n in range(P)], 0, P)
    F = (G * _geq_integral_series(W, P + 2)).truncate(P)
    F = QSeries(F.coefficients(0, P - s0), s0, P) if s0 else F
    e = [E_series(Mono(1, r), Mono(1, ELL), P) * 26 for r in range(1, 7)]
    cache = {(): QSeries([1], 0, P)}

    def prod(m):
        if m not in cache:
            cache[m] = (prod(m[:-1]) * e[m[-1] - 1]).truncate(P)
        return cache[m]

    terms = ast.literal_eval(data["terms"]) if isinstance(data["terms"], str) else data["terms"]
    tot = QSeries([], 0, P)
    for m, c in terms.items():
        m = ast.literal_eval(m) if isinstance(m, str) else m
        tot = tot + prod(tuple(sorted(m))) * int(c)
    match = (tot - F * int(data["N"])).truncate(P).is_zero()
    return dict(k=k, K=K, multiplier_trivial=mult, holomorphic=holo, sturm=7 * K, checked_through=P - 1,
                matches=match, proved=mult and holo and match and P - 1 >= 7 * K)


if __name__ == "__main__":
    Ws = json.load(open(os.path.join(HERE, "l13_W.json")))
    I = json.load(open(os.path.join(HERE, "l13_integral.json")))
    for k, (K, ex) in Ws.items():
        print(verify(int(k), K, ex, I[k]), flush=True)
