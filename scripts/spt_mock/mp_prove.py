"""Generic proof driver: a class-t equation with Appell sums, reduced and proved by valence."""
import math
import sys
import time
sys.path.insert(0, __import__("os").path.dirname(__import__("os").path.abspath(__file__)))
from dmock import *
from valence import *
from spt_common import sigma_series
from cue_series.mock import prove_theta_identity


def reduce_identity(ell, thetas, apps):
    """thetas: Theta terms; apps: [(coeff, b, c)] (coeff * A_{b,c}). Returns (mock_results, remainder)."""
    terms = []
    for cf, b, c in apps:
        terms += [(cf * th_, kind, args) for th_, kind, args in appell_A(b, c, ell)]
    nf = normalize(terms)
    mock = {}
    for key, ths in nf.items():
        if key[0] in ("m", "Dm"):
            cs = combine(ths)
            mock[key] = (len(cs), prove_theta_identity(cs) if cs else None)
    rem = [(tt, None) for tt in combine(list(thetas) + nf.get(("1",), []))]
    for key, ths in nf.items():
        if key[0] == "E":
            rem += [(tt, key) for tt in combine(ths)]
    return mock, rem


def prove_remainder(ell, t, rem, sigma_coeff, gens=None, verbose=True):
    """Valence proof on Gamma_1(6 ell^2) of sum(rem) + sigma_coeff * sigma_t = 0 (class variable)."""
    N = 6 * ell * ell
    if gens is None:
        gens = generators(N)
    Hs, items = [], []
    for tt, key in rem:
        T = scale_theta(tt, ell) * Mono(1, t)
        c, off, H = T.to_geq()
        assert off == 0, off
        Hs.append(H)
        items.append((c, H, key))
    T0 = next(H for (c, H, key) in items if key is None and H.weight == 2)
    ok_w = all((H.weight == 2) if key is None else (H.weight == 1) for c, H, key in items)
    ok_mult = all(trivial_multiplier(H, gens) for H in set(Hs))
    one = GeneralizedEtaQuotient({})
    bound, det = valence_bound(Hs + ([one] if sigma_coeff else []), T0, N)
    ordT0 = T0.order_at_cusp(math.inf)
    need = math.floor(bound + ordT0) + 1
    Pc = (need - t) // ell + 2
    sig = sigma_series(ell * Pc + ell + 2)
    s = QSeries([sigma_coeff * sig[ell * n + t] for n in range(Pc)], 0, Pc)
    for tt, key in rem:
        if key is None:
            s = s + tt.series(Pc)
        else:
            s = s + (tt.series(Pc + 10) * E_series(key[1], key[2], Pc + 10)).truncate(Pc)
    res = dict(N=N, terms=len(rem), weights_ok=ok_w, mult_ok=ok_mult, bound=bound, ordT0=ordT0,
               need=need, class_prec=Pc, vanishes=s.is_zero())
    res["proved"] = ok_w and ok_mult and res["vanishes"]
    return res
