"""Proof of the l = 5 mock-class identities (classes 5n and 5n+3)."""
import math
import sys
import time
sys.path.insert(0, __import__("os").path.dirname(__import__("os").path.abspath(__file__)))
from mp_reduce5 import *
from valence import *
from spt_common import sigma_series

N = 150
gens = generators(N)
print("Gamma_1(150):", len(gens), "generators,", len(gamma1_cusps(N)), "cusps")
for k in (0, 3):
    t0 = time.time()
    rem, t = remainder(k)
    Hs, items = [], []
    for tt, key in rem:
        T = scale_theta(tt, 5) * Mono(1, t)
        c, off, H = T.to_geq()
        assert off == 0
        Hs.append(H); items.append((c, H, key))
    T0 = next(H for H, (c, H2, key) in zip(Hs, items) if key is None)
    assert T0.weight == 2
    ok_mult = all(trivial_multiplier(H, gens) for H in set(Hs))
    # the sigma term: H = 1 (weight 0), X = sigma^{(t)} in M_2(Gamma_1(25))
    one = GeneralizedEtaQuotient({})
    wts = {(H.weight, key is None) for c, H, key in items}
    bound, det = valence_bound(Hs + [one], T0, N)
    ordT0 = T0.order_at_cusp(math.inf)
    need = math.floor(bound + ordT0) + 1     # sum Y_i must vanish through q^(need-1)
    Pc = (need - t) // 5 + 2                 # class-variable precision
    sig = sigma_series(5 * Pc + 10)
    s = QSeries([-36 * sig[5 * n + t] for n in range(Pc)], 0, Pc)
    for tt, key in rem:
        if key is None:
            s = s + tt.series(Pc)
        else:
            s = s + (tt.series(Pc + 10) * E_series(key[1], key[2], Pc + 10)).truncate(Pc)
    print(f"class 5n+{k}: {len(rem)} terms + sigma; weights {sorted(wts)}; multipliers trivial: {ok_mult}")
    print(f"   valence bound {bound}, ord_oo(T0) = {ordT0}; need vanishing through q^{need-1} "
          f"(class var. {Pc}); vanishes: {s.is_zero()}  [{time.time()-t0:.1f}s]")
