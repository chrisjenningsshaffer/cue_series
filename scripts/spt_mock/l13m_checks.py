"""Independent numerical checks for the l = 13 mock-class proof:
(1) the class equations t in TS hold with the true a(n);
(2) for each equation, the normal form (z0 = q^13) of the Appell part equals the Appell part computed
    directly from the definition of A_{b,c}."""
import sys
sys.path.insert(0, __import__("os").path.dirname(__import__("os").path.abspath(__file__)))
from l13m_prove import *
from appell import appell
from test_spt_dissections import a_list

P = 150
a = a_list(ELL * P + 20)
sig = sigma_series(ELL * P + 20)
G = {k: QSeries([a[ELL * n + k] for n in range(P)], 0, P) for k in range(13)}
CT = class_terms()
for t in TS:
    lhs = QSeries([], 0, P)
    for cf, k in equation(t):
        lhs = lhs + cf.series(P) * G[k]
    rhs = QSeries([36 * sig[ELL * n + t] for n in range(P)], 0, P)
    for th, (b, c) in D_t(t):
        rhs = rhs + th.series(P) * appell(b, c, ELL, P + 10) * 12
    eq_ok = (lhs - rhs).truncate(P).is_zero()
    apps = []
    for coeff, k in equation(t):
        apps += [(coeff * th, d) for th, kind, d in CT[k][1] if kind == "A"]
    apps += [(th * (-12), bc) for th, bc in D_t(t)]
    direct = QSeries([], 0, P)
    red = []
    for cf, (b, c) in apps:
        direct = direct + (cf.series(P + 20) * appell(b, c, ELL, P + 20)).truncate(P)
        red += [(cf * th_, kind, args) for th_, kind, args in appell_A(b, c, ELL)]
    nf_ok = (expand_normal(normalize(red), P) - direct).is_zero()
    print(f"t = {t}: class equation holds to q^{P-1}: {eq_ok}; normal form = direct Appell part: {nf_ok}", flush=True)
