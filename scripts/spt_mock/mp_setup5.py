"""l = 5: the class-t equation of (q;q)_oo A(q) = 12 D(q) + 36 sigma(q) - 1, checked numerically."""
import sys
sys.path.insert(0, __import__("os").path.dirname(__import__("os").path.abspath(__file__)))
from dmock import *
from spt_common import a_list, sigma_series
from appell import appell

def th(c, e, M, E):
    return Theta.make(c, e, M, E)

R = th(1, 0, 5, [0, 1, -1, -1, 1])
Pi3 = th(1, 0, 5, [3, -7, -7, -7, -7])
E5 = th(1, 0, 5, [1, 0, 0, 0, 0])
q = Mono(1, 1)

def G_mod(coeffs, j0):
    """Pi3 * sum_s c_s q^s R^(j0 + 5 s)."""
    return [Pi3 * R ** (j0 + 5 * s) * q ** s * c for s, c in enumerate(coeffs) if c]

G = {0: G_mod([-1, 909, 1373, -273], -9), 1: G_mod([35, 1360, -1105, 130], -8),
     2: G_mod([130, 1105, 1360, -35], -7), 3: G_mod([273, 1373, -909, -1], -6)}
APP = {0: [(5, 1, 114), (5, 4, -6)], 3: [(5, 2, -78), (5, 3, 42)]}   # coeff * q * A_{b,c} / (q^5;q^5)

def D_t(t, ell=5):
    """D_t(q) as a list of (coeff Theta, b, c): D(q) = sum_t q^t D_t(q^ell)."""
    out = []
    for j in range(-(ell // 2), ell // 2 + 1):
        for i in range(2 * ell - 1):
            ci = min(i + 1, 2 * ell - 1 - i)
            r = j * (3 * j + 1) // 2 + i * j
            if r % ell == t % ell:
                out.append((theta_const((-1) ** (j % 2) * ci, Mono(1, (r - t) // ell)), 3 * j + i - (ell - 1) // 2, j))
    return out

if __name__ == "__main__":
    P = 150
    a = a_list(5 * P + 10)
    sig = sigma_series(5 * P + 10)
    for k in G:
        lhs = QSeries([a[5 * n + k] for n in range(P)], 0, P)
        rhs = QSeries([], 0, P)
        for t in G[k]:
            rhs = rhs + t.series(P)
        for b, c, lam in APP.get(k, []):
            rhs = rhs + (E5.inverse() * q * lam).series(P) * appell(b, c, 5, P + 10)
        print("G", k, (lhs - rhs).truncate(P).is_zero())
    # (q;q) = (q^25;q^25)(a(q^5) - q - q^2/a(q^5)), a = 1/R
    from cue_series.products import etaq
    e1 = etaq(1, prec=P)
    a5 = scale_theta(R.inverse(), 5)
    rhs = scale_theta(E5, 5) * a5
    s = (rhs.series(P) - (scale_theta(E5, 5) * q).series(P) - (scale_theta(E5, 5) * q ** 2 / a5).series(P))
    print("Euler 5-dissection", (s - e1).is_zero())
    # class-t equation in class variable: (q^5;q^5)[a G_t - G_{t-1} - G_{t-2}/a] = 12 D_t + 36 sigma_t (t = 2, 3)
    Gs = {k: QSeries([a[5 * n + k] for n in range(P)], 0, P) for k in range(5)}
    for t in (2, 3):
        lhs = E5.series(P) * (R.inverse().series(P) * Gs[t] - Gs[t - 1] - R.series(P) * Gs[t - 2])
        rhs = QSeries([], 0, P)
        for cf, b, c in D_t(t):
            rhs = rhs + cf.series(P) * appell(b, c, 5, P + 10) * 12
        rhs = rhs + QSeries([36 * sig[5 * n + t] for n in range(P)], 0, P)
        print("class eq", t, (lhs - rhs).truncate(P).is_zero())
