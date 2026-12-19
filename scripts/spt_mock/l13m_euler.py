"""The 13-dissection of (q;q)_oo: (q;q)_oo = sum_{s in S} q^s e_s(q^13), each e_s a theta product."""
import sys
sys.path.insert(0, __import__("os").path.dirname(__import__("os").path.abspath(__file__)))
from cue_series import QSeries
from cue_series.products import prodmake
from cue_series.mock import Theta, Mono
from dmock import scale_theta

P = 400
cls = {}
n = -200
for n in range(-200, 201):
    e = n * (3 * n - 1) // 2
    if e < 13 * P:
        s = e % 13
        cls.setdefault(s, {})
        cls[s][(e - s) // 13] = cls[s].get((e - s) // 13, 0) + (-1) ** (n % 2)
ES = {}
for s, d in sorted(cls.items()):
    ser = QSeries.from_dict(d, P)
    v = int(ser.valuation)
    c = ser[v]
    norm = QSeries(ser.coefficients(v, P), 0, P - v) * QSeries([c], 0, P - v)
    pm = prodmake(norm, 150)       # {k: a_k} with norm = prod (1 - q^k)^(-a_k)? check convention below
    E = [0] * 13
    ok = True
    for k, ak in pm.items():
        if k > 100:
            continue
        if E[k % 13] == 0:
            E[k % 13] = ak
        elif E[k % 13] != ak:
            ok = False
    th = Theta.make(c, v, 13, E)
    good = (th.series(P - 50) - ser.truncate(P - 50)).is_zero()
    if not good:
        th = Theta.make(c, v, 13, [-x for x in E])
        good = (th.series(P - 50) - ser.truncate(P - 50)).is_zero()
    ES[s] = th
    print(s, th, "periodic", ok, "matches", good)
