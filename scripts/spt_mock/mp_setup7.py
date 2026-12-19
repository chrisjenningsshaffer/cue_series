"""l = 7: parse identities7.txt and set up the class-t equations of (q;q)_oo A(q) = 12 D + 36 sigma - 1."""
import re
import sys
sys.path.insert(0, __import__("os").path.dirname(__import__("os").path.abspath(__file__)))
from dmock import *

q = Mono(1, 1)


def f(r, e=1):
    E = [0] * 7
    E[r] += e
    E[7 - r] += e
    return Theta.make(1, 0, 7, E)


E7 = Theta.make(1, 0, 7, [1, 0, 0, 0, 0, 0, 0])
E1 = Theta.make(1, 0, 1, [1])


def parse(path=__import__("os").path.join(__import__("os").path.dirname(__import__("os").path.abspath(__file__)), "identities7.txt")):
    """{k: (theta_terms, appell_terms)}; appell_terms = [(coeff Theta, b, c)] meaning coeff * A_{b,c}."""
    out = {}
    k = None
    for line in open(path):
        m = re.match(r"sum_n a\(7n\+(\d)\) q\^n =", line)
        if m:
            k = int(m.group(1))
            out[k] = ([], [])
            continue
        line = line.strip()
        if not line.startswith("+"):
            continue
        m = re.match(r"\+ (-?\d+) \* (.*)$", line)
        c = int(m.group(1))
        rest = m.group(2)
        ma = re.match(r"q\^(-?\d+) A_\{7,(-?\d+)\}\(q\)/\(q\^7;q\^7\)", rest)
        if ma:
            out[k][1].append((theta_const(c, Mono(1, int(ma.group(1)))) / E7, 7, int(ma.group(2))))
            continue
        if "A(q^7)" in rest:
            out[k][1].append(("garvan", c, rest))
            continue
        th = theta_const(c)
        mq = re.match(r"(q\^(-?\d+) )?(.*)$", rest)
        if mq.group(2):
            th = th * Mono(1, int(mq.group(2)))
        for fac in re.findall(r"\(([^)]*)\)\^(-?\d+)", mq.group(3)):
            name, e = fac[0], int(fac[1])
            if name == "q^7;q^7":
                th = th * E7 ** e
            elif name == "q;q":
                th = th * E1 ** e
            else:
                r = int(re.match(r"q\^(\d)", name).group(1))
                th = th * f(r, e)
        out[k][0].append(th)
    return out


ID = parse()
# (q;q)_oo = sum_s q^s e_s(q^7):  e_0 = (q^7) f2/f1, e_1 = -(q^7) f3/f2, e_2 = -(q^7), e_5 = (q^7) f1/f3
ES = {0: E7 * f(2) / f(1), 1: E7 * f(3) / f(2) * (-1), 2: E7 * (-1), 5: E7 * f(1) / f(3)}


def D_t(t, ell=7):
    out = []
    for j in range(-(ell // 2), ell // 2 + 1):
        for i in range(2 * ell - 1):
            ci = min(i + 1, 2 * ell - 1 - i)
            r = j * (3 * j + 1) // 2 + i * j
            if r % ell == t % ell:
                out.append((theta_const((-1) ** (j % 2) * ci, Mono(1, (r - t) // ell)), 3 * j + i - (ell - 1) // 2, j))
    return out


def equation(t):
    """[(theta coefficient, k)] with class-t eq: sum coeff * G_k = 12 D_t + 36 sigma_t (class variable)."""
    out = []
    for s, e in ES.items():
        k = (t - s) % 7
        w = q if s + k >= 7 else ONE
        out.append((e * w, k))
    return out


if __name__ == "__main__":
    from spt_common import a_list, sigma_series
    from appell import appell
    P = 120
    a = a_list(7 * P + 10)
    sig = sigma_series(7 * P + 10)
    from cue_series.products import etaq
    e1 = etaq(1, prec=7 * P)
    s = QSeries([], 0, 7 * P)
    for sh, e in ES.items():
        s = s + (scale_theta(e, 7) * Mono(1, sh)).series(7 * P)
    print("Euler 7-dissection:", (s - e1).is_zero())
    Gs = {k: QSeries([a[7 * n + k] for n in range(P)], 0, P) for k in range(7)}
    for k, (ths, apps) in ID.items():
        rhs = QSeries([], 0, P)
        for th in ths:
            rhs = rhs + th.series(P)
        for item in apps:
            if item[0] == "garvan":
                rhs = rhs + QSeries([-7 * a[n] if 7 * n - 1 >= 0 else 0 for n in range(P)], 0, P).dilate(7).truncate(P) * QSeries([1], -1, P)
                continue
            cf, b, c = item
            rhs = rhs + cf.series(P + 5) * appell(b, c, 7, P + 10)
        print("G", k, (Gs[k] - rhs).truncate(P).is_zero())
    for t in (1, 2, 4):
        lhs = QSeries([], 0, P)
        for cf, k in equation(t):
            lhs = lhs + cf.series(P) * Gs[k]
        rhs = QSeries([36 * sig[7 * n + t] for n in range(P)], 0, P)
        for cf, b, c in D_t(t):
            rhs = rhs + cf.series(P) * appell(b, c, 7, P + 10) * 12
        print("class eq", t, (lhs - rhs).truncate(P).is_zero())
