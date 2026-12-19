"""G1 for Theorem 3 by the single-cusp route (Ahlgren-Andersen Prop. 7 after duality).

(a) The multiplier of gbar(t) = E(8t) eta(8t)/eta(16t)^2 on Gamma_0(16) is the theta-cube multiplier
        gbar(g t) = chi(g) (ct+d)^{3/2} gbar(t),   chi(g) = (c/d) eps_d^{-3}       (checked numerically).
(b) The weight-3/2 Poincare series with principal part q^{-1} at infinity has Kloosterman sums
        sum_{d mod c}^* conj(chi(g)) e((-a + D d)/c),  D = 8n-1,  16 | c,
    whose complex conjugate is Ahlgren-Andersen's  S(1, -D, c, chi)  (their (6.x) definition, alpha = 0).
    We check  S(1, -D, c, chi) = kappa * sqrt(c) * S_D(c),  S_D(c) = sum_{x mod c, x^2=-D (c)} e(2x/c),
    with kappa a fixed constant (Salie/Kohnen evaluation), for 16 | c <= 16*24.

Run: .venv/bin/python scripts/circle/overpartition_spt/gaps/g1_gamma16.py
"""
import cmath
import math
import mpmath as mp

mp.mp.dps = 30


def jacobi(a, n):
    assert n > 0 and n % 2 == 1
    a %= n
    res = 1
    while a:
        while a % 2 == 0:
            a //= 2
            if n % 8 in (3, 5):
                res = -res
        a, n = n, a
        if a % 4 == 3 and n % 4 == 3:
            res = -res
        a %= n
    return res if n == 1 else 0


def eps(d):
    return 1 if d % 4 == 1 else 1j


def chi(c, d):
    """theta^3 multiplier (c/d) eps_d^{-3}, d odd (Shimura's symbol; c > 0 here)."""
    if c == 0:
        return 1
    s = jacobi(c, abs(d)) if c > 0 else jacobi(-c, abs(d)) * (1 if d > 0 else -1) * (1 if abs(d) % 4 == 1 else -1) ** 0
    return s * eps(d) ** (-3)


def eta(t):
    q = mp.exp(2j * mp.pi * t)
    return mp.exp(1j * mp.pi * t / 12) * mp.qp(q, q)


def E2(t):
    q = mp.exp(2j * mp.pi * t)
    return 1 - 24 * mp.nsum(lambda n: n * q ** n / (1 - q ** n), [1, mp.inf])


def gbar(t):
    E = 2 * E2(16 * t) - E2(8 * t)
    return E * eta(8 * t) / eta(16 * t) ** 2


def S_zagier(D, C):
    return sum(cmath.exp(2j * math.pi * 2 * x / C) for x in range(C) if (x * x + D) % C == 0)


def AA_S(m, n, c):
    s = 0
    for d in range(c):
        if math.gcd(d, c) != 1:
            continue
        a = pow(d, -1, c)
        s += chi(c, d) * cmath.exp(2j * math.pi * (m * a + n * d) / c)
    return s


def main():
    out = []
    worst = 0
    for (a, b, c, d) in [(1, 0, 16, 1), (3, 1, 32, 11), (5, 2, 48, 19), (-7, 3, 16, -7), (9, 4, 16, 7 + 0)]:
        if a * d - b * c != 1:
            # repair b
            b = (a * d - 1) // c if (a * d - 1) % c == 0 else None
            if b is None:
                continue
        for t in [mp.mpc(0.013, 0.02), mp.mpc(-0.004, 0.017)]:
            gt = (a * t + b) / (c * t + d)
            lhs = gbar(gt)
            rhs = chi(c, d) * mp.power(c * t + d, 1.5) * gbar(t)
            worst = max(worst, abs(lhs / rhs - 1))
    out.append("(a) gbar(gt)/(chi(g)(ct+d)^{3/2} gbar(t)) - 1, several g in Gamma_0(16): max %.1e" % worst)
    kap = None
    w = 0
    for n in [1, 2, 3, 4, 5, 6, 7, 10, 13, 20]:
        D = 8 * n - 1
        for c in range(16, 16 * 25, 16):
            Sv = AA_S(1, -D, c)
            tgt = math.sqrt(c) * S_zagier(D, c)
            if kap is None and abs(tgt) > 1e-6:
                kap = Sv / tgt
            w = max(w, abs(Sv - kap * tgt))
    out.append("(b) S(1,-D,c,chi) = kappa sqrt(c) S_D(c) for 16|c<=384, n in {1..7,10,13,20}: kappa = %s, max err %.1e"
               % (kap, w))
    print("\n".join(out))
    with open(__file__.replace(".py", "_output.txt"), "w") as f:
        f.write("\n".join(out) + "\n")


if __name__ == "__main__":
    main()
