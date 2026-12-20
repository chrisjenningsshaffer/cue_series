"""Bringmann's formula (1.15) in Sun's notation (arXiv 2406.06294, (1.11)-(1.15)), k-term by k-term,
evaluated for ARBITRARY u (Bringmann/Sun state it only for odd u), and compared with rc.kterm."""
import sys, math, cmath
sys.path.insert(0, '.')
from fractions import Fraction
from rc import omega, kterm, principal_parts_data


def dprime(d, c):
    # d d' = -1 mod c if c odd, mod 2c if c even
    mod = c if c % 2 else 2 * c
    if c == 1:
        return 0 if mod == 1 else (1 if (d * 1) % 2 == 1 else None)
    for x in range(mod):
        if (d * x + 1) % mod == 0:
            return x
    raise ValueError


def B(l, u, c, n, m):
    cu = c // math.gcd(c, u)
    tot = 0j
    for d in range(c):
        if math.gcd(d, c) != 1:
            continue
        dp = dprime(d, c) if c > 1 else (1 if c == 1 else 0)
        if c == 1:
            # d=0, need 0*d' = -1 mod 2? c=1 odd -> mod 1, any d'; take d'=0?
            dp = 0
        tot += math.sin(math.pi * l / u) / math.sin(math.pi * l * dp / u) * omega(d, c) * cmath.exp(
            -3j * math.pi * cu * dp * l * l / u) * cmath.exp(2j * math.pi * (m * dp + n * d) / c)
    return (-1) ** ((l * c + 1) % 2) * tot


def D(l, u, a, n, m):
    au = a // math.gcd(a, u)
    ua = u // math.gcd(u, a)
    br = (au * l) % ua
    tot = 0j
    for b in range(a):
        if math.gcd(b, a) != 1:
            continue
        bp = dprime(b, a) if a > 1 else 0
        tot += omega(b, a) * cmath.exp(2j * math.pi * (m * bp + n * b) / a)
    return (-1) ** ((a * l + br) % 2) * tot


def sun_kterm(l, u, n, k):
    N24 = 24 * n - 1
    if k % u == 0:
        val = 4 * math.sqrt(3) * 1j / math.sqrt(N24) * B(l, u, k, -n, 0) / math.sqrt(k) * math.sinh(
            math.pi * math.sqrt(N24) / (6 * k))
        return val
    au = k // math.gcd(k, u)
    ua = u // math.gcd(u, k)
    br = (au * l) % ua
    x = Fraction(br, ua)
    val = 0j
    r = 0
    while True:
        if 0 < x < Fraction(1, 6):
            delta = -(Fraction(1, 2) + r) * x + Fraction(3, 2) * x * x + Fraction(1, 24)
            mm = Fraction(1, 2 * ua * ua) * (-3 * (au * l - br) ** 2 - ua * (1 + 2 * r) * (au * l - br))
        elif Fraction(5, 6) < x < 1:
            delta = -Fraction(5, 2) * x + Fraction(3, 2) * x * x + Fraction(25, 24) - r + r * x
            mm = Fraction(1, 2 * ua * ua) * (-3 * (au * l - br) ** 2 + ua * (2 * r - 5) * (au * l - br) + 2 * ua * ua * (r - 1))
        else:
            break
        if delta <= 0:
            break
        assert mm.denominator == 1, (l, u, k, r, mm)
        val += 8 * math.sqrt(3) * math.sin(math.pi * l / u) / math.sqrt(N24) * D(l, u, k, -n, int(mm)) / math.sqrt(
            k) * math.sinh(math.pi * math.sqrt(float(2 * delta) * N24) / (math.sqrt(3) * k))
        r += 1
    return val


if __name__ == '__main__':
    n = int(sys.argv[1]) if len(sys.argv) > 1 else 37
    for (l, u) in [(1, 5), (2, 5), (1, 7), (1, 9), (2, 9), (4, 9), (1, 15), (1, 8), (3, 8), (1, 10), (3, 10), (1, 12), (5, 12), (1, 4), (1, 6), (1, 2), (1, 14), (1, 16), (1, 18)]:
        worst = 0
        bad = []
        for k in range(1, 41):
            a, b = kterm(l, u, n, k)
            s = sun_kterm(l, u, n, k)
            err = abs(complex(a, b) - s)
            scale = max(1, abs(s))
            if err / scale > 1e-8:
                bad.append((k, round(a, 6), round(s.real, 6), round(s.imag, 6)))
        print(l, u, 'mismatches (k, mine, sun.re, sun.im):', bad[:6], '...' if len(bad) > 6 else '')
