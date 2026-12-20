"""u = 2: compare our k-terms with the Andrews-Dragonette / Bringmann-Ono formula term by term."""
import sys, math, cmath
sys.path.insert(0, '.')
from rc import kterm, omega


def Ak(k, n):  # Rademacher's A_k(n) = sum_h omega_{h,k} e(-nh/k)
    return sum(omega(h, k) * cmath.exp(-2j * math.pi * n * h / k) for h in range(k) if math.gcd(h, k) == 1).real


n = 37
d = 24 * n - 1
bad = 0
for k in range(1, 80):
    m = n - k * (1 + (-1) ** k) // 4
    X = math.pi * math.sqrt(d) / (12 * k)
    ad = math.pi / d ** 0.25 * (-1) ** ((k + 1) // 2) * Ak(2 * k, m) / k * math.sqrt(2 / (math.pi * X)) * math.sinh(X)
    ours = kterm(1, 2, n, 2 * k)[0]
    if abs(ad - ours) > 1e-9 * max(1, abs(ad)):
        bad += 1
        print('mismatch', k, ad, ours)
odd = [k for k in range(1, 160, 2) if abs(kterm(1, 2, n, k)[0]) > 1e-12]
print(f'u=2, n={n}: k-term mismatches with Andrews-Dragonette for k<80: {bad}; nonzero odd-k terms: {odd}')
