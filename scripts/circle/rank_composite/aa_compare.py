"""u = 4 and u = 6: R(i;q) = phi(q), R(zeta_6;q) = chi(q) (third-order mock theta functions).
Compare our k-terms with Andersen-Anderson (arXiv 2509.02777) Theorem 1.1, (1.8), term by term."""
import sys, math
sys.path.insert(0, '.')
from rc import kterm, A_exact


def jac(a, n):  # Jacobi symbol (a/n), n odd positive
    a %= n; r = 1
    while a:
        while a % 2 == 0:
            a //= 2
            if n % 8 in (3, 5): r = -r
        a, n = n, a
        if a % 4 == 3 and n % 4 == 3: r = -r
        a %= n
    return r if n == 1 else 0


def kron_m3(b):  # (-3/b) Kronecker
    if b % 3 == 0: return 0
    return 1 if b % 3 == 1 else -1


def AA_term(N, kn, n, c):
    d = 24 * n - 1
    tot = 0.0
    for b in range(N * c):
        if (b * b + d) % (4 * N * c) == 0:
            tot += kron_m3(b) * math.sin(-math.pi * b / (N * c))
    A = kn * math.sqrt(2 * c / N) * tot
    X = math.pi * math.sqrt(d) / (N * c)
    return 2 * math.pi / d ** 0.25 * A / c * math.sqrt(2 / (math.pi * X)) * math.sinh(X)


for (u, N, name) in [(4, 24, 'phi'), (6, 18, 'chi')]:
    n = 41
    kn = (-1) ** n if name == 'phi' else 1
    print(f'u={u} ({name}), n={n}, A={A_exact(1, u, n):.6f}')
    mism = 0
    for c in range(1, 61):
        aa = AA_term(N, kn, n, c)
        k = c * u if u == 4 else 3 * c  # Bessel argument pi sqrt(d)/(6k) = pi sqrt(d)/(N c)
        ours = kterm(1, u, n, k)[0] if (24 * c) % N == 0 else None
        k6 = (N * c) // 6
        ours = kterm(1, u, n, k6)[0] if (N * c) % 6 == 0 else 0.0
        if abs(aa - ours) > 1e-9 * max(1, abs(aa)):
            mism += 1
            print('  mismatch c', c, aa, ours)
    print('  mismatches for c <= 60:', mism)
    # our terms at k not of the form Nc/6 must vanish
    extra = [k for k in range(1, 200) if (6 * k) % N != 0 and abs(kterm(1, u, n, k)[0]) > 1e-12]
    print('  our nonzero terms at other k:', extra)
