"""Target 4: lattice-point (sign-reversing involution) proof of Weierstrass' relation (KMR (8.1)) and
its use for KMR Theorems 14, 15, 17, 20 (Merca Ids 6.8, 6.9, 6.11, 6.14).

J(a;q) := sum_{n in Z} (-1)^n q^{n(n-1)/2} a^n  (= (a, q/a, q; q)_inf by JTP).
Checks:
 (1) Lemma A (Ramanujan Entry 29 form):  J(xy)J(x/y) = A(x)C(y) - (x/y) C(x)A(y),
     A(x) = J(-x^2; q^2), C(x) = J(-q x^2; q^2), as series in q, x^{+-1}, y^{+-1} (q-degree <= QD).
 (2) The cancellation/factorisation (pure algebra in commuting symbols):
     [A(x)C(y) - x/y C(x)A(y)][A(u)C(v) - u/v C(u)A(v)] - [A(x)C(v) - x/v C(x)A(v)][A(u)C(y) - u/y C(u)A(y)]
       = (u/y) [A(x)C(u) - x/u C(x)A(u)] [A(y)C(v) - y/v C(y)A(v)].
 (3) The four-J instances of (8.1) used by KMR for Theorems 14, 17 (q -> q^20) and 15, 20 (q -> q^10),
     as identities of q-series, exact to degree N.
 (4) Theorems 14, 15, 17, 20 themselves, exact to degree N.
Usage: weierstrass.py QD N -> weierstrass.out
"""
import sys
import time

import sympy as sp
from flint import fmpz_poly

QD, N = int(sys.argv[1]), int(sys.argv[2])
lines = []


def log(s):
    lines.append(s)
    print(s, flush=True)


t0 = time.time()

# ---- (1) Lemma A as a 3-variable series ----


def Jser(qmul, a_mono, sign_a, Qpow):
    """sum_n (-1)^n Q^{n(n-1)/2} a^n with Q = q^Qpow, a = sign_a * q^{qmul} x^{ax} y^{ay}.
    Returns dict (qdeg, xe, ye) -> coeff, qdeg <= QD."""
    ax, ay = a_mono
    d = {}
    n = 0
    while True:
        done = True
        for nn in ({n, -n} if n else {0}):
            qd = Qpow * nn * (nn - 1) // 2 + qmul * nn
            if qd <= QD:
                done = False
                c = (-1) ** (nn % 2) * (sign_a ** (nn % 2))
                key = (qd, ax * nn, ay * nn)
                d[key] = d.get(key, 0) + c
        if done and n > 2:
            break
        n += 1
    return d


def mul(a, b, shift=(0, 0, 0), coef=1):
    out = {}
    for (q1, x1, y1), c1 in a.items():
        for (q2, x2, y2), c2 in b.items():
            q = q1 + q2 + shift[0]
            if q <= QD:
                key = (q, x1 + x2 + shift[1], y1 + y2 + shift[2])
                out[key] = out.get(key, 0) + coef * c1 * c2
    return out


def add(a, b):
    out = dict(a)
    for k, v in b.items():
        out[k] = out.get(k, 0) + v
    return {k: v for k, v in out.items() if v}


# Note J(a;q) with a = x y: qmul 0.  A(x)=J(-x^2;q^2), C(x) = J(-q x^2; q^2)
lhs = mul(Jser(0, (1, 1), 1, 1), Jser(0, (1, -1), 1, 1))
Ax = Jser(0, (2, 0), -1, 2)
Cy = Jser(1, (0, 2), -1, 2)
Cx = Jser(1, (2, 0), -1, 2)
Ay = Jser(0, (0, 2), -1, 2)
rhs = add(mul(Ax, Cy), mul(Cx, Ay, shift=(0, 1, -1), coef=-1))
# both truncated at QD; exponents of x,y are bounded for each q-degree, so the comparison is exact
okA = {k: v for k, v in lhs.items() if v} == rhs
log(f"(1) Lemma A, q-degree <= {QD}: {'OK' if okA else 'FAIL'}  ({len(rhs)} monomials)")

# ---- (2) algebra ----
Ax_, Ay_, Au_, Av_, Cx_, Cy_, Cu_, Cv_, x, y, u, v = sp.symbols('Ax Ay Au Av Cx Cy Cu Cv x y u v')
P = lambda Aa, Ca, Ab, Cb, a, b: Aa * Cb - a / b * Ca * Ab  # J(ab)J(a/b)
expr = P(Ax_, Cx_, Ay_, Cy_, x, y) * P(Au_, Cu_, Av_, Cv_, u, v) - P(Ax_, Cx_, Av_, Cv_, x, v) * P(Au_, Cu_, Ay_, Cy_, u, y) \
    - (u / y) * P(Ax_, Cx_, Au_, Cu_, x, u) * P(Ay_, Cy_, Av_, Cv_, y, v)
log(f"(2) factorisation identity: {'OK' if sp.simplify(sp.expand(expr)) == 0 else 'FAIL'}")

# ---- (3), (4) q-series ----


def J_q(a_exp, sgn, M, N):
    """J(sgn q^a; q^M) as integer list up to degree N (a may be any integer; exponents must be >= 0)."""
    c = [0] * (N + 1)
    n = 0
    while True:
        hit = False
        for nn in ({n, -n} if n else {0}):
            e = M * nn * (nn - 1) // 2 + a_exp * nn
            if 0 <= e <= N:
                c[e] += (-1) ** (nn % 2) * sgn ** (nn % 2)
                hit = True
            elif e < 0:
                raise ValueError("negative exponent")
        if not hit and n > 2 * (N // M + 3):
            break
        n += 1
    return fmpz_poly(c)


def trunc(p):
    return fmpz_poly([int(c) for c in p.coeffs()[: N + 1]])


def prod_J(specs, M):
    p = fmpz_poly([1])
    for (a, s) in specs:
        p = trunc(p * J_q(a, s, M, N))
    return p


def shiftq(p, k):
    return trunc(fmpz_poly([0] * k + [int(c) for c in p.coeffs()]))


def eq(p, q_):
    a = [int(c) for c in p.coeffs()] + [0] * (N + 1)
    b = [int(c) for c in q_.coeffs()] + [0] * (N + 1)
    return a[: N + 1] == b[: N + 1]


# Thm 14 instance, q -> q^20: J4 J8 J7 J3 - J6 J10 J9 J1 = q J6 J2 J3 J7
M = 20
L = trunc(prod_J([(4, 1), (8, 1), (7, 1), (3, 1)], M) - prod_J([(6, 1), (10, 1), (9, 1), (1, 1)], M))
R = shiftq(prod_J([(6, 1), (2, 1), (3, 1), (7, 1)], M), 1)
log(f"(3) (8.1) instance for Thm 14 (u=q^5,v=q^2,x=q^12,y=q^4 in q^20): {'OK' if eq(L, R) else 'FAIL'}")
# Thm 17 instance: u=q^5,v=q^2,x=q^6,y=q^4: J10 J2 J7 J3 - J8 J4 J9 J1 = q J6 J2 J11 J1
L = trunc(prod_J([(10, 1), (2, 1), (7, 1), (3, 1)], M) - prod_J([(8, 1), (4, 1), (9, 1), (1, 1)], M))
R = shiftq(prod_J([(6, 1), (2, 1), (11, 1), (1, 1)], M), 1)
log(f"(3) (8.1) instance for Thm 17 (u=q^5,v=q^2,x=q^6,y=q^4 in q^20): {'OK' if eq(L, R) else 'FAIL'}")
# Thm 15 instance (q -> q^10): u=-q^3, v=q, x=q^4, y=q^3:
#  J(q^2)J(q^4)J(-q)J(-q^3) + J(q)J(q^3)J(-q^2)J(-q^4) = J(q^3)J(-q^4)J(q^5)J(-1)
M = 10
L = trunc(prod_J([(2, 1), (4, 1), (1, -1), (3, -1)], M) + prod_J([(1, 1), (3, 1), (2, -1), (4, -1)], M))
R = prod_J([(3, 1), (4, -1), (5, 1), (0, -1)], M)
log(f"(3) (8.1) instance for Thms 15, 20 (u=-q^3,v=q,x=q^4,y=q^3 in q^10): {'OK' if eq(L, R) else 'FAIL'}")
# Thm 20 variant stated in KMR: J4 J2 J(-q^3) J(-q) - J(-q^4) J(-q^2) J3 J1 = q J(-q^2) J(-1) J5 J1
L = trunc(prod_J([(4, 1), (2, 1), (3, -1), (1, -1)], M) - prod_J([(4, -1), (2, -1), (3, 1), (1, 1)], M))
R = shiftq(prod_J([(2, -1), (0, -1), (5, 1), (1, 1)], M), 1)
log(f"(3) (8.1) second instance for Thm 20: {'OK' if eq(L, R) else 'FAIL'}")


# (4) the theorems
def series_sum(fn):
    c = [0] * (N + 1)
    for e, s in fn():
        if 0 <= e <= N:
            c[e] += s
    return fmpz_poly(c)


def euler_prod(res, mod, N, inverse=False):
    """prod over parts m = res (mod mod), m >= 1, of (1-q^m), or its inverse."""
    c = [0] * (N + 1)
    c[0] = 1
    parts = [m for m in range(1, N + 1) if m % mod in res]
    for m in parts:
        if inverse:
            for i in range(m, N + 1):
                c[i] += c[i - m]
        else:
            for i in range(N, m - 1, -1):
                c[i] -= c[i - m]
    return fmpz_poly(c)


def rng(f):
    out = []
    n = 0
    while f(n) <= N:
        out.append(n)
        n += 1
    return out


thm = {}
# 14: sum_{n>=0} q^{n(n+1)} - q^{5n(n+1)+1} = (q,q^9,q^10;q^10)(q^8,q^12;q^20)/(q^2,q^3;q^5)
lhs = series_sum(lambda: [(n * (n + 1), 1) for n in rng(lambda n: n * (n + 1))] +
                 [(5 * n * (n + 1) + 1, -1) for n in rng(lambda n: 5 * n * (n + 1) + 1)])
rhs = trunc(trunc(euler_prod({1, 9, 0}, 10, N) * euler_prod({8, 12}, 20, N)) * euler_prod({2, 3}, 5, N, True))
thm[14] = eq(lhs, rhs)
# 15: 1 + sum_{n>=1} q^{n^2} + q^{5n^2} = (q^2,q^8,q^10;q^10)(q^6,q^14;q^20)/(q,q^4;q^5)
lhs = series_sum(lambda: [(0, 1)] + [(n * n, 1) for n in rng(lambda n: n * n) if n >= 1] +
                 [(5 * n * n, 1) for n in rng(lambda n: 5 * n * n) if n >= 1])
rhs = trunc(trunc(euler_prod({2, 8, 0}, 10, N) * euler_prod({6, 14}, 20, N)) * euler_prod({1, 4}, 5, N, True))
thm[15] = eq(lhs, rhs)
# 17: sum q^{n(n+1)} + q^{5n(n+1)+1} = (q^3,q^7,q^10;q^10)(q^4,q^16;q^20)/(q,q^4;q^5)
lhs = series_sum(lambda: [(n * (n + 1), 1) for n in rng(lambda n: n * (n + 1))] +
                 [(5 * n * (n + 1) + 1, 1) for n in rng(lambda n: 5 * n * (n + 1) + 1)])
rhs = trunc(trunc(euler_prod({3, 7, 0}, 10, N) * euler_prod({4, 16}, 20, N)) * euler_prod({1, 4}, 5, N, True))
thm[17] = eq(lhs, rhs)
# 20: sum_{n>=1} q^{n^2-1} - q^{5n^2-1} = (q^4,q^6,q^10;q^10)(q^2,q^18;q^20)/(q^2,q^3;q^5)
lhs = series_sum(lambda: [(n * n - 1, 1) for n in rng(lambda n: n * n - 1) if n >= 1] +
                 [(5 * n * n - 1, -1) for n in rng(lambda n: 5 * n * n - 1) if n >= 1])
rhs = trunc(trunc(euler_prod({4, 6, 0}, 10, N) * euler_prod({2, 18}, 20, N)) * euler_prod({2, 3}, 5, N, True))
thm[20] = eq(lhs, rhs)
log(f"(4) KMR Theorems 14, 15, 17, 20 to q^{N}: " + ", ".join(f"{k}: {'OK' if v else 'FAIL'}" for k, v in thm.items()))
log(f"time {time.time() - t0:.1f} s")
open('weierstrass.out', 'w').write("\n".join(lines) + "\n")
