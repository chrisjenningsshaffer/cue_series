"""G1: identify the Kloosterman/Salie sums of Theorems 2 and 3 with Kloosterman sums for the
Weil representation of the rank-one lattice L(4) = (Z, <x,y> = -8xy), in the normalisation of
Andersen-Anderson (arXiv:2509.02777, Sec. 2.1 and 4.1), so that their Corollary 5.2 applies.

Everything here is my own code (Shintani's formula evaluated directly, root sums by brute force).

  L'/L = Z/8, h <-> h/8,  q(h/8 + r) = -(h+8r)^2/16,  <h'/8, h/8 + r> = -h'(h+8r)/8,  Delta = -8,
  (b+, b-) = (0, 1).
  rho_{al,be}(g) = e(1/8) / (sqrt(c) sqrt 8) * sum_{r mod c} e((a q(al+r) - <be, al+r> + d q(be))/c)   (c>0)
  S_{al,be}(m, n, c) = e(-k/4) * sum_{d mod c, (d,c)=1} conj(rho_{al,be})(gamma~) e((m a + n d)/(2 Delta c)),  k = -1/2
  (k = +1/2 multiplies every sum by -i; both satisfy Andersen-Anderson (2.4) for L(4)).

Checks:
 (A) Shintani's formula reproduces rho(S) of (2.2) and rho(T S T^j) = rho(T) rho(S) rho(T)^j (homomorphism
     spot checks), so the conventions are right.
 (B) The three-dimensional subspace V = <e0 - e4, e1 + e7, e3 + e5> is invariant under rho(T), rho(S).
 (C) Theorem 2 sums:  for n >= 1, c >= 1,
        X_n(c) := sum_{al in {1,7}} [S_{al,0}(1,-16n,c) - S_{al,4}(1,-16n,c)]
     equals  kappa * sqrt(c) * S_n(c) if c is odd and 0 if c is even, with kappa a fixed real constant,
     where S_n(c) = sum_{y mod c, 4y^2+n = 0 (c)} e(y/c).
 (D) Theorem 3 sums:  D = 8n-1, r = 1 (n even) or 3 (n odd):
        Y_n(c) := sum_{al in {1,7}} sum_{be in {r, 8-r}} S_{al,be}(1, -D, c)
     equals kappa' * sqrt(c) * S_D(16c), S_D(C) = sum_{x mod C, x^2 = -D (C)} e(2x/C) (Zagier's sum).
 (E) X_n(c), Y_n(c) are real combinations (coefficients +-1) of the S_{al,be}, so Re X = sum +-Re S_{al,be}
     and Cor. 5.2 (which bounds sum_{c<=x} Re S_{al,be}/c) applies term by term.  (For Thm 2 the individual
     S_{al,be} are themselves real; for Thm 3 they are not, but Y is.)
 (F) Structure: S_{1,be} = S_{7,-be}; for c odd S_{1,0} = -S_{1,4} = (sqrt2/4) sqrt(c) S_n(c); for c even S_{1,0} = S_{1,4}.

Run: .venv/bin/python scripts/circle/overpartition_spt/gaps/g1_weil.py
"""
import cmath
import math
from fractions import Fraction as Fr

TAU = 2 * math.pi
K = Fr(-1, 2)  # weight parameter k = -1/2 (= 3/2 mod 2); k = +1/2 only multiplies every sum by -i
DELTA = -8


def e(x):
    return cmath.exp(1j * TAU * float(x))


def qval(x):  # x in Q (element of L tensor Q = Q), q(x) = -4 x^2
    return -4 * x * x


def pair(x, y):  # <x, y> = -8 x y
    return -8 * x * y


def rho_entry(al, be, a, b, c, d):
    """Shintani's formula, c > 0; al, be in Z/8 (meaning al/8, be/8)."""
    assert c > 0
    A, B = Fr(al, 8), Fr(be, 8)
    s = 0
    for r in range(c):
        x = A + r
        s += e((a * qval(x) - pair(B, x) + d * qval(B)) / c)
    return e(Fr(1, 8)) / (math.sqrt(c) * math.sqrt(8)) * s


def rho_matrix_shintani(a, b, c, d):
    return [[rho_entry(al, be, a, b, c, d) for be in range(8)] for al in range(8)]


def rhoT():
    return [[(e(qval(Fr(h, 8))) if h == g else 0) for g in range(8)] for h in range(8)]


def rhoS():
    return [[e(Fr(1, 8)) / math.sqrt(8) * e(-pair(Fr(h, 8), Fr(g, 8))) for g in range(8)] for h in range(8)]


def mm(X, Y):
    return [[sum(X[i][k] * Y[k][j] for k in range(8)) for j in range(8)] for i in range(8)]


def maxdiff(X, Y):
    return max(abs(X[i][j] - Y[i][j]) for i in range(8) for j in range(8))


def kloost(al, be, m, n, c):
    """Andersen-Anderson (4.1 ff.): e^{-pi i k/2} sum_{d mod c}^* conj(rho_{al,be}(gamma~)) e((m a + n d)/(2 Delta c))."""
    s = 0
    for d in range(c):
        if math.gcd(d, c) != 1:
            continue
        a = pow(d, -1, c) if c > 1 else 0
        b = (a * d - 1) // c
        s += rho_entry(al, be, a, b, c, d).conjugate() * e(Fr(m * a + n * d, 2 * DELTA * c))
    return cmath.exp(-1j * math.pi * float(K) / 2) * s


def S_root(n, c):
    return sum(e(Fr(y, c)) for y in range(c) if (4 * y * y + n) % c == 0)


def S_zagier(D, C):
    return sum(e(Fr(2 * x, C)) for x in range(C) if (x * x + D) % C == 0)


def main():
    out = []
    # (A) conventions
    S = rhoS()
    Ssh = rho_matrix_shintani(0, -1, 1, 0)
    out.append("(A) Shintani(S) vs (2.2): max diff %.2e" % maxdiff(S, Ssh))
    T = rhoT()
    worst = 0
    for (a, b, c, d) in [(1, 0, 1, 1), (2, 1, 1, 1), (1, 1, 2, 3), (3, 2, 4, 3), (2, 3, 5, 8), (5, 3, 3, 2), (4, 7, 5, 9)]:
        # build the same matrix as a word in T, S via continued fractions is tedious; instead check
        # the cocycle-free identity rho(T^u g T^v) = rho(T)^u rho(g) rho(T)^v
        for u in range(3):
            for v in range(3):
                g1 = rho_matrix_shintani(a, b, c, d)
                a2, b2, c2, d2 = a + u * c, b + u * d, c, d  # T^u g
                a2, b2, c2, d2 = a2, b2 + v * a2, c2, d2 + v * c2  # (T^u g) T^v
                lhs = rho_matrix_shintani(a2, b2, c2, d2)
                Tu = [[T[i][j] ** u if i == j else 0 for j in range(8)] for i in range(8)]
                Tv = [[T[i][j] ** v if i == j else 0 for j in range(8)] for i in range(8)]
                rhs = mm(mm(Tu, g1), Tv)
                worst = max(worst, maxdiff(lhs, rhs))
    out.append("(A) rho(T^u g T^v) = rho(T)^u rho(g) rho(T)^v: max diff %.2e" % worst)
    # S^2 = Z, rho(Z) e_h = i^{(b- - b+)}... check (ST)^3 = S^2
    S2 = mm(S, S)
    ST = mm(S, T)
    ST3 = mm(mm(ST, ST), ST)
    out.append("(A) (ST)^3 = S^2: max diff %.2e; S^2 e_h = c e_{-h} with c = %s" %
               (maxdiff(ST3, S2), S2[7][1]))
    # (B) invariant subspace
    V = [[0] * 8 for _ in range(3)]
    V[0][0], V[0][4] = 1, -1
    V[1][1], V[1][7] = 1, 1
    V[2][3], V[2][5] = 1, 1

    def in_span(vec):
        # least squares onto V (V orthogonal basis)
        res = list(vec)
        for w in V:
            nw = sum(abs(t) ** 2 for t in w)
            coef = sum(vec[i] * w[i].conjugate() if isinstance(w[i], complex) else vec[i] * w[i] for i in range(8)) / nw
            res = [res[i] - coef * w[i] for i in range(8)]
        return max(abs(t) for t in res)

    worst = 0
    for M in (S, T):
        for w in V:
            img = [sum(M[i][j] * w[j] for j in range(8)) for i in range(8)]
            worst = max(worst, in_span(img))
    out.append("(B) V = <e0-e4, e1+e7, e3+e5> invariant under rho(S), rho(T): residual %.2e" % worst)
    # matrices of rho on V in basis (v0, v1, v3)
    for name, M in (("T", T), ("S", S)):
        rows = []
        for w in V:
            img = [sum(M[i][j] * w[j] for j in range(8)) for i in range(8)]
            coefs = [sum(img[i] * V[k][i] for i in range(8)) / sum(abs(t) ** 2 for t in V[k]) for k in range(3)]
            rows.append(coefs)
        out.append("    rho(%s) on V (columns = images of v0, v1, v3): %s" %
                   (name, [[complex(round(z.real, 6), round(z.imag, 6)) for z in r] for r in rows]))

    # (C) Theorem 2 sums
    kap = None
    worst_c, worst_e, worst_im = 0, 0, 0
    for n in [1, 2, 3, 4, 5, 6, 7, 11, 12, 23, 30]:
        for c in range(1, 41):
            X = sum(kloost(al, 0, 1, -16 * n, c) - kloost(al, 4, 1, -16 * n, c) for al in (1, 7))
            for al in (1, 7):
                for be in (0, 4):
                    worst_im = max(worst_im, abs(kloost(al, be, 1, -16 * n, c).imag))
            if c % 2 == 0:
                worst_e = max(worst_e, abs(X))
            else:
                target = math.sqrt(c) * S_root(n, c)
                if kap is None and abs(target) > 1e-6:
                    kap = X / target
                if abs(target) > 1e-9 or abs(X) > 1e-9:
                    worst_c = max(worst_c, abs(X - kap * target))
    out.append("(C) Thm 2: X_n(c) = kappa sqrt(c) S_n(c) (c odd), 0 (c even); kappa = %s" % kap)
    out.append("    n in {1..7,11,12,23,30}, c <= 40: max |X - kappa sqrt c S_n(c)| (odd c) = %.2e,"
               " max |X| (even c) = %.2e, max |Im S_{al,be}| = %.2e" % (worst_c, worst_e, worst_im))
    # (D) Theorem 3 sums
    kap2 = None
    worst_d, worst_im2 = 0, 0
    for n in [1, 2, 3, 4, 5, 6, 10, 12]:
        D = 8 * n - 1
        r = 1 if n % 2 == 0 else 3
        for c in range(1, 31):
            Y = 0
            for al in (1, 7):
                for be in (r, 8 - r):
                    s = kloost(al, be, 1, -D, c)
                    worst_im2 = max(worst_im2, abs(s.imag))
                    Y += s
            target = math.sqrt(c) * S_zagier(D, 16 * c)
            if kap2 is None and abs(target) > 1e-6:
                kap2 = Y / target
            worst_d = max(worst_d, abs(Y - kap2 * target))
            # other components vanish identically for this D?
    out.append("(D) Thm 3: Y_n(c) = kappa' sqrt(c) S_D(16c); kappa' = %s" % kap2)
    out.append("    n in {1,...,6,10,12}, c <= 30: max |Y - kappa' sqrt c S_D(16c)| = %.2e, max |Im S| = %.2e"
               % (worst_d, worst_im2))
    # which (al,be) carry the Theorem 3 sums: components be = +-r' with r' != r vanish
    z = 0
    for n in [1, 2, 3, 4]:
        D = 8 * n - 1
        r = 1 if n % 2 == 0 else 3
        rr = 3 if r == 1 else 1
        for c in range(1, 20):
            for al in (1, 7):
                for be in (rr, 8 - rr, 0, 2, 4, 6):
                    if (Fr(-D, 2 * DELTA) - qval(Fr(be, 8))).denominator == 1:
                        z = max(z, abs(kloost(al, be, 1, -D, c)))
    out.append("    (index-compatible components other than be = +-r: max |S| = %.2e)" % z)

    # (F) individual sums: symmetry S_{al,be} = S_{-al,-be}, and S_{1,0} = -S_{1,4} (c odd), = S_{1,4} (c even)
    w1 = w2 = w3 = 0
    for n in [1, 2, 3, 5, 12]:
        for c in range(1, 31):
            s10, s14 = kloost(1, 0, 1, -16 * n, c), kloost(1, 4, 1, -16 * n, c)
            s70, s74 = kloost(7, 0, 1, -16 * n, c), kloost(7, 4, 1, -16 * n, c)
            w1 = max(w1, abs(s10 - s70), abs(s14 - s74))
            if c % 2:
                w2 = max(w2, abs(s10 + s14), abs(s10 - math.sqrt(2) / 4 * math.sqrt(c) * S_root(n, c)))
            else:
                w3 = max(w3, abs(s10 - s14))
    out.append("(F) S_{1,be} = S_{7,-be}: %.1e;  c odd: S_{1,0} = -S_{1,4} = (sqrt2/4) sqrt(c) S_n(c): %.1e;"
               "  c even: S_{1,0} = S_{1,4}: %.1e" % (w1, w2, w3))
    print("\n".join(out))
    with open(__file__.replace("g1_weil.py", "g1_weil_output.txt"), "w") as f:
        f.write("\n".join(out) + "\n")


if __name__ == "__main__":
    main()
