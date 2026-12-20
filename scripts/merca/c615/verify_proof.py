"""End-to-end exact check of the positive expansion of G_k = -(T_- + T_+) (Section 5 of RESULTS.md,
following Wu's argument, rewritten in two variables x = q^S, u = q^{R-S}).

For each k, the explicit expansion
   G_k = q^alpha * sum_j a_-^{4j} Q^{j(2j-1)} * sum of explicitly positive pieces
is assembled piece by piece as a bivariate series (every numerator is a polynomial with
nonnegative coefficients, every denominator a product of factors 1 - x^i u^j with i, j >= 0,
(i,j) != (0,0)), and compared coefficientwise with G_k computed directly from its definition.
Also checks: every piece is nonnegative; every denominator monomial has nonnegative
exponents; every factor removed from B really is a factor of B (as a multiset).
Output: verify_proof.out
"""
import sys
import time
from collections import Counter
from biv import Box, G_direct, B_factors

D = int(sys.argv[1]) if len(sys.argv) > 1 else 80
KMAX = int(sys.argv[2]) if len(sys.argv) > 2 else 6


def mono_mul(*ms):
    return (sum(m[0] for m in ms), sum(m[1] for m in ms))


def mpow(m, e):
    return (m[0] * e, m[1] * e)


z = (1, 0)
Q = (1, 1)
zinv = (-1, 0)


def Qpow(l):
    return (l, l)


def poly_bracket(C, shift=(0, 0), start=0):
    """{shift * z^i : start <= i < C} as dict."""
    return {(shift[0] + i, shift[1]): 1 for i in range(start, C)}


def addto(P, Pn, mult=(0, 0), coef=1):
    for (a, b), c in Pn.items():
        key = (a + mult[0], b + mult[1])
        P[key] = P.get(key, 0) + coef * c


def series_from(box, poly, denoms):
    c = box.zero()
    for (a, b), co in poly.items():
        if co < 0:
            raise AssertionError("negative numerator coefficient")
        box.add_mono(c, a, b, co)
    for (a, b) in denoms:
        if not (a >= 0 and b >= 0 and a + b > 0):
            raise AssertionError(f"bad denominator monomial {(a,b)}")
        box.divide(c, a, b)
    return c


def B_minus(removed, D):
    """Multiset of B's factor monomials (truncated to degree D) minus `removed` (must be sub-multiset)."""
    Bm = Counter(m for _, _, m in B_factors(D))
    R = Counter(removed)
    for m, c in R.items():
        if Bm[m] < c:
            raise AssertionError(f"factor {m} not available in B")
        Bm[m] -= c
    out = []
    for m, c in Bm.items():
        out += [m] * c
    return out


def expansion(box, k):
    D = box.D
    K = k - 1
    P0 = (K + 1) * (3 * K + 2) // 2
    pref_alpha = (P0 - (3 * K + 2), P0)
    total = box.zero()
    npieces = 0
    j = 0
    while True:
        Pj = 4 * j * (K + 1) + j * (2 * j - 1)
        pref = mono_mul(pref_alpha, (Pj - 4 * j, Pj))
        if pref[1] > D:
            break
        M = 2 * j + 2
        xs = [mono_mul(Qpow(K + 1 + i), zinv) for i in range(M)]
        L = 8 * j + 6 * K + 5
        U = mono_mul(Qpow(K + 2 * j + 2), zinv)
        X = mono_mul(Qpow(2 * (K + j + 1)), mpow(zinv, 2))
        assert X == mpow(xs[j], 2)
        Y = mono_mul(X, mpow(z, 4))
        dj = [z] + [mono_mul(Qpow(l), zinv) for l in range(K + 1, K + 2 * j + 3)] \
                 + [mono_mul(Qpow(l), z) for l in range(K + 1, K + 2 * j + 3)]
        pj = [mpow(xi, 2) for xi in xs] + [mono_mul(mpow(xi, 2), mpow(z, 4)) for xi in xs]
        subsets = []
        for mask in range(1 << M):
            I = [i for i in range(M) if mask >> i & 1]
            y = (0, 0)
            for i in I:
                y = mono_mul(y, mpow(z, 2), xs[i])
            subsets.append((y, L - 2 * len(I)))
        pieces = []   # (numerator poly, denominator list)
        if K >= 1:
            v = mono_mul(Qpow(K), zinv)
            ej = [v] + dj
            Bd = B_minus(dj, D)        # B / d_j
            Be = B_minus(ej, D)        # B / e_j
            pjY = list(pj)
            pjY.remove(Y)
            N1, N2, N3 = {}, {}, {}
            for y, C in subsets:
                assert C >= 7
                addto(N1, poly_bracket(C), y)
                addto(N2, poly_bracket(C + 2), mono_mul(y, U))
                addto(N3, poly_bracket(C - 2), mono_mul(y, Y))
            # P1 = [C]/((1-v) p_j/(1-Y)) * e_j/B   = N1 / (Bd + pjY)
            pieces.append((N1, Bd + pjY))
            # P2 = U[C+2]/p_j * e_j/B             = N2 / (Be + pj)
            pieces.append((N2, Be + pj))
            # P3 = Y[C-2]/((1-v)p_j) * e_j/B      = N3 / (Bd + pj)
            pieces.append((N3, Bd + pj))
        elif j >= 1:
            Bd = B_minus(dj, D)
            pjY = list(pj); pjY.remove(Y)
            pjX = list(pj); pjX.remove(X)
            N1, N2, N3 = {}, {}, {}
            for y, C in subsets:
                assert C >= 5
                addto(N1, {(C - 1, 0): 1}, y)            # z^{C-1}/(1-X)
                addto(N2, {(0, 0): 1}, y)                # 1/(1-Y)
                addto(N3, poly_bracket(C - 1, start=1), y)  # z+..+z^{C-2}
            # W_C/p_j = (1-X)(1-Y) J_C / p_j = z^{C-1}/(p_j/(1-Y)) + 1/(p_j/(1-X)) + (z+..+z^{C-2})/p_j
            pieces.append((N1, Bd + pjY))
            pieces.append((N2, Bd + pjX))
            pieces.append((N3, Bd + pj))
        else:   # K = 0, j = 0 : formula (3.17) of Wu
            Bd = B_minus(dj, D)
            Xm = X
            b = mpow(xs[1], 2)
            bz4 = mono_mul(b, mpow(z, 4))
            Xz4 = Y
            assert sorted(pj) == sorted([Xm, Xz4, b, bz4])

            def J(C, extra):
                # J_C = z^{C-1}/(1-X) + 1/(1-X z^4) + (z+..+z^{C-2})/((1-X)(1-Xz^4)), times monomial extra
                return [({mono_mul(extra, (C - 1, 0)): 1}, [Xm]),
                        ({extra: 1}, [Xz4]),
                        ({mono_mul(extra, (i, 0)): 1 for i in range(1, C - 1)}, [Xm, Xz4])]
            num_terms = []
            num_terms += J(5, (0, 0))
            num_terms += J(3, mono_mul(mpow(Q, 2), z))
            num_terms.append(({mono_mul(mpow(Q, 3), mpow(z, 2)): 1}, []))
            Qz = mono_mul(Q, z)
            num_terms.append(({mono_mul(Qz, (1, 0)): 1, mono_mul(Qz, (2, 0)): 1}, [Xm]))
            num_terms.append(({Qz: 1}, [Xz4]))
            for P, den in num_terms:
                if P:
                    pieces.append((P, Bd + den + [b, bz4]))
            pieces.append(({mono_mul(Qz, Xm, (5, 0)): 1}, Bd + [Xm, Xz4, bz4]))
        for P, den in pieces:
            Pp = {}
            addto(Pp, P, pref)
            s = series_from(box, Pp, den)
            assert not box.negatives(s)
            box.add(total, s)
            npieces += 1
        j += 1
    return total, j, npieces


t0 = time.time()
box = Box(D)
lines = [f"# D={D} (x- and u-exponents <= D), k <= {KMAX}"]
allok = True
for k in range(1, KMAX + 1):
    t1 = time.time()
    direct = G_direct(box, k)
    exp, nj, npc = expansion(box, k)
    ok = box.equal(direct, exp)
    allok &= ok
    lines.append(f"k={k}: j=0..{nj-1} used, {npc} positive pieces; expansion == G_k: {ok}; "
                 f"G_k negatives: {len(box.negatives(direct))}  ({time.time()-t1:.1f}s)")
lines.append(f"ALL OK: {allok}")
lines.append(f"# time {time.time()-t0:.1f}s")
open('verify_proof.out', 'w').write("\n".join(lines) + "\n")
print("\n".join(lines))
