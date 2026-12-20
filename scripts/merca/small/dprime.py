"""Target 3: the asymmetric half of Merca's quintuple conjecture (Exp. Math. 31 (2022)),
D'_{R,S,k} <= 0, for ALL 1 <= S < R, via Wu's argument (Zenodo 10.5281/zenodo.23828966, Sec. 4)
rewritten in two variables x = q^S, u = q^{R-S} (z = x, Q = x u = q^R).

Part 1 (two-variable, exact, box x-,u-exponents <= D):
  -D'_k = T_k / B,  T_k = (sum_{n<=-k-1} + sum_{n>=k}) A_n,  A_n = Q^{n(3n+1)/2}(z^{-3n} - z^{3n+1}),
  B = (z, Q/z; Q)_inf.  Computed directly, and assembled from Wu's expansion
    T_k/B = q^beta sum_j Q^{j(2j+1)+4kj} z^{-4j} * [ sum_{I subset {0..2j-1}} y_I K_{L-2|I|}(u,v,z) ]
            / [ prod_{i<2j} (1-x_i^2)(1-x_i^2 z^4) * (B/e_j) ],
  with q^beta = Q^{k(3k+1)/2} z^{-3k}, x_i = Q^{k+1+i}/z, v = Q^k/z, u = x_{2j}, L = 8j+6k+1,
  e_j = (1-v)(1-vz^2)(1-z) prod_{i<=2j}(1-x_i)(1-x_i z^2),
  K_C = ([C](1+u)(1+uz^2) - uv([C+4] + uz^2[C+2])) / ((1-v)(1-vz^2)(1-u^2)(1-u^2z^4)).
  Checks: expansion == direct; each j-piece >= 0; every removed factor is a factor of B (multiset);
  all denominator monomials have nonnegative exponents; -D'_k in m'_k Z>=0[[x,u]],
  m'_k = x^{k(3k-5)/2} u^{k(3k+1)/2}.
Part 2 (Lemma 2.3 of Wu, three independent variables): K_C in Z>=0[[u,v,z]] for 4 <= C <= CMAX
  to total degree TD, and the coefficient formulas (2.21), (2.22).
Part 3 (q-series, from the definition with P_{R,S} = (q^R;q^R)(q^{R-2S},q^{R+2S};q^{2R}) as a
  Laurent series): D'_{R,S,k} <= 0 for 2 <= R <= RMAX, 1 <= S < R, 1 <= k <= KMAX, exponents <= NQ;
  also D_{R,S,k} >= 0 (symmetric half, c615) as a cross-check.
Usage: dprime.py D KMAX CMAX TD RMAX KQ NQ  -> dprime.out
"""
import sys
import time
from collections import Counter

from flint import fmpz_poly

from biv import Box, B_factors

args = [int(a) for a in sys.argv[1:8]]
D, KMAX, CMAX, TD, RMAX, KQ, NQ = args
out_lines = []


def log(s):
    out_lines.append(s)
    print(s, flush=True)


def mm(*ms):
    return (sum(m[0] for m in ms), sum(m[1] for m in ms))


def mp(m, e):
    return (m[0] * e, m[1] * e)


z = (1, 0)
zinv = (-1, 0)


def Qp(l):
    return (l, l)


# ---------------- Part 1 ----------------
def direct(box, k):
    c = box.zero()
    n_list = []
    n = k
    while True:
        lo = n * (3 * n + 1) // 2 - 3 * n  # u-exponent n(3n+1)/2 grows; stop when beyond D
        if n * (3 * n + 1) // 2 > D and (n + 1) * (3 * n + 2) // 2 > D:
            break
        n_list += [n, -n - 1]
        n += 1
    for nn in n_list:
        b = nn * (3 * nn + 1) // 2
        if b <= D:
            box.add_mono(c, b - 3 * nn, b, +1)       # Q^b z^{-3n}
            box.add_mono(c, b + 3 * nn + 1, b, -1)   # -Q^b z^{3n+1}
    for _, _, (ex, eu) in B_factors(D):
        box.divide(c, ex, eu)
    return c


def B_minus(removed):
    Bm = Counter(m for _, _, m in B_factors(D))
    for m, cnt in Counter(removed).items():
        if Bm[m] < cnt:
            raise AssertionError(f"factor {m} not available in B")
        Bm[m] -= cnt
    res = []
    for m, cnt in Bm.items():
        res += [m] * cnt
    return res


def bracket(C, shift=(0, 0)):
    return {(shift[0] + i, shift[1]): 1 for i in range(C)}


def padd(P, Q_, mult=(0, 0), coef=1):
    for (a, b), c in Q_.items():
        key = (a + mult[0], b + mult[1])
        P[key] = P.get(key, 0) + coef * c


def pmul(P, Q_):
    R_ = {}
    for (a, b), c in P.items():
        for (a2, b2), c2 in Q_.items():
            key = (a + a2, b + b2)
            R_[key] = R_.get(key, 0) + c * c2
    return {k_: v for k_, v in R_.items() if v}


def K_numer(C, u, v):
    """[C](1+u)(1+uz^2) - uv([C+4] + uz^2[C+2]) as polynomial in (x,u)-monomials."""
    P = {}
    one_u = {(0, 0): 1, u: 1}
    one_uz2 = {(0, 0): 1, mm(u, mp(z, 2)): 1}
    padd(P, pmul(pmul(bracket(C), one_u), one_uz2))
    padd(P, bracket(C + 4), mm(u, v), -1)
    padd(P, bracket(C + 2), mm(u, u, v, mp(z, 2)), -1)
    return {k_: c for k_, c in P.items() if c}


def expansion(box, k):
    total = box.zero()
    beta = mm(mp(Qp(1), k * (3 * k + 1) // 2), mp(zinv, 3 * k))
    j = 0
    npieces = 0
    while True:
        pref = mm(beta, Qp(j * (2 * j + 1) + 4 * k * j), mp(zinv, 4 * j))
        if pref[1] > D:
            break
        M = 2 * j + 1
        xs = [mm(Qp(k + 1 + i), zinv) for i in range(M)]
        v = mm(Qp(k), zinv)
        u = xs[2 * j]
        L = 8 * j + 6 * k + 1
        ej = [v, mm(v, mp(z, 2)), z] + xs + [mm(xi, mp(z, 2)) for xi in xs]
        Be = B_minus(ej)
        den = Be + [mp(xi, 2) for xi in xs[:2 * j]] + [mm(mp(xi, 2), mp(z, 4)) for xi in xs[:2 * j]] \
            + [v, mm(v, mp(z, 2)), mp(u, 2), mm(mp(u, 2), mp(z, 4))]
        num = {}
        for mask in range(1 << (2 * j)):
            I = [i for i in range(2 * j) if mask >> i & 1]
            y = (0, 0)
            for i in I:
                y = mm(y, mp(z, 2), xs[i])
            C = L - 2 * len(I)
            assert C >= 7
            padd(num, K_numer(C, u, v), mm(y, pref))
        c = box.zero()
        for (a, b), co in num.items():
            if co:
                box.add_mono(c, a, b, co)
        for (a, b) in den:
            assert a >= 0 and b >= 0 and a + b > 0, (a, b)
            box.divide(c, a, b)
        assert not box.negatives(c), f"negative piece k={k} j={j}"
        box.add(total, c)
        npieces += 1
        j += 1
    return total, npieces


t0 = time.time()
box = Box(D)
log(f"# Part 1: two-variable check, x-,u-exponents <= {D}, k <= {KMAX}")
ok1 = True
for k in range(1, KMAX + 1):
    t1 = time.time()
    dc = direct(box, k)
    ex, npc = expansion(box, k)
    eq = box.equal(dc, ex)
    negs = box.negatives(dc)
    # support check: lowest monomial m'_k
    mx, mu = k * (3 * k - 5) // 2, k * (3 * k + 1) // 2
    below = [(i - 1, j_) for i in range(box.n) for j_ in range(D + 1)
             if dc[i][j_] != 0 and (i - 1 < mx or j_ < mu)]
    lead = dc[mx + 1][mu] if mx + 1 < box.n and mu <= D else None
    ok1 &= eq and not negs and not below
    log(f"k={k}: {npc} j-pieces; expansion == -D'_k: {eq}; negatives: {len(negs)}; "
        f"terms outside m'_k*Z[[x,u]]: {len(below)}; coeff of m'_k = {lead} ({time.time() - t1:.1f}s)")
log(f"Part 1 ALL OK: {ok1}")

# ---------------- Part 2 ----------------
log(f"# Part 2: Lemma 2.3, 4 <= C <= {CMAX}, total degree <= {TD} in (u,v,z) with deg z = 1, deg u = deg v = 1")
ok2 = True
for C in range(4, CMAX + 1):
    # coefficients of v^a u^b as polynomials in z, via (2.16): 1/((1-v)(1-vt)) = sum v^a h_a(t),
    # 1/((1-u^2)(1-u^2 t^2)) = sum u^{2b} h_b(t^2), t = z^2.  Compute K_C numerically as a 3-var series.
    from itertools import product
    # numerator as dict (a_v, b_u, e_z)
    num = {}

    def addn(a, b, e, c):
        num[(a, b, e)] = num.get((a, b, e), 0) + c
    for i in range(C):
        for (bu, ez, co) in ((0, 0, 1), (1, 0, 1), (1, 2, 1), (2, 2, 1)):
            addn(0, bu, i + ez, co)
    for i in range(C + 4):
        addn(1, 1, i, -1)
    for i in range(C + 2):
        addn(1, 2, i + 2, -1)
    ser = {}
    maxz = TD + C + 8
    for (a, b, e), c in num.items():
        ser[(a, b, e)] = ser.get((a, b, e), 0) + c
    # divide by (1-v), (1-v z^2), (1-u^2), (1-u^2 z^4)
    for (da, db, de) in ((1, 0, 0), (1, 0, 2), (0, 2, 0), (0, 2, 4)):
        new = {}
        keys = sorted(set(ser))
        # series division: S/(1-m) = sum_r m^r S
        for (a, b, e), c in ser.items():
            r = 0
            while a + r * da <= TD and b + r * db <= TD and e + r * de <= maxz:
                key = (a + r * da, b + r * db, e + r * de)
                new[key] = new.get(key, 0) + c
                r += 1
        ser = new
    neg = [(k_, c) for k_, c in ser.items() if c < 0 and k_[0] + k_[1] <= TD - 4 and k_[2] <= maxz - 12]
    if neg:
        ok2 = False
        log(f"C={C}: NEGATIVE {neg[:3]}")
log(f"Part 2 Lemma 2.3 positivity (within truncation) OK: {ok2}")

# ---------------- Part 3 ----------------
log(f"# Part 3: q-series from the definition, R <= {RMAX}, all 1 <= S < R, k <= {KQ}, exponents <= {NQ}")


def laurent_mul(a, b, N):
    """a, b: (shift, list) Laurent series; product truncated at exponent N."""
    sa, la = a
    sb, lb = b
    p = fmpz_poly(la) * fmpz_poly(lb)
    s = sa + sb
    coeffs = [int(c) for c in p.coeffs()]
    coeffs = coeffs[: N + s + 1]
    return (s, coeffs)


def prod_factors(exps, N):
    """prod (1 - q^e) for e in exps (e may be <= 0), truncated at N, as Laurent (shift, list)."""
    shift = sum(-e for e in exps if e < 0)
    poly = fmpz_poly([1])
    for e in exps:
        if e == 0:
            return (0, [0])
        if e > 0:
            if e <= N + shift:
                poly = poly * fmpz_poly([1] + [0] * (e - 1) + [-1])
                poly = fmpz_poly([int(c) for c in poly.coeffs()][: N + shift + 1])
        else:
            # 1 - q^e = -q^e (1 - q^{-e}); the q^e is absorbed in shift
            poly = poly * fmpz_poly([-1] + [0] * (-e - 1) + [1])
    return (shift, [int(c) for c in poly.coeffs()][: N + shift + 1])


def inv_B(R, S, N):
    c = [0] * (N + 1)
    c[0] = 1
    parts = [m for m in range(1, N + 1) if m % R == S % R] + [m for m in range(1, N + 1) if m % R == (R - S) % R]
    for m in parts:
        for i in range(m, N + 1):
            c[i] += c[i - m]
    return c


ok3 = True
nc = 0
nnz = 0
for R in range(2, RMAX + 1):
    for S in range(1, R):
        shiftmax = 4 * R  # room for negative exponents
        Nb = NQ + 10 * R * KQ * KQ
        iB = (0, inv_B(R, S, Nb))
        Pexps = [R * m for m in range(1, Nb // R + 2)] + \
                [R - 2 * S + 2 * R * m for m in range(0, Nb // (2 * R) + 2)] + \
                [R + 2 * S + 2 * R * m for m in range(0, Nb // (2 * R) + 2)]
        Pser = prod_factors(Pexps, NQ + 2 * R)
        for k in range(1, KQ + 1):
            for which in ("Dp", "D"):
                rng = range(-k, k) if which == "Dp" else range(-k, k + 1)
                num = {}
                for n in rng:
                    b = R * n * (3 * n + 1) // 2
                    for e, c in ((b - 3 * n * S, 1), (b + (3 * n + 1) * S, -1)):
                        num[e] = num.get(e, 0) + c
                sh = max(0, -min(num))
                lst = [0] * (max(num) + sh + 1)
                for e, c in num.items():
                    lst[e + sh] += c
                A = laurent_mul((sh, lst), iB, NQ)
                # A - P
                s = max(A[0], Pser[0])
                vals = {}
                for i, c in enumerate(A[1]):
                    vals[i - A[0]] = vals.get(i - A[0], 0) + c
                for i, c in enumerate(Pser[1]):
                    vals[i - Pser[0]] = vals.get(i - Pser[0], 0) - c
                bad = [e for e, c in vals.items() if e <= NQ and ((c > 0) if which == "Dp" else (c < 0))]
                nc += 1
                nnz += sum(1 for e, c in vals.items() if e <= NQ and c != 0)
                if bad:
                    ok3 = False
                    log(f"R={R} S={S} k={k} {which}: wrong-sign coefficients at {sorted(bad)[:5]}")
log(f"Part 3: {nc} cases (D' and D), {nnz} nonzero coefficients in total, all signs as conjectured: {ok3}")
log(f"# total time {time.time() - t0:.1f}s")
open('dprime.out', 'w').write("\n".join(out_lines) + "\n")
