"""Real-ray asymptotic expansion of generalized Nahm sums, independent of perturbative.py.

A generalized Nahm datum (A, B, s, W, E) defines, with q = e^{-h},

    Phi(q) = (q)_oo^s * sum_{n in Z_{>=0}^N} q^{n.A.n/2 + B.n} * prod_j (q)_{w_j . n}^{-e_j}

(w_j = rows of W, nonnegative integer vectors; e_j integers, e_j > 0 means a Pochhammer in the denominator).
Writing (q)_m = (q)_oo / (q^{m+1};q)_oo and l_h(u) = log(e^{-u} q; q)_oo, the log of the summand is
sigma*log(q)_oo + Psi_h(n h), sigma = s - sum e_j, with

    Psi_h(lam) = -lam.A.lam/(2h) - B.lam + sum_j e_j l_h(w_j . lam),
    l_h(u) = -Li2(e^{-u})/h - g(u)/2 - sum_{r>=1} B_{2r}/(2r)! h^{2r-1} g^{(2r-1)}(u),  g(u) = log(1-e^{-u})
    log(q)_oo = -pi^2/(6h) + (1/2) log(2 pi/h) + h/24 + O(e^{-4 pi^2/h}).

Theorem 2 of RESULTS2.md: if F(lam) = -lam.A.lam/2 - sum_j e_j Li2(e^{-w_j.lam}) has a unique nondegenerate
maximum lam* in the open orthant (and the boundary/infinity conditions hold), then

    Phi(e^{-h}) ~ C h^kappa e^{V/h} exp(sum_{m>=1} d_m h^m),
    V = F(lam*) - sigma pi^2/6,  kappa = -(sigma+N)/2,
    C = (2 pi)^{(sigma+N)/2} det(-Hess F)^{-1/2} exp(G0(lam*)),  G0 = -B.lam - (1/2) sum e_j g(w_j.lam),

and the d_m come from formal Gaussian integration (Wick's theorem).  This module computes all of these, either
in floating point (mpmath.mp) or with rigorous interval enclosures (mpmath.iv, with a Krawczyk-certified saddle).
"""

import itertools
from fractions import Fraction
from functools import lru_cache

import mpmath as mp
from mpmath import iv

BERN = {
    2: Fraction(1, 6),
    4: Fraction(-1, 30),
    6: Fraction(1, 42),
    8: Fraction(-1, 30),
    10: Fraction(5, 66),
}


def li_neg_polys(nmax):
    """Integer polynomials P_n (coefficient lists) with Li_{-n}(x) = P_n(x) / (1-x)^{n+1}, n = 0..nmax."""
    P = [[0, 1]]  # Li_0 = x/(1-x)
    for n in range(nmax):
        p = P[-1]
        # P_{n+1} = x * (P_n' (1-x) + (n+1) P_n)
        dp = [i * p[i] for i in range(1, len(p))] + [0]
        t = [0] * (len(p) + 1)
        for i, c in enumerate(dp):
            t[i] += c
            t[i + 1] -= c
        for i, c in enumerate(p):
            t[i] += (n + 1) * c
        P.append([0] + t)
    return P


class Ctx:
    """Arithmetic context: floating point (mp) or interval (iv)."""

    def __init__(self, interval=False, dps=50):
        self.interval = interval
        self.m = iv if interval else mp
        self.m.dps = dps
        mp.mp.dps = dps

    def num(self, x):
        if isinstance(x, Fraction):
            return self.m.mpf(x.numerator) / self.m.mpf(x.denominator)
        return self.m.mpf(x)


def li_neg(ctx, n, x, P):
    """Li_{-n}(x) for n >= 0 (x a context number in (0,1))."""
    p = P[n]
    num = ctx.num(0)
    for c in reversed(p):
        num = num * x + c
    return num / (1 - x) ** (n + 1)


class Datum:
    def __init__(self, A, B, W, E, s=0, name=""):
        self.A = [[Fraction(a) for a in row] for row in A]
        self.B = [Fraction(b) for b in B]
        self.W = [list(w) for w in W]
        self.E = list(E)
        self.s = s
        self.N = len(B)
        self.sigma = s - sum(E)
        self.name = name


def grad_hess(ctx, D, lam):
    """Gradient and Hessian of F at lam (context numbers)."""
    N = D.N
    m = ctx.m
    g = [-sum(ctx.num(D.A[i][k]) * lam[k] for k in range(N)) for i in range(N)]
    H = [[-ctx.num(D.A[i][k]) for k in range(N)] for i in range(N)]
    for w, e in zip(D.W, D.E):
        s = sum(w[i] * lam[i] for i in range(N))
        x = m.exp(-s)
        l1 = -m.log(1 - x)  # Li_1(x); d/ds[-Li2(e^{-s})] = Li_1(e^{-s})
        l0 = x / (1 - x)  # d^2/ds^2[-Li2(e^{-s})] = -Li_0(e^{-s})
        for i in range(N):
            if w[i]:
                g[i] += e * w[i] * l1
                for k in range(N):
                    if w[k]:
                        H[i][k] += -e * w[i] * w[k] * l0
    return g, H


def solve_saddle_mp(D, guess=None, dps=50):
    mp.mp.dps = dps
    ctx = Ctx(False, dps)
    N = D.N
    lam = mp.matrix([mp.mpf(guess[i]) if guess else mp.mpf(0.5) for i in range(N)])
    for it in range(200):
        g, H = grad_hess(ctx, D, list(lam))
        step = mp.lu_solve(mp.matrix(H), mp.matrix(g))
        # damped Newton keeping lam in the orthant
        t = mp.mpf(1)
        while any(lam[i] - t * step[i] <= 0 for i in range(N)):
            t /= 2
        lam = lam - t * step
        if mp.norm(step) < mp.mpf(10) ** (-dps + 5):
            break
    return [lam[i] for i in range(N)]


def mat_inv_iv(M):
    """Inverse of a small interval matrix by Gauss-Jordan (used only for point matrices -> preconditioner)."""
    n = len(M)
    a = [
        row[:] + [mp.mpf(1) if i == j else mp.mpf(0) for j in range(n)]
        for i, row in enumerate(M)
    ]
    for c in range(n):
        p = max(range(c, n), key=lambda r: abs(a[r][c]))
        a[c], a[p] = a[p], a[c]
        piv = a[c][c]
        a[c] = [v / piv for v in a[c]]
        for r in range(n):
            if r != c:
                f = a[r][c]
                a[r] = [vr - f * vc for vr, vc in zip(a[r], a[c])]
    return [row[n:] for row in a]


def krawczyk(D, lam_mp, rad=None, dps=50):
    """Certify a unique zero of grad F in a box around lam_mp (Krawczyk test). Returns interval vector."""
    N = D.N
    ctx = Ctx(True, dps)
    rad = rad or mp.mpf(10) ** (-dps // 2)
    m_pt = [iv.mpf(mp.mpf(v)) for v in lam_mp]
    box = [iv.mpf([mp.mpf(v) - rad, mp.mpf(v) + rad]) for v in lam_mp]
    # preconditioner Y ~ H(m)^{-1} in floating point
    mp.mp.dps = dps
    _, Hm = grad_hess(Ctx(False, dps), D, [mp.mpf(v) for v in lam_mp])
    Y = mat_inv_iv([[mp.mpf(v) for v in row] for row in Hm])
    ctx = Ctx(True, dps)
    gm, _ = grad_hess(ctx, D, m_pt)
    _, Hb = grad_hess(ctx, D, box)
    K = []
    for i in range(N):
        val = m_pt[i] - sum(iv.mpf(Y[i][k]) * gm[k] for k in range(N))
        for j in range(N):
            cij = (iv.mpf(1) if i == j else iv.mpf(0)) - sum(
                iv.mpf(Y[i][k]) * Hb[k][j] for k in range(N)
            )
            val += cij * (box[j] - m_pt[j])
        K.append(val)
    ok = all(K[i].a > box[i].a and K[i].b < box[i].b for i in range(N))
    return ok, K


# ---------- multivariate polynomials in x (N vars) and e = sqrt(h): dict {(gamma, epow): coeff} ----------


def poly_mul(P, Q, emax, zero):
    R = {}
    for (g1, e1), c1 in P.items():
        for (g2, e2), c2 in Q.items():
            e = e1 + e2
            if e > emax:
                continue
            key = (tuple(a + b for a, b in zip(g1, g2)), e)
            R[key] = R.get(key, zero) + c1 * c2
    return R


def linpow_terms(w, n):
    """Expansion of (w.x)^n / n! as {gamma: multinomial coefficient / n!} (Fractions)."""
    N = len(w)
    out = {}
    idx = [i for i in range(N) if w[i]]
    for comb in itertools.combinations_with_replacement(idx, n):
        gamma = [0] * N
        for i in comb:
            gamma[i] += 1
        gamma = tuple(gamma)
        if gamma in out:
            continue
        # coefficient of x^gamma in (w.x)^n/n! = prod w_i^{gamma_i} / prod gamma_i!
        c = Fraction(1)
        for i in range(N):
            for _ in range(gamma[i]):
                c *= w[i]
            for k in range(2, gamma[i] + 1):
                c /= k
        out[gamma] = c
    return out


def expansion(D, lam, ctx, order):
    """Return dict with V, kappa, C, d_1..d_order (context numbers) at the saddle lam (context numbers)."""
    N, m = D.N, ctx.m
    emax = 2 * order
    zero = ctx.num(0)
    P = li_neg_polys(2 * order + 12)
    sval = [sum(w[i] * lam[i] for i in range(N)) for w in D.W]
    xval = [m.exp(-s) for s in sval]

    def gder(n, j):
        # n-th derivative of g(u) = log(1-e^{-u}) at s_j, n >= 1: (-1)^{n+1} Li_{1-n}(x)
        return (-1) ** (n + 1) * li_neg(ctx, n - 1, xval[j], P)

    def Fder(n, j):
        # n-th derivative of f(s) = -Li2(e^{-s}) at s_j, n >= 2: -(-1)^n Li_{2-n}(x)  (Li_{2-n} = Li_{-(n-2)})
        return -((-1) ** n) * li_neg(ctx, n - 2, xval[j], P)

    expo = {}

    def add(gamma, epow, c):
        if epow <= emax:
            key = (gamma, epow)
            expo[key] = expo.get(key, zero) + c

    # F/h: cubic and higher Taylor terms of sum_j e_j f(w_j.lam), weight e^{n-2}
    for n in range(3, emax + 3):
        for j, (w, e) in enumerate(zip(D.W, D.E)):
            fd = Fder(n, j) * e
            for gamma, c in linpow_terms(w, n).items():
                add(gamma, n - 2, fd * ctx.num(c))
    # G0 = -B.lam - 1/2 sum e_j g(w_j.lam): degree n >= 1, weight e^n
    for i in range(N):
        gamma = tuple(1 if k == i else 0 for k in range(N))
        add(gamma, 1, -ctx.num(D.B[i]))
    for n in range(1, emax + 1):
        for j, (w, e) in enumerate(zip(D.W, D.E)):
            gd = gder(n, j) * (-ctx.num(Fraction(e, 2)))
            for gamma, c in linpow_terms(w, n).items():
                add(gamma, n, gd * ctx.num(c))
    # h^{2r-1} terms: G_{2r-1} = -B_{2r}/(2r)! sum_j e_j g^{(2r-1)}(w_j.lam) (+ sigma/24 for r = 1), weight e^{n+4r-2}
    for r in range(1, order + 1):
        base = 4 * r - 2
        if base > emax:
            break
        coef = -BERN[2 * r] / mp_factorial(2 * r)
        if r == 1:
            add(tuple([0] * N), base, ctx.num(Fraction(D.sigma, 24)))
        for n in range(0, emax - base + 1):
            for j, (w, e) in enumerate(zip(D.W, D.E)):
                gd = gder(2 * r - 1 + n, j) * ctx.num(coef * e)
                for gamma, c in (
                    linpow_terms(w, n).items() if n else [(tuple([0] * N), Fraction(1))]
                ):
                    add(gamma, base + n, gd * ctx.num(c))
    # exp(expo) truncated at e^emax
    ex = {(tuple([0] * N), 0): ctx.num(1)}
    term = dict(ex)
    for k in range(1, emax + 1):
        term = poly_mul(term, expo, emax, zero)
        term = {key: c / k for key, c in term.items()}
        for key, c in term.items():
            ex[key] = ex.get(key, zero) + c
    # Gaussian covariance S = (-H)^{-1}
    _, H = grad_hess(ctx, D, lam)
    negH = [[-H[i][k] for k in range(N)] for i in range(N)]
    S = inv_ctx(negH, ctx)
    det = det_ctx(negH, ctx)

    @lru_cache(None)
    def moment(gamma):
        if sum(gamma) == 0:
            return ctx.num(1)
        if sum(gamma) % 2:
            return zero
        i = next(k for k in range(N) if gamma[k])
        g1 = list(gamma)
        g1[i] -= 1
        tot = zero
        for j in range(N):
            if g1[j]:
                g2 = list(g1)
                g2[j] -= 1
                tot += S[i][j] * g1[j] * moment(tuple(g2))
        return tot

    series = [zero] * (emax + 1)
    for (gamma, epow), c in ex.items():
        series[epow] += c * moment(gamma)
    cs = [series[2 * k] for k in range(order + 1)]  # odd powers vanish by parity
    odd = [series[2 * k + 1] for k in range(order)]
    d = [zero] * (order + 1)
    for n in range(1, order + 1):
        t = cs[n]
        for k in range(1, n):
            t -= ctx.num(Fraction(k, n)) * d[k] * cs[n - k]
        d[n] = t
    # constants
    Fval = (
        -sum(ctx.num(D.A[i][k]) * lam[i] * lam[k] for i in range(N) for k in range(N))
        / 2
    )
    for s, e in zip(sval, D.E):
        Fval -= (
            e * m.polylog(2, m.exp(-s)) if not ctx.interval else e * li2_iv(m.exp(-s))
        )
    V = Fval - D.sigma * m.pi**2 / 6
    G0 = -sum(ctx.num(D.B[i]) * lam[i] for i in range(N))
    for x, e in zip(xval, D.E):
        G0 -= ctx.num(Fraction(e, 2)) * m.log(1 - x)
    kappa = Fraction(-(D.sigma + N), 2)
    C = (2 * m.pi) ** ctx.num(Fraction(D.sigma + N, 2)) * m.exp(G0) / m.sqrt(det)
    return dict(V=V, kappa=kappa, C=C, d=d[1:], odd=odd, det=det, x=xval)


def li2_iv(x):
    """Rigorous enclosure of Li2(x) for an interval x inside (0, 1/2]... general (0,1) via reflection."""
    # Li2(x) = sum x^n/n^2, tail after M terms <= x^{M+1}/((M+1)^2 (1-x)); use for x <= 0.75
    xa = x
    if xa.b <= 0.75:
        s = iv.mpf(0)
        p = iv.mpf(1)
        Mterms = (
            int(iv.dps * 3.4 / (-mp.log(float(xa.b)) / mp.log(10) * 3.32 + 1e-9)) + 20
        )
        Mterms = max(Mterms, 50)
        Mterms = min(Mterms, 20000)
        for n in range(1, Mterms + 1):
            p = p * xa
            s += p / (n * n)
        tail = p * xa / ((Mterms + 1) ** 2 * (1 - xa))
        return s + iv.mpf([0, tail.b])
    # reflection Li2(x) = pi^2/6 - log x log(1-x) - Li2(1-x)
    return iv.pi**2 / 6 - iv.log(xa) * iv.log(1 - xa) - li2_iv(1 - xa)


def mp_factorial(n):
    f = 1
    for k in range(2, n + 1):
        f *= k
    return f


def inv_ctx(M, ctx):
    n = len(M)
    a = [
        row[:] + [ctx.num(1) if i == j else ctx.num(0) for j in range(n)]
        for i, row in enumerate(M)
    ]
    for c in range(n):
        piv = a[c][c]  # -H is positive definite: no pivoting needed
        a[c] = [v / piv for v in a[c]]
        for r in range(n):
            if r != c:
                f = a[r][c]
                a[r] = [vr - f * vc for vr, vc in zip(a[r], a[c])]
    return [row[n:] for row in a]


def det_ctx(M, ctx):
    n = len(M)
    a = [row[:] for row in M]
    det = ctx.num(1)
    for c in range(n):
        piv = a[c][c]
        det *= piv
        for r in range(c + 1, n):
            f = a[r][c] / piv
            a[r] = [vr - f * vc for vr, vc in zip(a[r], a[c])]
    return det


def run(D, order=2, dps=50, guess=None, interval=False, verbose=True):
    lam = solve_saddle_mp(D, guess, dps)
    if not interval:
        ctx = Ctx(False, dps)
        res = expansion(D, lam, ctx, order)
        res["lam"] = lam
    else:
        ok, box = krawczyk(D, lam, dps=dps)
        if not ok:
            raise RuntimeError("Krawczyk test failed")
        ctx = Ctx(True, dps)
        res = expansion(D, box, ctx, order)
        res["lam"] = box
        res["certified_saddle"] = ok
    if verbose:
        print(f"== {D.name}  (N={D.N}, sigma={D.sigma}, interval={interval})")
        print(
            "  x at saddle (per Pochhammer):",
            [mp.nstr(mp.mpf(v.mid) if interval else v, 15) for v in res["x"]],
        )
        f = (lambda z: str(z)) if interval else (lambda z: mp.nstr(z, 30))
        print("  V     =", f(res["V"]))
        print("  kappa =", res["kappa"], "  C =", f(res["C"]))
        for k, dk in enumerate(res["d"], 1):
            print(f"  d{k}    =", f(dk))
        print(
            "  odd-order Gaussian terms (must vanish):",
            [mp.nstr(mp.mpf(o.mid) if interval else o, 3) for o in res["odd"]],
        )
    return res


# ---------------- data ----------------


def phi85():
    # (q)_oo^2 sum q^{a^2+a+b^2+b} (q)_{a+b} / ((q)_a^2 (q)_b^2)
    return Datum(
        A=[[2, 0], [0, 2]],
        B=[1, 1],
        W=[[1, 0], [0, 1], [1, 1]],
        E=[2, 2, -1],
        s=2,
        name="8_5 tail Phi",
    )


def pretzel(k, u):
    """Osburn-Storzer (5.4): tail of P(2k+1, 2u+1, 2); variables l_1..l_k, p_1..p_u."""
    N = k + u
    # L_j = l_j + ... + l_k, P_j = p_j + ... + p_u; exponent sum (L_j^2 + L_j) + sum (P_j^2 + P_j)
    M = []
    for j in range(k):
        M.append([1 if (i >= j and i < k) else 0 for i in range(N)])
    for j in range(u):
        M.append([1 if (i >= k + j) else 0 for i in range(N)])
    A = [
        [2 * sum(M[r][i] * M[r][c] for r in range(N)) for c in range(N)]
        for i in range(N)
    ]
    B = [sum(M[r][i] for r in range(N)) for i in range(N)]
    W, E = [], []
    for i in range(N):
        W.append([1 if c == i else 0 for c in range(N)])
        E.append(2 if i in (k - 1, N - 1) else 1)
    W.append([1 if c in (k - 1, N - 1) else 0 for c in range(N)])
    E.append(-1)
    return Datum(A=A, B=B, W=W, E=E, s=2, name=f"pretzel P({2 * k + 1},{2 * u + 1},2)")


def rogers_ramanujan(b):
    return Datum(
        A=[[2]],
        B=[b],
        W=[[1]],
        E=[1],
        s=0,
        name=f"Rogers-Ramanujan sum q^(n^2+{b}n)/(q)_n",
    )


def andrews_gordon(k, i):
    """sum q^{N_1^2+...+N_{k-1}^2 + N_i + ... + N_{k-1}} / prod (q)_{n_j}, N_j = n_j + ... + n_{k-1}: modular."""
    N = k - 1
    M = [[1 if c >= r else 0 for c in range(N)] for r in range(N)]
    A = [
        [2 * sum(M[r][a] * M[r][c] for r in range(N)) for c in range(N)]
        for a in range(N)
    ]
    B = [sum(M[r][c] for r in range(i - 1, N)) for c in range(N)]
    W = [[1 if c == r else 0 for c in range(N)] for r in range(N)]
    return Datum(A=A, B=B, W=W, E=[1] * N, s=0, name=f"Andrews-Gordon k={k}, i={i}")


if __name__ == "__main__":
    import sys

    order = int(sys.argv[1]) if len(sys.argv) > 1 else 3
    print("Controls (modular sums: d_m must vanish for m >= 2, d_1 = rational shift):")
    for b in (0, 1):
        run(rogers_ramanujan(b), order)
    run(andrews_gordon(3, 3), order)
    run(andrews_gordon(3, 1), order)
    run(andrews_gordon(4, 2), min(order, 3))
    print("\nThe 8_5 tail:")
    run(phi85(), max(order, 4))
