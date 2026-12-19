"""Theorem B (exact formula) for c(n): implementation and numerical verification.

 g(n) := (-1)^n c(n) = sum_{k odd} T^A_k(n) + sum_{k = 2 mod 4} T^B_k(n) + sum_{4|k} T^C_k(n),   n' = n - 1/24,

 T^{A/B}_k(n) = 2 pi b /(k^2 sqrt(6 n')) sum_{nu mod k} K_k(nu,n) * I_{b,k,nu}(n'),   b = 1/16 (A), 1/4 (B)
 I_{b,k,nu}(x) = int_{-1}^{1} sqrt(1-w^2) I_1( (2pi/k) sqrt(2 b x (1-w^2)) ) / cosh( pi i (nu-1/6)/k - pi sqrt(b/3) w / k ) dw
 K_k(nu,n) = (-1)^nu sum_{h mod k}^* C_xi(h,k) omega_{h,k} e( h'(nu - 3 nu^2)/(2k) - n h/k ),     hh' = -1 (mod k)
 T^C_k(n) = pi /(k sqrt(24n-1)) * K^C_k(n) * I_1( pi sqrt(24n-1)/(6k) )
 K^C_k(n) = sum_h D_{h,k} e(-nh/k),  D_{h,k} = C_xi(h,k) C_f(h,k) + C_g2(h,k)

 Terms with k <= KHI are computed with mpmath (dps 40), the rest in double precision.
Usage: python exact_formula.py  -> exact_formula_output.txt
"""
import sys, os, time, math, cmath
sys.path.insert(0, os.path.dirname(__file__))
import mpmath as mp
from common import *

KHI = 6
mp.mp.dps = 60


def gauss_legendre(m):
    xs, ws = [], []
    for i in range(1, m + 1):
        x = math.cos(math.pi * (i - 0.25) / (m + 0.5))
        for _ in range(100):
            p0, p1 = 1.0, x
            for j in range(2, m + 1):
                p0, p1 = p1, ((2 * j - 1) * x * p1 - (j - 1) * p0) / j
            dp = m * (x * p1 - p0) / (x * x - 1)
            dx = p1 / dp
            x -= dx
            if abs(dx) < 1e-16:
                break
        xs.append(x); ws.append(2 / ((1 - x * x) * dp * dp))
    return xs, ws


GLX, GLW = gauss_legendre(96)


def besselI1(x):
    if x < 30:
        t = x / 2; s = 0.0; term = t; m = 0
        while True:
            s += term
            m += 1
            term *= t * t / (m * (m + 1))
            if term < 1e-18 * s:
                return s
    # asymptotic
    mu = 4.0
    s = 1.0; term = 1.0
    for j in range(1, 30):
        term *= -(mu - (2 * j - 1) ** 2) / (j * 8 * x)
        if abs(term) < 1e-17:
            break
        s += term
    return math.exp(x) / math.sqrt(2 * math.pi * x) * s


_cache = {}


def omega_m(h, k):
    s = dedekind_fast(h, k)
    return mp.expjpi(mp.mpf(s.numerator) / s.denominator)


def eta_lead_m(delta, h, k):
    g = math.gcd(delta, k)
    H, K = delta * h // g, k // g
    return mp.expjpi(mp.mpf(H) / (12 * K)) / omega_m(H, K) / mp.sqrt(mp.mpf(delta) / g)


def lead_m(r, h, k):
    c = mp.mpc(1)
    for d, m in r.items():
        c *= eta_lead_m(d, h, k) ** m
    return c


def cusp_data_hi(k):
    """high-precision per-h constants (mpmath)."""
    key = ('hi', k)
    if key in _cache:
        return _cache[key]
    hs = [h for h in range(k) if math.gcd(h, k) == 1] if k > 1 else [0]
    rows = []
    for h in hs:
        hp = hp_any(h, k)
        cx = lead_m(R_XI, h, k)
        if k % 4 == 0:
            cf = (-1) ** (k // 2 + 1) * mp.expjpi(mp.mpf(hp) / 2 - mp.mpf(3 * hp * k) / 4) * omega_m(h, k)
            cg = lead_m(R_G2, h, k) * mp.expjpi(mp.mpf(h) / (12 * k))
            rows.append((h, hp, cx * cf + cg))
        else:
            rows.append((h, hp, cx * omega_m(h, k)))
    _cache[key] = rows
    return rows


def cusp_data(k, hi=False):
    """per-h constants for denominator k."""
    if hi:
        return cusp_data_hi(k)
    if k in _cache:
        return _cache[k]
    hs = [h for h in range(k) if math.gcd(h, k) == 1] if k > 1 else [0]
    rows = []
    for h in hs:
        hp = hp_any(h, k)
        cx, b = C_xi(h, k)
        if k % 4 == 0:
            D = cx * C_f_even(h, k, hp) + C_g2(h, k)[0]
            rows.append((h, hp, D))
        else:
            rows.append((h, hp, cx * omega_c(h, k)))
    _cache[k] = rows
    return rows


def K_A(k, n, hi=False):
    """dict nu -> K_k(nu, n) for k not divisible by 4."""
    rows = cusp_data(k, hi)
    ms = {}
    for nu in range(k):
        ms[nu] = ((nu - 3 * nu * nu) // 2) % k
    need = set(ms.values())
    A = {}
    for m in need:
        if hi:
            A[m] = sum(c * mp.expjpi(2 * mp.mpf((hp * m - n * h) % k) / k) for (h, hp, c) in rows)
        else:
            A[m] = sum(c * cmath.exp(2j * math.pi * ((hp * m - n * h) % k) / k) for (h, hp, c) in rows)
    return {nu: (-1) ** nu * A[ms[nu]] for nu in range(k)}


def K_C(k, n, hi=False):
    if hi:
        return sum(c * mp.expjpi(-2 * mp.mpf((n * h) % k) / k) for (h, hp, c) in cusp_data(k, True))
    return sum(c * cmath.exp(-2j * math.pi * ((n * h) % k) / k) for (h, hp, c) in cusp_data(k))


def T_k(k, n, hi=False):
    if k % 4 == 0:
        KC = K_C(k, n, hi)
        x = math.pi * math.sqrt(24 * n - 1) / (6 * k)
        if hi:
            xm = mp.pi * mp.sqrt(24 * n - 1) / (6 * k)
            return KC * mp.pi / (k * mp.sqrt(24 * n - 1)) * mp.besseli(1, xm)
        return KC * math.pi / (k * math.sqrt(24 * n - 1)) * besselI1(x)
    b = 1 / 16 if k % 2 else 1 / 4
    K = K_A(k, n, hi)
    npr = n - 1 / 24
    if hi:
        bm = mp.mpf(1) / 16 if k % 2 else mp.mpf(1) / 4
        nm = mp.mpf(n) - mp.mpf(1) / 24
        tot = 0
        for nu in range(k):
            if abs(K[nu]) < 1e-9:
                continue
            f = lambda th: mp.cos(th) ** 2 * mp.besseli(1, 2 * mp.pi / k * mp.sqrt(2 * bm * nm) * mp.cos(th)) / \
                mp.cosh(1j * mp.pi * (nu - mp.mpf(1) / 6) / k - mp.pi * mp.sqrt(bm / 3) * mp.sin(th) / k)
            tot += K[nu] * mp.quad(f, [-mp.pi / 2, 0, mp.pi / 2])
        return 2 * mp.pi * bm / (k * k * mp.sqrt(6 * nm)) * tot
    # double precision: w = sin(theta)
    A = 2 * math.pi / k * math.sqrt(2 * b * npr)
    nodes = []
    for x, wgt in zip(GLX, GLW):
        th = x * math.pi / 2
        c = math.cos(th)
        nodes.append((math.sin(th), wgt * math.pi / 2 * c * c * besselI1(A * c)))
    sb = math.sqrt(b / 3)
    tot = 0
    for nu in range(k):
        Kn = K[nu]
        if abs(Kn) < 1e-9:
            continue
        a = 1j * math.pi * (nu - 1 / 6) / k
        tot += Kn * sum(wt / cmath.cosh(a - math.pi * sb * s / k) for s, wt in nodes)
    return 2 * math.pi * b / (k * k * math.sqrt(6 * npr)) * tot


def c_formula(n, K, return_parts=False):
    tot = mp.mpc(0)
    parts = {}
    for k in range(1, K + 1):
        t = T_k(k, n, hi=(k <= KHI))
        tot += t
        if return_parts:
            parts[k] = t
    val = (-1) ** n * tot
    return (val, parts) if return_parts else val


if __name__ == "__main__":
    t0 = time.time()
    out = []
    P = out.append
    c = c_coeffs(2100)
    # (0) sanity: leading constants of xi and g2 against direct evaluation at a cusp
    P("Theorem B partial sums  S_K(n) = (-1)^n sum_{k<=K} T_k(n)  vs exact c(n).")
    P("")
    # (1) error table, all n <= NALL with K = KA
    NALL, KA = int(os.environ.get("NALL", 300)), int(os.environ.get("KA", 60))
    errs = []
    for n in range(1, NALL + 1):
        v = c_formula(n, KA)
        e = v - c[n]
        errs.append((n, float(e.real), float(e.imag)))
    mx = max(abs(e[1]) for e in errs)
    mean = sum(abs(e[1]) for e in errs) / len(errs)
    P(f"(1) K = {KA}, all 1 <= n <= {NALL}: max |Re S - c| = {mx:.4f}, mean = {mean:.4f}, "
      f"max |Im S| = {max(abs(e[2]) for e in errs):.2e}; all round correctly: {all(abs(e[1]) < 0.5 for e in errs)}")
    P("   worst ten: " + ", ".join(f"n={n}:{r:+.3f}" for n, r, _ in sorted(errs, key=lambda t: -abs(t[1]))[:10]))
    P("   first values: " + ", ".join(f"{n}:{r:+.4f}" for n, r, _ in errs[:12]))
    P(f"   [time so far {time.time() - t0:.0f} s]")
    # (2) convergence in K at selected n (set NOCONV=1 to skip this part)
    P("")
    P("(2) S_K(n) - c(n) for growing K")
    Ks = [1, 2, 3, 4, 6, 10, 20, 40, 80, 160, 320]
    P(f"{'n':>6} {'c(n)':>26} " + " ".join(f"{'K=' + str(K):>11}" for K in Ks))
    for n in ([] if os.environ.get("NOCONV") else [5, 50, 51, 200, 201, 500, 501, 1000, 1001, 2000, 2001]):
        tot = mp.mpc(0)
        row = []
        k = 1
        for K in Ks:
            while k <= K:
                tot += T_k(k, n, hi=(k <= KHI))
                k += 1
            row.append(float(((-1) ** n * tot - c[n]).real))
        P(f"{n:>6} {c[n]:>26} " + " ".join(f"{r:>11.3e}" for r in row))
        P(f"       [time so far {time.time() - t0:.0f} s]")
    P(f"\nrun time {time.time() - t0:.1f} s")
    with open(__file__.replace('.py', '_output.txt'), 'w') as fh:
        fh.write("\n".join(out) + "\n")
    print("\n".join(out))
