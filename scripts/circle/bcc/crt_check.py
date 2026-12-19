"""Checks for the CRT factorisation lemma (GAPS.md §3).

 (R) Rademacher's formula for omega_{H,K} holds for arbitrary integer lifts H > 0 (H odd if K even) and arbitrary
     integer H' with H H' = -1 (mod K):
       K odd:  omega_{H,K} = (-H/K) exp(-pi i [ (K-1)/4 + (K^2-1)(2H - H' + H^2 H')/(12K) ])
       H odd:  omega_{H,K} = (-K/H) exp(-pi i [ (2-HK-H)/4 + (K^2-1)(2H - H' + H^2 H')/(12K) ])
 (F) CRT factorisation.  k = k0 k1, k0 = {2,3}-part, k1 > 1.  For every multiplier M below,
       M(h,k) * conj e( (inv(24 k0) h + beta_M h') / k1 )   depends only on h mod k0,
     where inverses are mod k1, h' = -inv(h) mod k1, and the predicted twist is
       beta_M = inv(24 k0) * ( sum_{eta(delta t)^r in M} r g_delta^2 inv(delta)  -  eps_M )  +  [3 inv(8 k0) if C^odd in M],
       g_delta = gcd(delta,k), eps_M = 1 if omega_{h,k} (from f) is a factor of M, else 0.
     Multipliers: k odd: C_xi*omega, C_g2, C_xi*C_odd;  k even: C_xi*omega, C_xi*C_f, C_g2, and D = C_xi C_f + C_g2 (4|k).
 (B) the resulting bound  |sum_h^* M e((B h' - n h)/k)| <= 2 k0^{1/2} tau(k) gcd(24n-1,k)^{1/2} k^{1/2}, all twists B.
Writes crt_check_output.txt.
"""
import sys, os, time, math, cmath, random
sys.path.insert(0, os.path.dirname(__file__))
from sympy import jacobi_symbol
from common import C_xi, C_g2, C_f_even, omega_c, hp_any, dedekind_fast, R_XI, R_G2

t0 = time.time()
out = []
P = out.append
random.seed(1)


def e(x):
    return cmath.exp(2j * math.pi * x)


def C_odd(h, k):
    """explicit odd-k constant (GAPS §1)."""
    inv8h = pow(8 * h, -1, k) if k > 1 else 0
    return 2 * (-1) ** ((k - 1) // 2) * omega_c(h, k) * e(-3 * inv8h / k)


# ---------------- (R)
mx = 0; cnt = 0
for K in range(1, 61):
    for H0 in range(K):
        if math.gcd(H0, K) != 1:
            continue
        for _ in range(4):
            H = H0 + K * random.randint(1, 40)
            if K % 2 == 0 and H % 2 == 0:
                continue
            if K % 2 == 1 and random.random() < 0.5 and H % 2 == 1:
                pass
            Hp = ((-pow(H, -1, K)) % K if K > 1 else 0) + K * random.randint(-30, 30)
            s = dedekind_fast(H, K)
            true = cmath.exp(1j * math.pi * float(s))
            X = 2 * H - Hp + H * H * Hp
            from fractions import Fraction
            if K % 2 == 1:
                sym = jacobi_symbol(-H % K, K) if K > 1 else 1
                ex = Fraction(K - 1, 4) + Fraction((K * K - 1) * X, 12 * K)
            else:
                sym = jacobi_symbol(-K % H, H)
                ex = Fraction(2 - H * K - H, 4) + Fraction((K * K - 1) * X, 12 * K)
            ex = ex % 2
            val = sym * cmath.exp(-1j * math.pi * float(ex))
            mx = max(mx, abs(val - true)); cnt += 1
P(f"(R) Rademacher's formula with random integer lifts H, H' (K <= 60): {cnt} tests, max error {mx:.1e}")


# ---------------- (F)
def split6(k):
    k0 = 1
    while k % 2 == 0:
        k //= 2; k0 *= 2
    while k % 3 == 0:
        k //= 3; k0 *= 3
    return k0, k


def beta(k, k0, k1, rs, eps, codd):
    i24 = pow(24 * k0, -1, k1)
    tot = 0
    for d, r in rs.items():
        g = math.gcd(d, k)
        tot += r * g * g * pow(d, -1, k1)
    b = i24 * (tot - eps)
    if codd:
        b += 3 * pow(8 * k0, -1, k1)
    return b % k1


def mults(k):
    hs = [h for h in range(k) if math.gcd(h, k) == 1]
    k0, k1 = split6(k)
    res = {}
    bx = beta(k, k0, k1, R_XI, 1, False)
    res['C_xi*omega'] = (bx, {h: C_xi(h, k)[0] * omega_c(h, k) for h in hs})
    res['C_g2'] = (beta(k, k0, k1, R_G2, 0, False), {h: C_g2(h, k)[0] for h in hs})
    if k % 2:
        res['C_xi*C_odd'] = (beta(k, k0, k1, R_XI, 1, True), {h: C_xi(h, k)[0] * C_odd(h, k) for h in hs})
    else:
        res['C_xi*C_f'] = (bx, {h: C_xi(h, k)[0] * C_f_even(h, k) for h in hs})
        if k % 4 == 0:
            assert res['C_g2'][0] == bx
            res['D'] = (bx, {h: C_xi(h, k)[0] * C_f_even(h, k) + C_g2(h, k)[0] for h in hs})
    return res


pairs = 0; worst = 0; worst_case = None; beq = 0
for k in range(6, 241):
    k0, k1 = split6(k)
    if k0 == 1 or k1 == 1:
        continue
    i24 = pow(24 * k0, -1, k1)
    for name, (b, M) in mults(k).items():
        cls = {}
        for h, m in M.items():
            hp1 = (-pow(h, -1, k1)) % k1
            R = m * e(((i24 * h + b * hp1) % k1) / k1).conjugate()
            cls.setdefault(h % k0, []).append(R)
        dev = max(max(abs(x - v[0]) for x in v) for v in cls.values())
        pairs += 1
        if dev > worst:
            worst, worst_case = dev, (k, name)
P(f"(F) CRT factorisation with the predicted beta_M: {pairs} (k, multiplier) pairs, 6 <= k <= 240, k0>1, k1>1; "
  f"max deviation from constancy on classes mod k0 = {worst:.1e} (at {worst_case})")
# also k with k0 = 1 (odd, coprime to 6): beta_M equals GAPS Lemma B
ok = True
for k in [5, 7, 11, 13, 25, 35, 49]:
    k0, k1 = 1, k
    for name, (b, M) in mults(k).items():
        i24 = pow(24, -1, k)
        vals = [m * e(((i24 * h + b * ((-pow(h, -1, k)) % k)) % k) / k).conjugate() for h, m in M.items()]
        ok &= max(abs(v - vals[0]) for v in vals) < 1e-9
P(f"    k0 = 1 (gcd(k,6)=1): beta_M reproduces Lemma B (-7, 5, 29 times inv96): {ok}")


# ---------------- (B)
def tau(k):
    return sum(1 for d in range(1, k + 1) if k % d == 0)


wr = 0; wc = None; cnt = 0
for k in range(2, 101):
    k0, k1 = split6(k)
    if k0 == 1:
        continue
    T = [e(j / k) for j in range(k)]
    for name, (b, M) in mults(k).items():
        rows = [(h, hp_any(h, k), m) for h, m in M.items()]
        for n in (1, 2, 7):
            bound = 2 * math.sqrt(k0) * tau(k) * math.sqrt(math.gcd(24 * n - 1, k) * k)
            for B in range(k):
                s = sum(m * T[(B * hp - n * h) % k] for h, hp, m in rows)
                cnt += 1
                r = abs(s) / bound
                if r > wr:
                    wr, wc = r, (k, name, n, B)
P(f"(B) {cnt} twisted sums (k <= 100, k0 > 1, all twists B, n in {{1,2,7}}): max |sum| / (2 k0^(1/2) tau gcd^(1/2) k^(1/2)) = {wr:.4f} at {wc}")
P(f"\nrun time {time.time() - t0:.1f} s")
with open(__file__.replace('.py', '_output.txt'), 'w') as fh:
    fh.write("\n".join(out) + "\n")
print("\n".join(out))
