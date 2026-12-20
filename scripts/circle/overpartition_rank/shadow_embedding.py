"""Lemma 3.2 of GAPS.md: the shadow map xi_{1/2} : V -> span{theta_h} is injective, so rho_V embeds in rho_{L(4c^2)}.

theta_h(tau) = sum_{r = h mod 8c^2} r q^{r^2/(16 c^2)},  h in Z/8c^2  (Andersen-Anderson's theta_{N,h}, N = 4c^2);
theta_{-h} = -theta_h and theta_0 = theta_{4c^2} = 0, so {theta_h : 1 <= h < 4c^2} is a basis of the span.

Shadow formulas (GAPS Lemma 3.2(a)); r runs over the support, each up to a nonzero constant per slot:
   E_(x,y):  r = 4x (mod 4c),      coefficient e(r(2y-c)/(8c^2))
   O_(x,y):  r = 2x+c (mod 2c),    coefficient e(r y/(2c^2))
   O'_(x,y): as O_(x,y), times e(r^2/(16c^2)).
(A) checks the formulas numerically: xi_{1/2} f_s / (theta combination) is constant (central differences, 30 digits).
(B) computes the rank of the dim V x (4c^2-1) shadow matrix exactly modulo a prime p = 1 (mod 16c^2), with
    zeta_{16c^2} -> an element of order 16c^2 in F_p.  rank_Fp <= rank over Q(zeta), so rank = dim V proves injectivity
    for that c.  (The general-c proof is in GAPS Lemma 3.2(b).)
Writes shadow_embedding_output.md.
"""
import time
from fractions import Fraction as Fr
from math import gcd
import flint
import mpmath as mpm
from mpmath import mp, mpf, mpc, sqrt, pi
import zw
import rho_V

t0 = time.time()
out = ["# shadow_embedding.py output\n"]


def shadow_exponents(s, c):
    """dict r mod 8c^2 -> exponent E with coefficient e(E/(16c^2)) (support of the shadow of slot s)."""
    f, x, y = s
    N8, N16 = 8 * c * c, 16 * c * c
    row = {}
    for r in range(N8):
        if f == 'E':
            if (r - 4 * x) % (4 * c) == 0:
                row[r] = (2 * r * (2 * y - c)) % N16
        else:
            if (r - 2 * x - c) % (2 * c) == 0:
                E = (8 * r * y) % N16
                if f == 'Op':
                    E = (E + r * r) % N16
                row[r] = E
    return row


# ---------- (A) numerical check of the shadow formulas ----------
mp.dps = zw.mp.dps = 30
rho_V.ONORM[0] = 1 / sqrt(2)


def xi(f, tau, h=mpf('1e-12')):
    fx = (f(tau + h) - f(tau - h)) / (2 * h)
    fy = (f(tau + 1j * h) - f(tau - 1j * h)) / (2 * h)
    return 2j * sqrt(mpm.im(tau)) * mpm.conj((fx + 1j * fy) / 2)


def theta_comb(row, tau, c):
    N8, N16 = 8 * c * c, 16 * c * c
    tot = mpc(0)
    rmax = int(sqrt(60 * N16 / (2 * pi * mpm.im(tau)))) + 2
    for r in range(-rmax, rmax + 1):
        if r % N8 in row:
            tot += r * mpm.expjpi(mpf(2 * row[r % N8]) / N16) * mpm.expjpi(2 * r * r * tau / N16)
    return tot


out.append("## (A) shadow formulas: xi f_s / theta-combination at two points\n")
out.append("| c | slot | ratio at tau1 | relative deviation at tau2 |")
out.append("|---|---|---|---|")
worstA = mpf(0)
for c in (3, 5):
    S = rho_V.slots(c)
    test = [S[0], S[len(S) // 3 - 1], S[len(S) // 3], S[len(S) // 3 + 1], S[2 * len(S) // 3], S[-1]]
    for s in test:
        f = lambda t, s=s: rho_V.fval(s, t, c)
        row = shadow_exponents(s, c)
        t1, t2 = mpc('0.13', '0.91'), mpc('-0.31', '1.07')
        r1 = xi(f, t1) / theta_comb(row, t1, c)
        r2 = xi(f, t2) / theta_comb(row, t2, c)
        dev = abs(r2 / r1 - 1); worstA = max(worstA, dev)
        out.append(f"| {c} | {s} | {mpm.nstr(r1, 6)} | {mpm.nstr(dev, 3)} |")
out.append(f"\nmax deviation {mpm.nstr(worstA, 3)} (finite differences with step 1e-12 at 30 digits)\n")

# ---------- (B) exact rank modulo p ----------
out.append("## (B) rank of the shadow matrix modulo p\n")
out.append("| c | dim V | columns | p | rank | injective |")
out.append("|---|---|---|---|---|---|")
allok = True
for c in range(3, 26, 2):
    N8, N16 = 8 * c * c, 16 * c * c
    S = rho_V.slots(c)
    p = N16 + 1
    while not flint.fmpz(p).is_prime():
        p += N16
    pf = [2] + [int(q) for q, _ in flint.fmpz(c).factor()]
    g = 2
    while True:
        w = pow(g, (p - 1) // N16, p)
        if all(pow(w, N16 // q, p) != 1 for q in pf):
            break
        g += 1
    cols = list(range(1, 4 * c * c))
    M = flint.nmod_mat(len(S), len(cols), p)
    for i, s in enumerate(S):
        row = shadow_exponents(s, c)
        for jj, hh in enumerate(cols):
            v = 0
            if hh in row:
                v += pow(w, row[hh], p)
            if (-hh) % N8 in row:
                v -= pow(w, row[(-hh) % N8], p)
            M[i, jj] = v % p
    rk = M.rank()
    ok = rk == len(S); allok &= ok
    out.append(f"| {c} | {len(S)} | {len(cols)} | {p} | {rk} | {ok} |")
out.append(f"\nall injective: {allok}\n")
out.append(f"Run time: {time.time() - t0:.0f} s\n")
open("shadow_embedding_output.md", "w").write("\n".join(out))
print("\n".join(out))
