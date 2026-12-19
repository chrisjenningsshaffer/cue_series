"""Deliverable 5: what are the q-series in BCC Thm 1.2(2)-(4)?  (Numerical identification only.)

 S1(q) = sum_{n>=0} q^n/(-q^2;q^2)_{n+1}
 S2(q) = sum_{n>=0} (-1)^n q^{n^2+2n} / ((1+q^{2n+2}) (q;q^2)_{n+1})
 S3(q) = sum_{n>=0} (-1)^n (-q;q^2)_{n+1} q^{n^2+n} / ((-q^2;q^2)_{n+1} (q;q^2)_{n+1})
 S4(q) = sum_{n>=0} (-q;q^2)_n q^{2n} / ((q;q^2)_n (-q^2;q^2)_n)
 We print coefficients, test candidate identities, and the growth of coefficients.
Writes classify_output.txt.
"""
import sys, os, time, math
sys.path.insert(0, os.path.dirname(__file__))
from common import *

t0 = time.time()
N = 600
out = []
P = out.append


def shift(a, s):
    b = [0] * len(a)
    for i in range(len(a) - s):
        b[i + s] = a[i]
    return b


def add(a, b, ca=1, cb=1):
    return [ca * x + cb * y for x, y in zip(a, b)]


def S1(N):
    tot = [0] * (N + 1); term = series_one(N)
    n = 0
    div_by_1_minus(term, 2, +1)   # 1/(-q^2;q^2)_1
    while n <= N:
        for j in range(n, N + 1):
            tot[j] += term[j - n]
        n += 1
        div_by_1_minus(term, 2 * n + 2, +1)
    return tot


def S2(N):
    tot = [0] * (N + 1); n = 0
    base = series_one(N); div_by_1_minus(base, 1, -1)   # 1/(q;q^2)_1
    while n * n + 2 * n <= N:
        t = base[:]
        div_by_1_minus(t, 2 * n + 2, +1)
        e = n * n + 2 * n
        for j in range(e, N + 1):
            tot[j] += (-1) ** n * t[j - e]
        n += 1
        div_by_1_minus(base, 2 * n + 1, -1)
    return tot


def S3(N):
    tot = [0] * (N + 1); n = 0
    t = series_one(N)
    mul_by_1_minus(t, 1, +1); div_by_1_minus(t, 2, +1); div_by_1_minus(t, 1, -1)
    while n * n + n <= N:
        e = n * n + n
        for j in range(e, N + 1):
            tot[j] += (-1) ** n * t[j - e]
        n += 1
        mul_by_1_minus(t, 2 * n + 1, +1); div_by_1_minus(t, 2 * n + 2, +1); div_by_1_minus(t, 2 * n + 1, -1)
    return tot


def S4(N):
    tot = [0] * (N + 1); n = 0
    t = series_one(N)
    while 2 * n <= N:
        e = 2 * n
        for j in range(e, N + 1):
            tot[j] += t[j - e]
        mul_by_1_minus(t, 2 * n + 1, +1); div_by_1_minus(t, 2 * n + 1, -1); div_by_1_minus(t, 2 * n + 2, +1)
        n += 1
    return tot


s1, s2, s3, s4 = S1(N), S2(N), S3(N), S4(N)
for name, s in [("S1", s1), ("S2", s2), ("S3", s3), ("S4", s4)]:
    P(f"{name}: {s[:30]}")
    big = max(abs(x) for x in s[N // 2:])
    P(f"     max |coef| on [N/2,N] = {big}" + (f",  log/sqrt(N) = {math.log(big) / math.sqrt(N):.3f}" if big > 1 else ""))

# candidate: S1 a partial (false) theta?  bounded coefficients would indicate it.
# compare S1 with sum_{n>=0} (-1)^n q^{n(n+1)} etc.
pt = [0] * (N + 1)
n = 0
while n * (n + 1) <= N:
    pt[n * (n + 1)] += (-1) ** n; n += 1
# S1 = q^{-25/24} ( sum_{r>=1} chi_{-24}(r) q^{r^2/24} - q^{1/24} ),  chi_{-24}(r) = (-6/r): +1 for r = 1,5,7,11, -1 for r = 13,17,19,23 mod 24
def chi24(r):
    r %= 24
    return 1 if r in (1, 5, 7, 11) else (-1 if r in (13, 17, 19, 23) else 0)
ft1 = [0] * (N + 1)
r = 5
while (r * r - 25) // 24 <= N:
    if chi24(r):
        ft1[(r * r - 25) // 24] += chi24(r)
    r += 1
P(f"S1 == q^(-25/24) [ sum_(r>=5) chi_(-24)(r) q^(r^2/24) ]  (false theta) up to q^{N}: {s1 == ft1}")
# S3 = -1 + 2 sum_{m>0 odd} (-2/m) q^{(m^2-1)/8}
def chim8(m):
    m %= 8
    return 1 if m in (1, 3) else (-1 if m in (5, 7) else 0)
ft3 = [0] * (N + 1); ft3[0] = -1
m = 1
while (m * m - 1) // 8 <= N:
    ft3[(m * m - 1) // 8] += 2 * chim8(m); m += 2
P(f"S3 == -1 + 2 sum_(m>0 odd) (-2/m) q^((m^2-1)/8)  (false theta) up to q^{N}: {s3 == ft3}")
# phi and psi third order
phi = phi_series(N)
P("")
# full functions
pb2 = pbar2_series(N)
r_odd = eta_quot_series(N, {2: 2, 1: -1, 4: -1})        # (-q;q^2)_oo = (q^2;q^2)^2/((q;q)(q^4;q^4))
f2 = add(pb2, mul(r_odd, shift(s1, 1)), 1, -2)
f2 = add(f2, mul(pb2, shift(s2, 1)), 1, 4)
mq2 = eta_quot_series(N, {4: 1, 2: -1})                  # (-q^2;q^2)_oo
oddq = eta_quot_series(N, {2: 3, 1: -2, 4: -1})          # (-q;q^2)/(q;q^2) = (q^2;q^2)^3/((q;q)^2 (q^4;q^4))
f3 = add(mul(mq2, shift(s1, 1)), mul(oddq, s3), -2, 1)
f4 = mul(mq2, add(series_one(N), shift(s4, 1), 1, 2))
for name, f in [("1.2(2) F^eu_od", f2), ("1.2(3) F^ou_ed", f3), ("1.2(4) F^ed_ou", f4)]:
    P(f"{name}: {f[:24]}")
    for n in (200, 400, 600):
        P(f"     n={n}: log c/sqrt n = {math.log(abs(f[n])) / math.sqrt(n):.4f}")
P(f"(compare pi/sqrt2 = {math.pi / math.sqrt(2):.4f}, pi/sqrt3 = {math.pi / math.sqrt(3):.4f}, pi sqrt(2/3) = {math.pi * math.sqrt(2 / 3):.4f})")
P(f"\nrun time {time.time() - t0:.1f} s")
with open(__file__.replace('.py', '_output.txt'), 'w') as fh:
    fh.write("\n".join(out) + "\n")
print("\n".join(out))
