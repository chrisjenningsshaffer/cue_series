"""Exact coefficients c(n) of F(q) = Pbar(q^2) phi(q), q-series identities, and the leading asymptotic.

Checks:
 (1) first coefficients (vs the task statement);
 (2) G(q) := F(-q) = (1/2) xi f + (1/2) g2  (Watson: 2 phi(-q) - f(q) = (q;q)^2/((-q;q)(q^2;q^2)));
 (3) F(q) = (1/2) Pbar(q^2) f(-q) + (1/2) theta_3(q)/(q;q)_oo;
 (4) Appell-Lerch form phi(q) = (1/(q;q)) sum_n (-1)^n q^{n(3n+1)/2} (1+q^n)/(1+q^{2n});
 (5) c(n) / [ (3+(-1)^n) e^{pi sqrt(n/2)} / (12 n) ]  ->  1  (Theorem A, leading term).
Writes data_output.txt and c_values.txt (c(n), n <= NMAX).
"""
import time, math, sys
sys.path.insert(0, __import__('os').path.dirname(__file__))
from common import *

t0 = time.time()
NMAX = 6000
NID = 1500
out = []
P = out.append

c = c_coeffs(NMAX)
P(f"c(0..19) = {list(c[:20])}")
target = [1, 1, 2, 1, 5, 3, 9, 5, 16, 10, 28, 16, 47, 27, 75, 42, 119, 67, 183, 102]
P(f"(1) matches task statement: {list(c[:20]) == target}")

# (2)
N = NID
xi = eta_quot_series(N, {4: 1, 2: -2})
g2 = eta_quot_series(N, {1: 3, 4: 1, 2: -4})
f = f_series(N)
G = [(-1) ** n * c[n] for n in range(N + 1)]
rhs = mul(xi, f)
ok2 = all(2 * G[n] == rhs[n] + g2[n] for n in range(N + 1))
P(f"(2) 2 F(-q) = xi f + g2 up to q^{N}: {ok2}")

# (3)
fm = [(-1) ** n * f[n] for n in range(N + 1)]
pb2 = pbar2_series(N)
th = [0] * (N + 1)
m = 0
while m * m <= N:
    th[m * m] += 1 if m == 0 else 2
    m += 1
th_over_eta = th[:]
for mm in range(1, N + 1):
    div_by_1_minus(th_over_eta, mm, -1)
r3 = mul(pb2, fm)
ok3 = all(2 * c[n] == r3[n] + th_over_eta[n] for n in range(N + 1))
P(f"(3) 2 F(q) = Pbar(q^2) f(-q) + theta_3(q)/(q;q) up to q^{N}: {ok3}")

# (4) Appell-Lerch form of phi, checked to q^300 with exact rational series arithmetic
N4 = 300
ph = phi_series(N4)
acc = [0] * (N4 + 1)
for n in range(-40, 41):
    e = n * (3 * n + 1) // 2
    if e > N4:
        continue
    # (1+q^n)/(1+q^{2n}) expanded in |q|<1; for n<0 rewrite: (1+q^n)/(1+q^{2n}) = q^{-n}(1+q^{-n})... use
    # (1+x)/(1+x^2) with x=q^n: for n<0 multiply num/den by x^{-2}: (x^{-2}+x^{-1})/(x^{-2}+1)
    s = series_one(N4)
    if n == 0:
        s = [0] * (N4 + 1); s[0] = 1  # (1+1)/(1+1) = 1
        sh = e
    elif n > 0:
        mul_by_1_minus(s, n, +1)
        div_by_1_minus(s, 2 * n, +1)
        sh = e
    else:
        a = -n
        s = [0] * (N4 + 1); s[0] = 1
        mul_by_1_minus(s, a, +1)        # 1 + q^a  (= x^{-1}(1 + x^{-1})... times x)
        div_by_1_minus(s, 2 * a, +1)
        sh = e + a                       # (x^{-2}+x^{-1})/(x^{-2}+1) = q^{a}(1+q^{a})/(1+q^{2a})
    if sh > N4:
        continue
    for j in range(sh, N4 + 1):
        acc[j] += (-1) ** (n % 2) * s[j - sh]
for mm in range(1, N4 + 1):
    div_by_1_minus(acc, mm, -1)
P(f"(4) phi(q) = (1/(q;q)) sum (-1)^n q^(n(3n+1)/2)(1+q^n)/(1+q^(2n)) up to q^{N4}: {acc == ph}")

# (5) leading asymptotic
P("")
P("(5) Theorem A:  c(n) ~ (3+(-1)^n)/(12 n) * exp(pi sqrt(n/2)).   ratio = c(n)/leading")
P(f"{'n':>6} {'log c/sqrt n':>13} {'ratio':>12} {'(ratio-1)*sqrt(n)':>18}")
import mpmath as mp
mp.mp.dps = 30
for n in [10, 11, 50, 51, 100, 101, 200, 201, 400, 401, 800, 801, 1000, 1001, 2000, 2001, 4000, 4001, 6000, 5999]:
    lead = (3 + (-1) ** n) / mp.mpf(12 * n) * mp.e ** (mp.pi * mp.sqrt(mp.mpf(n) / 2))
    r = mp.mpf(c[n]) / lead
    P(f"{n:>6} {float(mp.log(c[n]) / mp.sqrt(n)):>13.6f} {float(r):>12.8f} {float((r - 1) * mp.sqrt(n)):>18.6f}")

with open(__file__.replace('.py', '_output.txt').replace('data_output', 'data_output'), 'w') as fh:
    fh.write("\n".join(out) + f"\n\nrun time {time.time() - t0:.1f} s\n")
with open(__import__('os').path.join(__import__('os').path.dirname(__file__), 'c_values.txt'), 'w') as fh:
    for n, v in enumerate(c):
        fh.write(f"{n} {v}\n")
print("\n".join(out))
print(f"run time {time.time() - t0:.1f} s")
