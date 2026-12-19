"""Find and verify the exact identities expressing sptbar, sptbar1, sptbar2, M2spt
through class numbers and divisor-sum convolutions of pbar / pdo.

Run:  .venv/bin/python identities.py [N]
"""
import sys
from fractions import Fraction
from series import *
import sympy

N = int(sys.argv[1]) if len(sys.argv) > 1 else 400

P = pbar(N)
fam = spt_family(N)
alpha = overpartition_rank_diff(N)
PE2 = mul(P, E2(N, 1), N)
PE22 = mul(P, E2(N, 2), N)
PE24 = mul(P, E2(N, 4), N)

basis = dict(alpha=alpha, pbar=P, PE2=PE2, PE2_2=PE22, PE2_4=PE24)
names = list(basis)

def fit(target, rows=range(0, 40)):
    A = sympy.Matrix([[basis[k][n] for k in names] for n in rows])
    b = sympy.Matrix([target[n] for n in rows])
    sol, params = A.gauss_jordan_solve(b)
    sol = sol.subs({p: 0 for p in params})
    return dict(zip(names, sol))

for key in ["sptbar", "sptbar1", "sptbar2"]:
    c = fit(fam[key])
    ok = all(sum(Fraction(str(c[k])) * basis[k][n] for k in names) == fam[key][n]
             for n in range(N + 1))
    print(key, {k: str(v) for k, v in c.items() if v != 0}, "verified to n=%d:" % N, ok)

# M2spt (ABL (1.16),(1.17),(5.5)):  (-1)^n M2spt(n) = H(8n-1) - coefficient of q^{8n-1} in
#   (1/24) eta(8t)/eta(16t)^2 (E2(16t)-E2(8t)).
# eta(8t)/eta(16t)^2 = q^{-1} sum_n (-1)^n pdo(n) q^{8n};  in terms of Q = q^8:
#   sum_n (-1)^n pdo(n) Q^n * (E2(Q^2) - E2(Q)) / 24
D = pdo(N)
Dm = [(-1) ** n * D[n] for n in range(N + 1)]
corr = mul(Dm, [x - y for x, y in zip(E2(N, 2), E2(N, 1))], N)
okM = all(Fraction((-1) ** n * fam["M2spt"][n]) == hurwitz(8 * n - 1) - Fraction(corr[n], 24)
          for n in range(1, N + 1))
print("M2spt: (-1)^n M2spt(n) = H(8n-1) - (1/24)[pdo(-q)(E2(q^2)-E2(q))]_n  verified to n=%d:" % N, okM)

# alpha(n) via class numbers (Bringmann-Lovejoy Thm 1.1(i)): fbar(-q) = -16 H(q) - Theta^3/3
r3 = [0] * (N + 1)
import math
for x in range(-int(N ** 0.5) - 1, int(N ** 0.5) + 2):
    for y in range(-int(N ** 0.5) - 1, int(N ** 0.5) + 2):
        s = x * x + y * y
        if s > N:
            continue
        zmax = int(math.isqrt(N - s))
        for z in range(-zmax, zmax + 1):
            r3[s + z * z] += 1
okA = all(Fraction((-1) ** n * alpha[n]) == -16 * hurwitz(n) - Fraction(r3[n], 3) for n in range(N + 1))
print("alpha: (-1)^n alpha(n) = -16 H(n) - r3(n)/3  verified to n=%d:" % N, okA)

# ---- the closed forms stated in RESULTS.md, Theorem 1 ----
sig = [0] + [sigma(k) for k in range(1, N + 1)]
def conv2(a, n):  # sum_{k>=1} sigma(k) a(n-2k)
    return sum(sig[k] * a[n - 2 * k] for k in range(1, n // 2 + 1))
eps = [(-1) ** n * (2 * hurwitz(n) + Fraction(r3[n], 24)) for n in range(N + 1)]
t1 = all(fam["sptbar1"][n] == eps[n] + (Fraction(n, 2) + Fraction(1, 8)) * P[n] - 3 * conv2(P, n) for n in range(1, N + 1))
t2 = all(fam["sptbar2"][n] == eps[n] + Fraction(P[n], 8) for n in range(1, N + 1))
t0 = all(fam["sptbar"][n] == 2 * eps[n] + (Fraction(n, 2) + Fraction(1, 4)) * P[n] - 3 * conv2(P, n) for n in range(1, N + 1))
alpha_o = all(8 * fam["sptbar2"][n] == P[n] - alpha[n] for n in range(1, N + 1))
tM = all(fam["M2spt"][n] == (-1) ** n * hurwitz(8 * n - 1) + n * D[n] - 3 * conv2(D, n) for n in range(1, N + 1))
print("Thm 1 closed forms to n=%d: sptbar1 %s, sptbar2 %s, sptbar %s, 8 sptbar2 = pbar - alpha %s, M2spt %s" % (N, t1, t2, t0, alpha_o, tM))

# ---- Lemma 1 and Lemma 2 (Lambert-series identities; BLO IMRN 2010 (4.2) and Sec. 5), times 24/48 to stay integral ----
def lam_series(e_of_n, d, sign_den, power):
    """sum_{n>=1} (-1)^n q^{e(n)} / (1 - sign_den q^{d n})^power"""
    s = [0] * (N + 1); n = 1
    while e_of_n(n) <= N:
        t = [0] * (N + 1); t[e_of_n(n)] = (-1) ** n
        for _ in range(power):
            for i in range(d * n, N + 1):
                t[i] += sign_den * t[i - d * n]
        s = [a + b for a, b in zip(s, t)]; n += 1
    return s
U = lam_series(lambda n: n * n + n, 1, 1, 2)          # sum (-1)^n q^{n^2+n}/(1-q^n)^2
U2 = lam_series(lambda n: n * n + 2 * n, 2, 1, 2)     # sum (-1)^n q^{n^2+2n}/(1-q^{2n})^2
Vp = lam_series(lambda n: n * n + n, 1, -1, 2)        # n>=1 part of V; V = 1/4 + 2 Vp
A2 = [0] * (N + 1)
for k in range(1, N // 2 + 1): A2[2 * k] = sigma(k)  # sum n q^{2n}/(1-q^{2n})
L1 = all(8 * U[n] + 8 * Vp[n] + 16 * A2[n] == 0 for n in range(1, N + 1))
L2 = all(8 * U2[n] + 4 * Vp[n] + 4 * A2[n] == 0 for n in range(1, N + 1))
print("Lemma 1: 2U + V = 1/4 - 4 sum nq^{2n}/(1-q^{2n}) to n=%d: %s;  Lemma 2: 2U_2 + V/2 = 1/8 - sum nq^{2n}/(1-q^{2n}): %s" % (N, L1, L2))
# generating functions of sptbar, sptbar2 as moment differences (1402.5098)
A1 = [0] + [sigma(k) for k in range(1, N + 1)]
g0 = mul(P, [a + 2 * u for a, u in zip(A1, U)], N)
g2 = mul(P, [a + 2 * u for a, u in zip(A2, U2)], N)
print("GF: sptbar = Pbar(A(q)+2U), sptbar2 = Pbar(A(q^2)+2U_2):", g0[1:] == fam["sptbar"][1:], g2[1:] == fam["sptbar2"][1:])
