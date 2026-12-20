"""Asymptotic constants c_n for the doubly-infinite cusps (see RESULTS.md, 'mechanism').
Output: asymptotics.out

At a cusp of Gamma(N0) where every big prime of K = 24 p_1...p_s is of infinity type,
the support of the transformed theta series is y = +-z_j (mod P), y = +-1, +-5 (mod 12),
j = 1..n = 2^(s-1), with z_j/P asymptotically independent and uniform.  For one
class, the least y^2 in units P^2 is X = min_{k adm} (t + k)^2, t uniform, zeta = z mod 12
uniform; c_n = E[min of n independent copies of X].  rho_max(K) -> c_n.
"""
N = 4000
xs = []
for zeta in range(12):
    ks = [k for k in range(-6, 6) if (zeta + k) % 12 in (1, 5, 7, 11)]
    for i in range(N):
        t = (i + 0.5) / N
        xs.append(min((t + k) ** 2 for k in ks))
xs.sort()
n = len(xs)
with open('asymptotics.out', 'w') as out:
    out.write(f"# E[X] = {sum(xs)/n:.6f}  (exactly 1)\n")
    for m in (1, 2, 3, 4, 8, 16):
        E = sum(xs[i] * (((n - i) / n) ** m - ((n - i - 1) / n) ** m) for i in range(n))
        out.write(f"c_{m} = {E:.4f}\n")
print(open('asymptotics.out').read())
