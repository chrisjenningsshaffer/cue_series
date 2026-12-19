"""Kloosterman structure of the sums in Theorem B.

Claim (K1), gcd(k,6)=1, k odd:   K_k(nu,n) = +-S(A, B; k),  A = -(24n-1)/24,  B = (4(6nu-1)^2+3)/96   (mod k)
Claim (K2), general k = k0*k1 (k0 the {2,3}-part, k1 coprime to 6):
     |K_k(nu,n)| = |S(A1,B1;k1)| * R  with R <= k0, where A1 = -(24n-1)/(24 k0), B1 = beta_nu/k0 (mod k1),
     beta_nu = (4(6nu-1)^2+3)/96 (k odd), ((6nu-1)^2+3)/24 (k = 2 mod 4), 1/24 (4|k, sum K^C).
Hence (Weil)  |K| <= k0 * tau(k1) gcd(24n-1, k1)^{1/2} k1^{1/2}  <=  k0^{1/2} tau(k) gcd(24n-1,k)^{1/2} k^{1/2}.
Writes kloosterman_check_output.txt.
"""
import sys, os, time, math, cmath
sys.path.insert(0, os.path.dirname(__file__))
from exact_formula import K_A, K_C


def S(a, b, k):
    if k == 1:
        return 1.0
    return sum(cmath.exp(2j * math.pi * ((a * h + b * pow(h, -1, k)) % k) / k) for h in range(1, k) if math.gcd(h, k) == 1)


def split6(k):
    k0 = 1
    while k % 2 == 0:
        k //= 2; k0 *= 2
    while k % 3 == 0:
        k //= 3; k0 *= 3
    return k0, k


def tau(k):
    return sum(1 for d in range(1, k + 1) if k % d == 0)


t0 = time.time()
out = []
P = out.append
# (K1)
bad = 0; tested = 0
for k in [k for k in range(5, 160) if math.gcd(k, 6) == 1]:
    for n in [1, 2, 3, 10, 37, 100]:
        K = K_A(k, n)
        A = (-(24 * n - 1) * pow(24, -1, k)) % k
        for nu in range(k):
            B = ((4 * (6 * nu - 1) ** 2 + 3) * pow(96, -1, k)) % k
            s = S(A, B, k)
            tested += 1
            if not (abs(K[nu] - s) < 1e-8 or abs(K[nu] + s) < 1e-8):
                bad += 1
P(f"(K1) gcd(k,6)=1, 5<=k<160, n in {{1,2,3,10,37,100}}, all nu: {tested} sums, failures of K = +-S(A,B;k): {bad}")

# (K2)
P("")
P("(K2) general k: R = |K|/|S(A1,B1;k1)| (when S != 0); max R/k0 and max |K|/(k0^{1/2} tau(k) gcd^{1/2} k^{1/2})")
worstR = 0; worstB = 0; viol = 0; cnt = 0
rows = []
for k in range(2, 121):
    k0, k1 = split6(k)
    if k0 == 1:
        continue
    for n in [1, 2, 5, 13, 50]:
        g = math.gcd(24 * n - 1, k)
        A1 = (-(24 * n - 1) * pow(24 * k0, -1, k1)) % k1 if k1 > 1 else 0
        if k % 4 == 0:
            items = [(None, K_C(k, n), pow(24 * k0, -1, k1) % k1 if k1 > 1 else 0)]
        else:
            K = K_A(k, n)
            items = []
            for nu in range(k):
                if k % 2:
                    B1 = ((4 * (6 * nu - 1) ** 2 + 3) * pow(96 * k0, -1, k1)) % k1 if k1 > 1 else 0
                else:
                    B1 = (((6 * nu - 1) ** 2 + 3) * pow(24 * k0, -1, k1)) % k1 if k1 > 1 else 0
                items.append((nu, K[nu], B1))
        for nu, kv, B1 in items:
            s = S(A1, B1, k1)
            cnt += 1
            bound = math.sqrt(k0 * k) * tau(k) * math.sqrt(g)
            worstB = max(worstB, abs(kv) / bound)
            if abs(s) > 1e-9:
                R = abs(kv) / abs(s)
                worstR = max(worstR, R / k0)
            elif abs(kv) > 1e-8:
                viol += 1
    rows.append(k)
P(f"   {cnt} sums (k <= 120 with k0 > 1): max R/k0 = {worstR:.4f};  max |K|/bound = {worstB:.4f};  "
  f"cases S=0 but K!=0: {viol}")

# growth table
P("")
P("max_{nu} |K_k(nu,n)| / k^{1/2}  (n = 7) for selected k (shows square-root cancellation):")
line = []
for k in [97, 101, 125, 127, 169, 211, 243, 250, 256, 289, 302, 331, 384, 401, 486, 500]:
    if k % 4 == 0:
        m = abs(K_C(k, 7))
    else:
        m = max(abs(v) for v in K_A(k, 7).values())
    line.append(f"k={k}:{m / math.sqrt(k):.2f}")
P("   " + ", ".join(line))
P(f"\nrun time {time.time() - t0:.1f} s")
with open(__file__.replace('.py', '_output.txt'), 'w') as fh:
    fh.write("\n".join(out) + "\n")
print("\n".join(out))
