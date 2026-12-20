"""Corollary 5 (leading asymptotics of the rank differences) and the inequalities, checked against exact data.

c = 3:   N2bar(0,3;n) - N2bar(1,3;n) ~ 2 sqrt3 kappa_n sinh(pi sqrt(n)/3)/sqrt(n),  kappa_n = 1/3 (n != 2 mod 3), 5/6 (n = 2 mod 3)
c >= 5 odd: N2bar(a,c;n) - pbar(n)/c ~ (2/c) tan(pi/c) cos(2 pi a/c) sinh(pi (1-2/c) sqrt n)/sqrt n
"""
import json
from mpmath import mp, mpf, sinh, sqrt, pi, tan, cos, nstr
mp.dps = 50
D = json.load(open("data_mod.json"))
N = len(D["pbar"]) - 1

print("c=3: ratio exact/leading for N2bar(0,3;n)-N2bar(1,3;n)")
for n in (50, 100, 200, 400, 700, 998, 999, 1000):
    r = [int(x) for x in D["3"][n]]
    kap = mpf(5) / 6 if n % 3 == 2 else mpf(1) / 3
    lead = 2 * sqrt(3) * kap * sinh(pi * sqrt(n) / 3) / sqrt(n)
    print(f"  n={n}: diff={r[0]-r[1]}, ratio={nstr((r[0]-r[1])/lead, 10)}")
for c in (5, 7):
    print(f"c={c}: ratio exact/leading for N2bar(a,c;n) - pbar(n)/c")
    for n in (100, 400, 1000):
        r = [int(x) for x in D[str(c)][n]]; pb = int(D["pbar"][n])
        out = []
        for a in range(c):
            lead = 2 / mpf(c) * tan(pi / c) * cos(2 * pi * a / c) * sinh(pi * (1 - mpf(2) / c) * sqrt(n)) / sqrt(n)
            out.append(nstr((r[a] - mpf(pb) / c) / lead, 8))
        print(f"  n={n}: " + ", ".join(out))

# inequalities
def first_good(c, cond):
    last_bad = None
    for n in range(1, N + 1):
        r = [int(x) for x in D[str(c)][n]]
        if not cond(r, n): last_bad = n
    return last_bad
print("c=3: N2bar(0,3;n) > N2bar(1,3;n): last failure n =", first_good(3, lambda r, n: r[0] > r[1]))
print("c=5: N2bar(0,5;n) > N2bar(1,5;n) > N2bar(2,5;n): last failure n =", first_good(5, lambda r, n: r[0] > r[1] > r[2]))
print("c=7: N2bar(0,7;n) > N2bar(1,7;n) > N2bar(2,7;n) > N2bar(3,7;n): last failure n =", first_good(7, lambda r, n: r[0] > r[1] > r[2] > r[3]))
