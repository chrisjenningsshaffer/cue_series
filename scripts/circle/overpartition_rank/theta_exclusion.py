"""Finite check behind Lemma 3.6 of GAPS.md (no theta-series correction in the exact formula).

If D is a holomorphic weight-1/2 form for rho_V of level L = 2^a c^2 (theta splitting), Serre-Stark (Theorem A)
applied to D_s(L tau) in M_{1/2}(Gamma_1(L^2), nu_theta) shows that every exponent of a component D_s is t n^2 / L
with t | L^2/4.  The slot s = O_(c-j,0) that rho(S) attaches to G^_{j/c} has exponents in
     -(c-2j)^2/(16 c^2) + Z/(2c).
This script checks, for odd c <= CMAX, gcd(j,c) = 1, a = 4..8, that
     t n^2 = -2^(a-4) (c-2j)^2  (mod 2^(a-1) c)
has no solution n for any t | L^2/4.  (For contrast it also counts the solutions for the class 0 mod 1 of the
G^ slot itself, where theta series are not excluded.)
Writes theta_exclusion_output.md.
"""
import time
from math import gcd
from sympy import divisors

t0 = time.time()
CMAX = 61
lines = ["# theta_exclusion.py output\n",
         "| c | j's checked | a range | t's per (c,a) (max) | solutions in O-slot class | solutions for class 0 (G^ slot) |",
         "|---|---|---|---|---|---|"]
total_bad = 0
for c in range(3, CMAX + 1, 2):
    js = [j for j in range(1, c) if gcd(j, c) == 1]
    nsol = 0; nsol0 = 0; tmax = 0
    for a in range(4, 9):
        L = 2 ** a * c * c
        ts = divisors(L * L // 4)
        tmax = max(tmax, len(ts))
        M = 2 ** (a - 1) * c
        sq = {}
        for n in range(M):
            sq.setdefault(n * n % M, 0); sq[n * n % M] += 1
        for j in js:
            target = (-(2 ** (a - 4)) * (c - 2 * j) ** 2) % M
            for t in ts:
                for r in sq:
                    if (t * r) % M == target:
                        nsol += sq[r]
        # class 0 mod 1 for the G^ slot: t n^2 = 0 mod L
        for t in ts[:5]:
            nsol0 += sum(1 for n in range(L) if (t * n * n) % L == 0)
    total_bad += nsol
    lines.append(f"| {c} | {len(js)} | 4..8 | {tmax} | {nsol} | {nsol0} (t among first 5 divisors) |")
lines.append(f"\nTotal solutions in the O-slot classes: {total_bad} (0 means theta series are excluded).")
lines.append(f"Run time: {time.time() - t0:.1f} s\n")
open("theta_exclusion_output.md", "w").write("\n".join(lines))
print("\n".join(lines))
