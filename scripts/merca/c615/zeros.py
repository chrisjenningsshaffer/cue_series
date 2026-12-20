"""Zero pattern of F = -(T_- + T_+)(q,k,S,R) versus the predicted pattern.

Lowest exponent: D_k = (3k-1)(kR-2S)/2, coefficient 1.
k >= 2 (Theorem B, proved): [q^{D_k+m}]F > 0 iff m in P_k := {iS + c(R+S) + d(R-S): 0<=i<=6k-2, c,d>=0},
                            and = 0 otherwise.
k = 1 (two-variable zero set Z_1 from twovar.py; the rule below is [checked]):
     [q^{D_1+m}]F = 0 iff every (a,b) in N^2 with aS + b(R-S) = m lies in
     Z_1 = {b>=1, a=0} u {b>=1, a>=2b+4} u {b=0, a>=5} u {(1,1),(5,1),(1,3),(9,3)}.
Output: zeros.out
"""
import sys
import time
from series import series

RMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 20
KMAX = int(sys.argv[2]) if len(sys.argv) > 2 else 6
N = int(sys.argv[3]) if len(sys.argv) > 3 else 1500


def inZ1(a, b):
    if b == 0:
        return a >= 5
    return a == 0 or a >= 2 * b + 4 or (a, b) in {(1, 1), (5, 1), (1, 3), (9, 3)}


t0 = time.time()
lines = [f"# RMAX={RMAX} KMAX={KMAX} N={N}"]
mism = []
ncase = 0
lastpos = []
for R in range(2, RMAX + 1):
    for S in range(1, R):
        for k in range(1, KMAX + 1):
            sh, F = series(k, S, R, N, 'sum', sign=-1)
            Dk = (3 * k - 1) * (k * R - 2 * S) // 2
            ncase += 1
            assert all(F[i] == 0 for i in range(0, Dk + sh)), (R, S, k)
            assert F[Dk + sh] == 1
            M = N - Dk
            reps = [[] for _ in range(M + 1)]
            for b in range(0, M // (R - S) + 1):
                for a in range(0, (M - b * (R - S)) // S + 1):
                    reps[a * S + b * (R - S)].append((a, b))
            for m in range(0, M + 1):
                if k >= 2:
                    pos = any(a <= 6 * k - 2 + 2 * b for a, b in reps[m])
                else:
                    pos = any(not inZ1(a, b) for a, b in reps[m])
                actual = F[Dk + sh + m]
                if actual < 0 or (actual > 0) != pos:
                    mism.append((R, S, k, m, actual, pos))
            zs = [m for m in range(M + 1) if F[Dk + sh + m] == 0]
            lastpos.append((R, S, k, Dk, zs[-1] if zs else None, len(zs)))
lines.append(f"cases: {ncase}; mismatches with predicted zero pattern: {len(mism)} {mism[:10]}")
lines.append("R S k D_k  last_zero_m  #zeros (m = exponent - D_k)")
for R, S, k, Dk, lz, nz in lastpos:
    lines.append(f"{R} {S} {k} {Dk} {lz} {nz}")
lines.append(f"# time {time.time()-t0:.1f}s")
open('zeros.out', 'w').write("\n".join(lines) + "\n")
print("\n".join(lines[:3]), lines[-1])
