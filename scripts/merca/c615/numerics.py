"""Step 1: pin down the sign/positivity of Merca 6.15(iii) numerically (exact integers).

For 1 <= S < R <= RMAX, 1 <= k <= KMAX, exponents <= N, report for
  P := T_+,  M := -T_-,  F := -(T_- + T_+)
the minimum coefficient, the negative positions, and the zero positions of F
(above its lowest exponent).  Output: numerics.out
"""
import sys
import time
from math import gcd
from series import series

RMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 12
KMAX = int(sys.argv[2]) if len(sys.argv) > 2 else 8
N = int(sys.argv[3]) if len(sys.argv) > 3 else 2000

t0 = time.time()
out = []
bad = []
bf_fail = 0
zero_summary = []
for R in range(2, RMAX + 1):
    for S in range(1, R):
        for k in range(1, KMAX + 1):
            sh, Pp = series(k, S, R, N, '+')
            shm, Mm = series(k, S, R, N, '-', sign=-1)
            shf, F = series(k, S, R, N, 'sum', sign=-1)
            for name, (s, c) in (('T+', (sh, Pp)), ('-T-', (shm, Mm)), ('-(T-+T+)', (shf, F))):
                neg = [i - s for i, x in enumerate(c) if x < 0]
                if neg:
                    bad.append((name, R, S, k, neg[:8]))
            # BF quotation: T_- + T_+ >= 0  <=> F <= 0
            if any(x > 0 for x in F):
                bf_fail += 1
            # zeros of F strictly above lowest nonzero exponent
            nz = [i for i, x in enumerate(F) if x != 0]
            low = nz[0] - shf
            zeros = [i - shf for i in range(nz[0], len(F)) if F[i] == 0]
            zero_summary.append((R, S, k, gcd(R, S), low, zeros))
            out.append(f"R={R:2d} S={S:2d} k={k} gcd={gcd(R,S)} lowest={low} min={min(F)} "
                       f"#zeros={len(zeros)} lastzero={zeros[-1] if zeros else None} "
                       f"zeros={zeros[:30]}{'...' if len(zeros) > 30 else ''}")
shc, Fc = series(1, 1, 5, 30, 'sum', sign=1)   # T_- + T_+ for R=5, S=1, k=1
ce = {i - shc: x for i, x in enumerate(Fc) if x}
lines = [f"# RMAX={RMAX} KMAX={KMAX} N={N}",
         f"# counterexample to BF's quotation: T_-+T_+ (R=5,S=1,k=1) = " +
         " + ".join(f"({c})q^{e}" for e, c in sorted(ce.items())[:10]) + " + ...",
         f"# negative coefficients found (T+, -T-, -(T-+T+)): {bad if bad else 'none'}",
         f"# cases where BF's quotation T_-+T_+>=0 fails (some positive coeff of F): "
         f"{bf_fail} of {len(zero_summary)}",
         ] + out
lines.append(f"# time {time.time()-t0:.1f}s")
open('numerics.out', 'w').write("\n".join(lines) + "\n")
print("\n".join(lines[:3]), lines[-1])
