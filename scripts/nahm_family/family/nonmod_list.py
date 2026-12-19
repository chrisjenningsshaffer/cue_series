"""Certify D_2 != 0 (or D_3 != 0) for all rational g = a/b in (1/8, GMAX] with b <= BMAX, g != 1/n."""
import sys
from fractions import Fraction as Fr
import mpmath as mp
from nonmod import analyse
BMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 12
GMAX = Fr(sys.argv[2]) if len(sys.argv) > 2 else Fr(5)
gs = sorted({Fr(a, b) for b in range(1, BMAX+1) for a in range(1, int(GMAX*b)+1) if Fr(a, b) > Fr(1, 8)})
ok = 0; bad = []; skipped = []
for g in gs:
    if g.numerator == 1 and g.denominator <= 7:
        skipped.append(g); continue
    r = analyse(g, 3, dps=40, interval=True)
    D2, D3 = r['D'][1], r['D'][2]
    if D2.a > 0 or D2.b < 0:
        ok += 1; print(f"g={g}: D2 = {mp.nstr(mp.mpf(D2.mid), 6)} certified nonzero", flush=True)
    elif D3.a > 0 or D3.b < 0:
        ok += 1; print(f"g={g}: D2 contains 0 but D3 = {mp.nstr(mp.mpf(D3.mid), 6)} certified nonzero", flush=True)
    else:
        bad.append(g); print(f"g={g}: NOT certified", flush=True)
print(f"SUMMARY: {len(gs)} rationals a/b in (1/8, {GMAX}] with b <= {BMAX}; skipped 1/n: {[str(s) for s in skipped]};"
      f" certified non-modular: {ok}; not certified: {[str(b) for b in bad]}")
