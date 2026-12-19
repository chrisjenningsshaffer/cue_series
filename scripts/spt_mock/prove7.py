"""Proof of the l = 7 mock-class identities (classes 7n, 7n+2, 7n+6) via the class-t equations t = 1, 2, 4."""
import sys
import time
sys.path.insert(0, __import__("os").path.dirname(__import__("os").path.abspath(__file__)))
from mp_setup7 import *
from mp_prove import *

t0 = time.time()
gens = generators(294)
print("Gamma_1(294):", len(gens), "generators", f"[{time.time()-t0:.0f}s]")
for t in (1, 2, 4):
    t0 = time.time()
    thetas, apps = [], []
    for cf, k in equation(t):
        ths, aps = ID[k]
        thetas += [cf * th for th in ths]
        apps += [(cf * a_, b, c) for a_, b, c in aps]
    apps += [(cf * (-12), b, c) for cf, b, c in D_t(t)]
    mock, rem = reduce_identity(7, thetas, apps)
    print(f"t = {t}: classes {[k for _, k in equation(t)]}")
    for key, (n, r) in sorted(mock.items(), key=str):
        print("   ", key, n, "coefficient terms;", "zero" if r is None else (r.holds, r.reason))
    res = prove_remainder(7, t, rem, -36, gens)
    print("    remainder:", res, f"[{time.time()-t0:.0f}s]")
