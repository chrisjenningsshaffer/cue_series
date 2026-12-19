"""Numerical verification of Theorem 2 (exact formula for N(m, n)).

For m in {0, 1, 2, 5} and a range of n, compute the partial sums S_K(m, n) = sum_{k<=K} T_k(m, n)
of the exact formula and compare with the exact N(m, n).  Also records the k = 1 term against
N(m, n) and against the Dousse-Mertens main term (beta/4) sech^2(beta m / 2) p(n), beta = pi/sqrt(6n).

Writes verify_results.json and prints markdown tables.  Usage: python verify.py [KMAX]
"""

from __future__ import annotations

import json
import os
import sys
import time
from multiprocessing import Pool

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

MS = (0, 1, 2, 5)
NS = (1, 2, 5, 10, 25, 50, 100, 200, 300, 400, 500, 600)
CUTS = (1, 2, 3, 5, 10, 20, 50, 100, 200, 300)


def job(args):
    m, n, kmax = args
    import mpmath as mp

    from exact_formula import N_terms
    from rank_data import N

    t0 = time.time()
    s = mp.mpf(0)
    out = {}
    t1 = None
    for k in range(1, kmax + 1):
        tk = N_terms(m, n, k)
        if k == 1:
            t1 = tk
        s += tk
        if k in CUTS:
            out[k] = mp.nstr(s, 40)
    exact = N(m, n)
    return {
        "m": m,
        "n": n,
        "exact": exact,
        "partial": out,
        "T1": mp.nstr(t1, 30),
        "seconds": round(time.time() - t0, 1),
    }


def main():
    kmax = int(sys.argv[1]) if len(sys.argv) > 1 else 300
    tasks = [(m, n, kmax) for m in MS for n in NS]
    with Pool(10) as pool:
        res = pool.map(job, tasks, chunksize=1)
    with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "verify_results.json"), "w") as f:
        json.dump(res, f, indent=1)
    print_tables(res)


def print_tables(res):
    import mpmath as mp

    mp.mp.dps = 40
    cuts = sorted({int(k) for r in res for k in r["partial"]})
    for m in MS:
        print(f"\n### m = {m}: S_K(m,n) - N(m,n)\n")
        print("| n | N(m,n) | " + " | ".join(f"K={K}" for K in cuts) + " |")
        print("|---|---|" + "---|" * len(cuts))
        for r in res:
            if r["m"] != m:
                continue
            row = [str(r["n"]), str(r["exact"])]
            for K in cuts:
                v = r["partial"].get(str(K), r["partial"].get(K))
                row.append(mp.nstr(mp.mpf(v) - r["exact"], 3))
            print("| " + " | ".join(row) + " |")


if __name__ == "__main__":
    main()
