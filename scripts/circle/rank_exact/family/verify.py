"""Numerical check of Theorem F for Cesana's a_{j,N}(n) at excluded N = 6 M^2 (M = 2, 3, 4, 5).

Writes verify_output.md and verify_results.json.  Entries are S_K - a_{j,N}(n), S_K = sum_{k<=K} (k-th term).
Also checks n = 0 for j > M (nhat > 0, a_{j,N}(0) = 1), a case Cesana's Theorem 1.1 does not state.
"""

from __future__ import annotations

import json
import os
import sys
import time
from multiprocessing import Pool

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import family as fam  # noqa: E402

CUTS = [1, 3, 10, 50, 100, 200, 300]


def job(args):
    N, j, n = args
    psi = fam.cesana_psi(j, N)
    nh = fam.cesana_nhat(j, N, n)
    ex = fam.exact_coef(N, psi, "false", nh)
    ps = fam.partial_sums(N, psi, "false", nh, CUTS)
    return dict(N=N, j=j, n=n, exact=str(ex), err={K: float(v - ex) for K, v in ps.items()})


def jobs():
    out = []
    for j in range(1, 24):
        for n in (1, 30, 100, 250, 400):
            out.append((24, j, n))
    for j in range(1, 54):
        for n in (1, 60, 200, 400):
            out.append((54, j, n))
    for j in (1, 3, 4, 7, 13, 47):
        for n in (1, 100, 300):
            out.append((96, j, n))
    for j in (1, 5, 7, 11, 25, 149):
        for n in (1, 100, 300):
            out.append((150, j, n))
    for N, M in ((24, 2), (54, 3)):  # n = 0 with nhat > 0
        for j in range(M + 1, N, 4 if N == 54 else 2):
            out.append((N, j, 0))
    return out


if __name__ == "__main__":
    t0 = time.time()
    with Pool(10) as pool:
        res = pool.map(job, jobs(), chunksize=1)
    here = os.path.dirname(os.path.abspath(__file__))
    with open(os.path.join(here, "verify_results.json"), "w") as f:
        json.dump(res, f, indent=0)
    lines = ["# verify.py output: S_K - a_{j,N}(n)", "", f"{len(res)} coefficients, {time.time() - t0:.0f} s.", ""]
    for N in (24, 54, 96, 150):
        rs = [r for r in res if r["N"] == N and r["n"] > 0]
        worst = max(rs, key=lambda r: abs(r["err"][300]))
        lines.append(f"N={N}: {len(rs)} coefficients (n >= 1); max |S_300 - a| = {abs(worst['err'][300]):.4g} at (j,n)=({worst['j']},{worst['n']})")
        rs0 = [r for r in res if r["N"] == N and r["n"] == 0]
        if rs0:
            w0 = max(rs0, key=lambda r: abs(r["err"][300]))
            lines.append(f"N={N}: n=0, j>M ({len(rs0)} values of j): max |S_300 - 1| = {abs(w0['err'][300]):.4g} at j={w0['j']}")
    lines.append("")
    lines.append("| N | j | n | a_{j,N}(n) | " + " | ".join(f"K={K}" for K in CUTS) + " |")
    lines.append("|" + "---|" * (4 + len(CUTS)))
    for r in res:
        lines.append(f"| {r['N']} | {r['j']} | {r['n']} | {r['exact']} | " + " | ".join(f"{r['err'][K]:.3g}" for K in CUTS) + " |")
    with open(os.path.join(here, "verify_output.md"), "w") as f:
        f.write("\n".join(lines) + "\n")
    print("\n".join(lines[:14]))
