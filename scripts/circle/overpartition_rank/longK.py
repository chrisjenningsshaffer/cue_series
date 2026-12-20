"""Long partial sums (K up to 2000) of the series for [q^n] G_zeta, to probe convergence of the conjectural exact formula."""
import json
from fractions import Fraction as Fr
from multiprocessing import Pool
import mpmath as mpm
from mpmath import mp, mpc
from fast import kth_term_fast, e

D = json.load(open("data_mod.json"))
KS = [100, 300, 600, 1000, 1500, 2000]

def aG_exact(r, c, n):
    zeta = e(Fr(r, c)); row = [int(x) for x in D[str(c)][n]]
    S = sum(row[j] * zeta ** j for j in range(c))
    return ((1 + zeta) / (1 - zeta) * S + (1 if n == 0 else 0)) / 2

def job(args):
    r, c, n = args
    mp.dps = 45
    ex = aG_exact(r, c, n)
    s = mpc(0); out = []
    for k in range(1, max(KS) + 1):
        s += kth_term_fast(Fr(r, c), k, n)
        if k in KS: out.append(mpm.nstr(abs(s - ex), 3))
    return (r, c, n, mpm.nstr(ex, 15), out)

if __name__ == "__main__":
    tasks = [(1, 3, 1), (1, 3, 100), (1, 3, 1000), (1, 5, 1000), (2, 5, 1000), (1, 7, 1000), (3, 7, 500), (1, 4, 300), (1, 6, 300), (1, 5, 10)]
    with Pool(10) as p:
        res = p.map(job, tasks)
    with open("longK_output.md", "w") as f:
        f.write(f"|S_K - [q^n]G_zeta|, zeta = e(r/c), K in {KS}\n\n| r/c | n | [q^n]G | " + " | ".join(f"K={K}" for K in KS) + " |\n|---|---|---|" + "---|" * len(KS) + "\n")
        for (r, c, n, ex, out) in res:
            f.write(f"| {r}/{c} | {n} | {ex} | " + " | ".join(out) + " |\n")
    print(open("longK_output.md").read())
