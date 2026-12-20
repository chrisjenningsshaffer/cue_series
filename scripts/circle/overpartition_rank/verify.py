"""Section 6 numerics: partial sums S_K of the circle-method series for
  (i)  a_{G,beta}(n) = [q^n] G_zeta, zeta = e(beta);
  (ii) N2bar(a,c;n) = pbar(n)/c + (2/c) sum_{j=1}^{c-1} zeta_c^{-aj} (1-zeta_c^j)/(1+zeta_c^j) a_{G,j/c}(n)   (c odd),
       with pbar(n) replaced by Zuckerman's series truncated at the same K.
Output: verify_results.json, verify_output.md."""
import json, sys
from fractions import Fraction as Fr
from math import gcd
from multiprocessing import Pool
import mpmath as mpm
from mpmath import mp, mpf, mpc, pi, sqrt
from fast import kth_term_fast, dedekind_fast, e, fm

D = json.load(open("data_mod.json"))
KS = [1, 3, 10, 30, 100, 300]

def zuck_term(k, n):
    """k-th term of Zuckerman's exact formula for pbar(n)."""
    if k % 2 == 0: return mpf(0)
    s = mpc(0)
    for h in range(k):
        if gcd(h, k) != 1: continue
        w = mpm.expjpi(2 * fm(dedekind_fast(h, k)) - fm(dedekind_fast(2 * h, k)))
        s += w * e(Fr(-n * h, k))
    nn = mpf(n)
    f = lambda x: mpm.sinh(pi * sqrt(x) / k) / sqrt(x)
    return (sqrt(k) / (2 * pi) * s * mpm.diff(f, nn)).real

def aG_exact(r, c, n):
    zeta = e(Fr(r, c))
    row = [int(x) for x in D[str(c)][n]]
    S = sum(row[j] * zeta ** j for j in range(c))
    return ((1 + zeta) / (1 - zeta) * S + (1 if n == 0 else 0)) / 2

def job(args):
    c, n = args
    mp.dps = 60
    Kmax = max(KS)
    rs = [r for r in range(1, c)]
    partial = {r: [] for r in rs}
    pz = []
    acc = {r: mpc(0) for r in rs}; accp = mpf(0)
    for k in range(1, Kmax + 1):
        for r in rs:
            acc[r] += kth_term_fast(Fr(r, c), k, n)
        accp += zuck_term(k, n)
        if k in KS:
            for r in rs: partial[r].append(acc[r])
            pz.append(accp)
    res = {"c": c, "n": n, "aG": {}, "N2": {}}
    for r in rs:
        ex = aG_exact(r, c, n)
        res["aG"][r] = {"exact": mpm.nstr(ex, 20), "err": [mpm.nstr(abs(p - ex), 3) for p in partial[r]]}
    exact_rows = [int(x) for x in D[str(c)][n]]
    pbar = int(D["pbar"][n])
    res["pbar_err"] = [mpm.nstr(p - pbar, 3) for p in pz]
    for a in range(c):
        errs = []
        for i in range(len(KS)):
            val = pz[i] / c
            for j in range(1, c):
                zj = e(Fr(j, c))
                val += 2 / mpf(c) * (e(Fr(-a * j, c)) * (1 - zj) / (1 + zj) * partial[j][i]).real
            errs.append(mpm.nstr(val - exact_rows[a], 3))
        res["N2"][a] = {"exact": str(exact_rows[a]), "err": errs}
    return res

if __name__ == "__main__":
    tasks = [(c, n) for c in (3, 5, 7) for n in (1, 10, 50, 100, 200, 400, 700, 1000)]
    with Pool(10) as pool:
        results = pool.map(job, tasks)
    json.dump(results, open("verify_results.json", "w"), indent=1)
    with open("verify_output.md", "w") as f:
        f.write(f"Partial sums S_K, K in {KS}. Entries: S_K - exact.\n\n")
        for res in results:
            c, n = res["c"], res["n"]
            f.write(f"## c={c}, n={n}\n\npbar(n) Zuckerman error: {res['pbar_err']}\n\n")
            f.write("| a | N2bar(a,c;n) | " + " | ".join(f"K={K}" for K in KS) + " |\n|---|---|" + "---|" * len(KS) + "\n")
            for a, v in res["N2"].items():
                f.write(f"| {a} | {v['exact']} | " + " | ".join(v["err"]) + " |\n")
            f.write("\n| r | [q^n]G (exact) | " + " | ".join(f"K={K}" for K in KS) + " |\n|---|---|" + "---|" * len(KS) + "\n")
            for r, v in res["aG"].items():
                f.write(f"| {r} | {v['exact']} | " + " | ".join(v["err"]) + " |\n")
            f.write("\n")
    print("done")
