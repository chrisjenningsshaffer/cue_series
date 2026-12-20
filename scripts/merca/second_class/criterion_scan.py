"""Exact (bound-free) classification of pure-tensor sign patterns by the cusp criterion.

usage: criterion_scan.py TAG all KMIN KMAX [--minth=4]   (every K with ntheta >= minth)
       criterion_scan.py TAG 24pr PMAX                    (K = 24 p r, 5 <= p < r <= PMAX primes)
For each K, b = 1 (enough, by the transfer theorem), every even pure-tensor pattern
psi = prod_p f_p, at sign period 2h only: rho = 24 * mean nu and Z (zeros in Gamma(N0)\\H).  F can be a product
only if Z = 0 (rho = 1); only this direction is proved and used.  Skips K whose 2-part needs a local Weil representation of
size > 2^MAX_2ADIC_F.  Writes crit_TAG.jsonl and crit_TAG.out.
"""
import json
import sys
import time
from multiprocessing import Pool

from engine import ntheta, period_U
from charlib import pure_tensor_patterns
from criterion import criterion


def run_K(K):
    t0 = time.time()
    H = 2 * period_U(K)
    out = []
    skipped = False
    for d, psi in pure_tensor_patterns(K, 1, H):
        r = criterion(K, 1, psi, H)
        if r is None:
            skipped = True
            break
        desc = ' '.join(f"{p}:" + ''.join('+' if s > 0 else '-' for _, s in fn) for p, fn in d)
        out.append([desc, float(24 * r[0]), int(r[1])])
    return dict(K=K, ntheta=ntheta(K), skipped=skipped, types=out,
                time=round(time.time() - t0, 3))


def main():
    tag, mode = sys.argv[1], sys.argv[2]
    opts = dict(minth=4, procs=10)
    rest = [x for x in sys.argv[3:] if not x.startswith('--')]
    for x in sys.argv[3:]:
        if x.startswith('--'):
            k, v = x[2:].split('=')
            opts[k] = int(v)
    if mode == 'all':
        Ks = [K for K in range(int(rest[0]), int(rest[1]) + 1) if ntheta(K) >= opts['minth']]
    elif mode == '24pr':
        from sympy import primerange
        ps = list(primerange(5, int(rest[0]) + 1))
        Ks = [24 * p * r for i, p in enumerate(ps) for r in ps[i + 1:]]
    else:
        raise SystemExit(mode)
    Ks.sort(reverse=True)
    t0 = time.time()
    res = []
    with Pool(opts['procs']) as pool, open(f'crit_{tag}.jsonl', 'w') as fh:
        for r in pool.imap_unordered(run_K, Ks, chunksize=1):
            fh.write(json.dumps(r) + '\n')
            fh.flush()
            res.append(r)
    res.sort(key=lambda r: r['K'])
    with open(f'crit_{tag}.out', 'w') as out:
        done = [r for r in res if not r['skipped']]
        out.write(f"# criterion scan {tag}: mode={mode} args={rest} wall={time.time() - t0:.0f}s "
                  f"cpu={sum(r['time'] for r in res):.0f}s\n")
        out.write(f"# K values: {len(res)}, decided: {len(done)}, skipped (2-part too large): "
                  f"{len(res) - len(done)}; pure-tensor types checked: "
                  f"{sum(len(r['types']) for r in done)}\n")
        hits = [(r['K'], t) for r in done for t in r['types'] if t[2] == 0]
        out.write(f"# product types (Z = 0): {len(hits)}\n")
        for K, t in hits:
            out.write(f"HIT K={K} ntheta={ntheta(K)} type[{t[0]}] rho={t[1]:.4f}\n")
        out.write("# largest rho among non-products, by ntheta:\n")
        from collections import defaultdict
        best = defaultdict(lambda: (0, None, None))
        for r in done:
            for t in r['types']:
                if t[2] != 0 and t[1] > best[r['ntheta']][0]:
                    best[r['ntheta']] = (t[1], r['K'], t[0])
        for nth in sorted(best):
            out.write(f"  ntheta={nth}: rho_max={best[nth][0]:.4f} at K={best[nth][1]} "
                      f"type[{best[nth][2]}]\n")
        if mode == '24pr':
            out.write("# K=24pr: best rho over all types\n")
            for r in done:
                b = max(t[1] for t in r['types'])
                out.write(f"K={r['K']} best_rho={b:.4f}\n")
        if len(res) > len(done):
            out.write("# skipped K: " + ' '.join(str(r['K']) for r in res if r['skipped']) + "\n")
    print(open(f'crit_{tag}.out').read()[:4000])


if __name__ == '__main__':
    main()
