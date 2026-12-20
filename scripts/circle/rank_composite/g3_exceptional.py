"""Numerical support for G3 at the formerly exceptional moduli (GAPS.md §3).

For u in {46, 69, 92, 95, 119} the congruence argument of RESULTS §5.2 allowed a theta correction
supported on n with 24n - 1 = t0 m^2, t0 a sub-product = 23 (mod 24) of the primes >= 5 of u.
GAPS.md §3 proves there is none.  Here: |S_K(n) - A(l/u; n)| at exactly those n, next to
neighbouring control n, for every l.  A theta correction would be a fixed offset at the
special n that does not decay with K.

Writes g3_exceptional_output.md.   usage: g3_exceptional.py [KMAX]
"""

import sys
import math
import time
from multiprocessing import Pool

sys.path.insert(0, '.')
from verify import run  # noqa: E402

KMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 1000
CASES = {46: [23], 69: [23], 92: [23], 95: [95], 119: [119]}
NMAX = 130


def special_n(t0s):
    out = set()
    for t0 in t0s:
        m = 1
        while t0 * m * m < 24 * NMAX:
            if math.gcd(m, 6) == 1 and (t0 * m * m + 1) % 24 == 0:
                out.add((t0 * m * m + 1) // 24)
            m += 1
    return sorted(out)


def main():
    t0 = time.time()
    tasks = []
    meta = {}
    for u, t0s in CASES.items():
        sp = special_n(t0s)
        ctrl = sorted({n + d for n in sp for d in (-1, 1, 2) if 1 <= n + d <= NMAX} - set(sp))
        meta[u] = (sp, ctrl)
        for l in range(1, u // 2 + 1):
            if math.gcd(l, u) == 1:
                tasks.append((l, u, KMAX, sp + ctrl))
    with Pool(10) as pool:
        res = pool.map(run, tasks, chunksize=1)
    lines = ['# G3 at the formerly exceptional moduli', '',
             f'K = {KMAX}.  Entries: max over l coprime to u of |S_K(n) - A(l/u; n)|.', '',
             '| u | t0 | special n (24n-1 = t0 m^2) | error at special n | control n | error at control n |',
             '|---|---|---|---|---|---|']
    for u, t0s in CASES.items():
        sp, ctrl = meta[u]
        es = {n: 0.0 for n in sp + ctrl}
        for l, uu, r in res:
            if uu != u:
                continue
            for n in sp + ctrl:
                es[n] = max(es[n], abs(r[n]['err'][max(c for c in r[n]['err'])]))
        lines.append(f'| {u} | {t0s} | {sp} | {[f"{es[n]:.3f}" for n in sp]} | {ctrl} | '
                     f'{[f"{es[n]:.3f}" for n in ctrl]} |')
    lines += ['', f'run time {time.time() - t0:.0f} s (10 processes)']
    open('g3_exceptional_output.md', 'w').write('\n'.join(lines) + '\n')
    print('\n'.join(lines))


if __name__ == '__main__':
    main()
