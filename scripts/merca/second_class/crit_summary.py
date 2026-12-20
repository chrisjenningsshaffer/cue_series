"""Summarise crit_all.jsonl by the shape of K.  Output: crit_summary.out
shape = (v2(K), v3(K), number of primes > 3); for each shape with ntheta = 4: number of K,
products, and the largest rho among non-products (with the K where it occurs)."""
import json
from collections import defaultdict
import sympy
rs = [json.loads(l) for l in open('crit_all.jsonl')]
fam = defaultdict(list)
for r in rs:
    if r['skipped']:
        continue
    f = sympy.factorint(r['K'])
    sh = (f.get(2, 0), f.get(3, 0), len([p for p in f if p > 3]), r['ntheta'])
    fam[sh].append(r)
with open('crit_summary.out', 'w') as out:
    out.write("# shape (v2, v3, #primes>3, ntheta): #K, products, max rho of non-products (K)\n")
    for sh in sorted(fam, key=lambda s: (s[3], s)):
        L = fam[sh]
        prods = [(r['K'], t[0]) for r in L for t in r['types'] if t[2] == 0]
        best = max(((t[1], r['K']) for r in L for t in r['types'] if t[2] != 0), default=(0, None))
        out.write(f"{sh}: {len(L)} K; products {prods}; max rho {best[0]:.4f} at K={best[1]}\n")
print(open('crit_summary.out').read())
