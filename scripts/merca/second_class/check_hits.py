"""Post-process the DFS searches (search_*.jsonl).  Output: check_hits.out

For every hit (b = 1):
  * is the sign pattern a pure tensor over the primes (a 'genus-type character')?
  * Z from the exact cusp criterion (must be 0), when the 2-part is small enough;
  * the shape of K (v2, v3, odd part) for the first class (ntheta = 2);
  * the q -> -q relation between hits.
Also lists every second-class (ntheta = 4) hit with its RHS product in J-notation.
"""
import json
import sys
from collections import Counter, defaultdict

import sympy

from engine import roots_mod, period_U, ntheta
from charlib import pure_tensor_patterns
from criterion import criterion
from kmr_structure import jstring

OUT = open('check_hits.out', 'w')


def say(*a):
    s = ' '.join(str(x) for x in a)
    print(s, flush=True)
    OUT.write(s + '\n')


def main():
    tags = sys.argv[1:] or ['A', 'B', 'C', 'D']
    for tag in tags:
        Hm = 4 if tag == 'C' else 2
        rs = [json.loads(l) for l in open(f'search_{tag}.jsonl')]
        nh = npt = nz0 = nzchk = 0
        shapes = Counter()
        say(f"== search {tag} (sign period {Hm}h)")
        for r in sorted(rs, key=lambda r: r['K']):
            K = r['K']
            if not r['hits']:
                continue
            H = Hm * period_U(K)
            free = [S for S in roots_mod(K, 1, H) if 2 * S <= H]
            pts = {tuple(sorted(p.items())) for _, p in pure_tensor_patterns(K, 1, H)}
            for h in r['hits']:
                nh += 1
                pat = {S: (1 if c == '+' else -1) for S, c in zip(free, h[1])}
                is_pt = tuple(sorted(pat.items())) in pts
                npt += is_pt
                if r['ntheta'] == 2:
                    f = sympy.factorint(K)
                    shapes[(f.get(2, 0), f.get(3, 0),
                            len([p for p in f if p > 3]))] += 1
                if is_pt and (r['ntheta'] >= 4 or K <= 3000):
                    c = criterion(K, 1, pat, H)
                    if c is not None:
                        nzchk += 1
                        nz0 += (c[1] == 0)
                if r['ntheta'] >= 4:
                    ee = dict(h[4])
                    L = h[2]
                    e = [ee.get(n, 0) for n in range(1, L + 1)]
                    say(f"  second class K={K} signs={h[1]} pure tensor={is_pt} "
                        f"RHS period {L}: {jstring(L, e)}")
        say(f"  hits: {nh}; pure tensors: {npt}; criterion checked: {nzchk}, with Z=0: {nz0}")
        say(f"  first class shapes (v2(K), v3(K), #primes>3): "
            f"{dict(sorted(shapes.items()))}")
    OUT.close()


if __name__ == '__main__':
    main()
