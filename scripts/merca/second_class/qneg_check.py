"""Exact check that the extra second-class hits are q -> -q images.  Output: qneg_check.out
For each ntheta >= 4 hit (b = 1) of runs A (period 2h) and C (period 4h): form the pattern
psi(S) * (-1)^{(S^2-1)/K} of F(-q) on two sign periods, and test whether it equals another hit
(or the same one).  Equality of sign patterns is equality of the series."""
import json
from engine import roots_mod, period_U

out = open('qneg_check.out', 'w')
for tag, Hm in (('A', 2), ('C', 4)):
    for line in open(f'search_{tag}.jsonl'):
        r = json.loads(line)
        if r['ntheta'] < 4 or not r['hits']:
            continue
        K = r['K']
        H = Hm * period_U(K)
        RH = roots_mod(K, 1, H)
        free = [S for S in RH if 2 * S <= H]
        pats = [{S: (1 if c == '+' else -1) for S, c in zip(free, h[1])} for h in r['hits']]
        full = [{S: (p[S] if 2 * S <= H else p[H - S]) for S in RH} for p in pats]
        for i, fp in enumerate(full):
            img = {S: fp[S % H] * (-1) ** ((S * S - 1) // K) for S in roots_mod(K, 1, 2 * H)}
            periodic = all(img[S] == img[S + H] for S in img if S < H)
            match = [j for j, g in enumerate(full) if periodic and all(img[S] == g[S] for S in g)]
            out.write(f"run {tag} K={K} hit {i} (product period {r['hits'][i][2]}): F(-q) has sign period "
                      f"{'H' if periodic else '2H'}; equals hit {match if match else 'none (outside this space)'}\n")
out.close()
print(open('qneg_check.out').read())
