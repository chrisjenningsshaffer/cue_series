"""Brute-force check of the combinatorial definitions (n <= 16)."""
from series import spt_family
def partitions(n, m=None):
    if m is None: m = n
    if n == 0: yield []; return
    for k in range(min(n, m), 0, -1):
        for p in partitions(n - k, k): yield [k] + p
N = 16
fam = spt_family(N)
for n in range(1, N + 1):
    sb = sb1 = sb2 = m2 = 0
    for p in partitions(n):
        s = p[-1]; f = p.count(s); distinct = len(set(p))
        # overpartitions with smallest part not overlined: overline choices for the other distinct values
        w = f * 2 ** (distinct - 1)
        sb += w
        if s % 2: sb1 += w
        else: sb2 += w
        odd = [x for x in p if x % 2]
        if s % 2 == 0 and len(odd) == len(set(odd)): m2 += f
    assert (sb, sb1, sb2, m2) == (fam["sptbar"][n], fam["sptbar1"][n], fam["sptbar2"][n], fam["M2spt"][n]), n
print("brute force agrees with generating functions for n <=", N)
