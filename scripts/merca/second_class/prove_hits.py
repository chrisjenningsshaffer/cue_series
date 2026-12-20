"""Valence-formula proofs (cue_series.mock.prove_theta_identity) of product identities
F(q) = prod (1-q^n)^{e_n} found by the search.  Output: prove_hits.out

The left side is written exactly, by the Jacobi triple product, as a sum of theta
products: for the classes S = +-c (mod H/2), 0 < c < H/4,
  sum_{k in Z} psi(c + kH/2) q^{((kH/2 + c)^2 - b^2)/K}
     = psi(c) q^{(c^2-b^2)/K} (-s q^{A+B}, -s q^{A-B}, q^{2A}; q^{2A})_oo,
  A = (H/2)^2/K, B = (H/2) c / (K/2), s = psi(c + H/2)/psi(c),
computed in t = q^{1/d} when A, B are not integral.  The right side is the
periodic product found by the search.  prove_theta_identity divides by one term,
finds a level N with every quotient a modular function on Gamma_1(N), bounds the
order at infinity by the cusp orders, and checks the q-expansion that far.
"""
import math
import sys
import time
from fractions import Fraction

from cue_series.mock import Theta, prove_theta_identity

from engine import roots_mod, period_U, search_class

OUT = open('prove_hits.out', 'a')


def say(*a):
    s = ' '.join(str(x) for x in a)
    print(s, flush=True)
    OUT.write(s + '\n')
    OUT.flush()


def poch(a, m):
    E = [0] * m
    E[a % m] += 1
    return Theta.make(1, 0, m, E)


def neg_poch(a, m):  # (-t^a; t^m)
    return poch(2 * a, 2 * m) / poch(a, m)


def jtp(s, a1, a2, m):
    """(-s t^a1, -s t^a2, t^m; t^m) with a1, a2 > 0 (s = +-1)."""
    if s == 1:
        return neg_poch(a1, m) * neg_poch(a2, m) * poch(m, m)
    return poch(a1, m) * poch(a2, m) * poch(m, m)


def lhs_thetas(K, b, H, psi_full):
    """List of Theta (in t = q^{1/d}) and d."""
    h2 = H // 2
    RH = roots_mod(K, b, H)
    reps = sorted(c for c in set(S % h2 for S in RH) if 2 * c < h2)
    A = Fraction(h2 * h2, K)
    data = []
    for c in reps:
        B = Fraction(2 * h2 * c, K)
        s = psi_full[(c + h2) % H] * psi_full[c]
        shift = Fraction(c * c - b * b, K)
        assert shift.denominator == 1
        data.append((psi_full[c], int(shift), s, A + B, A - B, 2 * A))
    d = 1
    for _, _, _, x, y, z in data:
        d = math.lcm(d, x.denominator, y.denominator, z.denominator)
    out = []
    for sg, shift, s, x, y, z in data:
        th = jtp(s, int(x * d), int(y * d), int(z * d))
        out.append(Theta.make(sg, shift * d, 1, [0]) * th)
    return out, d


def rhs_theta(e_period, L, d):
    E = [0] * (L * d)
    for n in range(1, L + 1):
        E[(n * d) % (L * d)] += e_period[n - 1]
    return Theta.make(1, 0, L * d, E)


def prove(label, K, b, H, pat_free, L, e_period):
    RH = roots_mod(K, b, H)
    psi = {S: (pat_free[S] if 2 * S <= H else pat_free[H - S]) for S in RH}
    lhs, d = lhs_thetas(K, b, H, psi)
    rhs = rhs_theta(e_period, L, d)
    terms = lhs + [rhs * (-1)]
    t0 = time.time()
    res = prove_theta_identity(terms)
    say(f"{label}: K={K} b={b} H={H} RHS period {L}; {len(lhs)} theta terms (t=q^(1/{d})); "
        f"holds={res.holds}; {res.reason}; checked to t^{res.detail['checked_to'] if res.detail else '-'}; "
        f"{len(res.detail['cusps']) if res.detail and not isinstance(res.detail['cusps'], int) else (res.detail or {}).get('cusps')} cusps; {time.time() - t0:.1f}s")
    return res.holds


def hits_for(K, Hmult=2):
    r = search_class(K, 1, Hmult=Hmult)
    return r['H'], r['hits']


def main():
    which = sys.argv[1:] or ['kmr240', 'qneg240', 'first']
    if 'kmr240' in which or 'qneg240' in which:
        H, hits = hits_for(240)
        for pat, L, e in hits:
            lab = 'KMR Thm 7 (240m+1)' if L == 80 else 'q->-q image of Thm 7'
            prove(lab, 240, 1, H, pat, L, e)
        # transfer: other classes b
        for b in (7, 11, 13):
            r = search_class(240, b)
            for pat, L, e in r['hits']:
                lab = f'KMR (240m+{b*b})' if L == 80 else f'q->-q image (240m+{b*b})'
                prove(lab, 240, b, r['H'], pat, L, e)
    if 'first' in which:
        # first class: type B (standard quintuple form) and the 2-adic family K = 3*2^a
        for K in (15, 21, 33, 120, 168, 264, 48, 96, 192):
            H, hits = hits_for(K)
            for pat, L, e in hits:
                prove(f'first class K={K}', K, 1, H, pat, L, e)
    if 'h4odd' in which:
        # sign period 4h, odd K: product patterns that are not pure tensors (ntheta <= 2)
        for K in (3, 5, 7, 15, 21):
            H, hits = hits_for(K, Hmult=4)
            for pat, L, e in hits:
                prove(f'sign period 4h, K={K}', K, 1, H, pat, L, e)
    if 'qneg840' in which:
        H, hits = hits_for(840, Hmult=4)
        for pat, L, e in hits:
            if L == 140:
                prove('q->-q image of Thm 5 (840m+1), sign period 4h', 840, 1, H, pat, L, e)
    if 'kmr840' in which:
        H, hits = hits_for(840)
        for pat, L, e in hits:
            prove('KMR Thm 5 (840m+1)', 840, 1, H, pat, L, e)
    OUT.close()


if __name__ == '__main__':
    main()
