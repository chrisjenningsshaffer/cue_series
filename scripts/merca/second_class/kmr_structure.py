"""Structure of KMR Theorems 1-10 (the second class).  Output: kmr_structure.out

For each theorem: the root classes, the sign pattern as a function of u = S/b and
its local (pure tensor) type, the four Jacobi-triple-product theta terms, which
pairs of them sum to a single product (by testing every pair), the product forms,
the factorisation  LHS * (q;q)_oo = theta_A * theta_B, and the transfer
RHS(b) = RHS(1) with residues g -> b*g.
"""
import itertools
import math
import sys

from engine import search_class, roots_mod, period_U, coprime_classes
from kmrlib import prodmake

OUT = None


def say(*a):
    s = ' '.join(str(x) for x in a)
    print(s)
    if OUT is not None:
        OUT.write(s + '\n')


def series_from(K, b, H, psi_full, N, classes=None):
    """sum over S>0 roots (optionally only S = +-c mod H... given residue set)."""
    f = [0] * (N + 1)
    RH = roots_mod(K, b, H)
    k = 0
    while True:
        done = True
        for r in RH:
            S = k * H + r
            a = (S * S - b * b) // K
            if a <= N:
                done = False
                if classes is None or (S % H) in classes:
                    f[a] += psi_full[S % H]
        if done:
            break
        k += 1
    return f


def prod_form(f, N):
    """Return (shift, period, exps) if f = c q^s prod (1-q^n)^{e_n} with periodic e."""
    s = next(i for i, x in enumerate(f) if x)
    c = f[s]
    g = [x * c for x in f[s:]]  # c = +-1
    M = len(g) - 1
    e = prodmake(g, M)
    for L in range(1, M // 2):
        if all(e[n] == e[n + L] for n in range(1, M - L + 1)):
            return s, c, L, [e[n] for n in range(1, L + 1)]
    return None


def jstring(L, ex):
    """Write prod_{n} (1-q^n)^{e_n} (period L, even pattern) as J-notation."""
    parts = []
    used = [False] * (L + 1)
    for g in range(1, L // 2 + 1):
        x = ex[g - 1]
        if x and ex[L - g - 1] == x and g != L - g:
            parts.append(f"(q^{g},q^{L - g};q^{L})^{x}")
        elif x and g == L - g:
            parts.append(f"(q^{g};q^{L})^{x}")
    if ex[L - 1]:
        parts.append(f"(q^{L};q^{L})^{ex[L - 1]}")
    return ' '.join(parts)


KMR = {  # theorem: (K, b, t(n) as function of n)
    1: (840, 19, lambda n: 0 if n % 16 in (0, 1, 3, 5, 10, 12, 14, 15) else 1),
    2: (840, 23, lambda n: 0 if n % 16 in (0, 2, 3, 6, 9, 12, 13, 15) else 1),
    3: (840, 11, lambda n: (n + 4) // 8),
    4: (840, 17, lambda n: 0 if n % 16 in (0, 1, 3, 5, 10, 12, 14, 15) else 1),
    5: (840, 1, lambda n: (n + 4) // 8),
    6: (840, 13, lambda n: 0 if n % 16 in (0, 1, 2, 4, 11, 13, 14, 15) else 1),
    7: (240, 1, lambda n: (n + 2) // 4),
    8: (240, 7, lambda n: 5 * n // 4),
    9: (240, 11, lambda n: (n + 2) // 4),
    10: (240, 13, lambda n: 5 * n // 4),
}


def main():
    global OUT
    OUT = open('kmr_structure.out', 'w')
    N = 700
    eta = [0] * (N + 1)  # (q;q)_oo
    for k in range(-40, 41):
        a = k * (3 * k - 1) // 2
        if 0 <= a <= N:
            eta[a] += 1 if k % 2 == 0 else -1
    for th, (K, b, tf) in KMR.items():
        h = period_U(K)
        H = 2 * h
        RH = roots_mod(K, b, H)
        pos = [S for S in range(b, b + H) if (S % H) in set(RH)]
        psi = {S % H: (-1) ** tf(n) for n, S in enumerate(pos)}
        say(f"=== Theorem {th}: K={K} b={b}  h={h}  sign period H={H}")
        # is psi periodic mod h?  alternating?
        per_h = all(psi[s] == psi[(s + h) % H] for s in psi)
        alt_h = all(psi[s] == -psi[(s + h) % H] for s in psi)
        say(f"   psi(S+h) = {'+' if per_h else '-' if alt_h else '?'} psi(S)")
        binv = pow(b, -1, H)
        say("   psi as function of u = S/b mod H:",
            {(S * binv) % H: psi[S] for S in sorted(psi)})
        # four theta terms: classes +-c mod h, c in (0, h/2)
        reps = sorted(c for c in set(S % h for S in RH) if 2 * c < h)
        terms = []
        for c in reps:
            cls = {S for S in RH if S % h in (c, h - c)}
            f = series_from(K, b, H, psi, N, cls)
            pf = prod_form(f, N)
            s, sg, L, ex = pf
            terms.append((c, cls, f, pf))
            say(f"   theta[c={c}]: {'+' if sg > 0 else '-'}q^{s} {jstring(L, ex)}")
        # pairs
        for (c1, _, f1, _), (c2, _, f2, _) in itertools.combinations(terms, 2):
            g = [x + y for x, y in zip(f1, f2)]
            pf = prod_form(g, N)
            if pf:
                s, sg, L, ex = pf
                say(f"   pair ({c1},{c2}) -> {'+' if sg > 0 else '-'}q^{s} {jstring(L, ex)}"
                    f"   [mod 6P: c1-c2={(c1 - c2) % h}, c1+c2={(c1 + c2) % h}]")
        tot = [sum(t[2][i] for t in terms) for i in range(N + 1)]
        full = series_from(K, b, H, psi, N)
        assert tot == full
        pf = prod_form(full, N)
        s, sg, L, ex = pf
        say(f"   LHS = {'+' if sg > 0 else '-'}q^{s} {jstring(L, ex)}")
        # LHS * (q;q)
        prodq = [sum(full[i] * eta[n - i] for i in range(n + 1)) for n in range(N + 1)]
        pf2 = prod_form(prodq, N)
        s2, sg2, L2, ex2 = pf2
        say(f"   LHS*(q;q) = {'+' if sg2 > 0 else '-'}q^{s2} {jstring(L2, ex2)}")
    # transfer check: RHS(b) from RHS(1) for 840 and 240
    say("=== transfer: hit types for every class b equal those of b=1 (patterns as functions of u)")
    for K in (840, 240):
        H = 2 * period_U(K)
        base = None
        for b in coprime_classes(K):
            r = search_class(K, b)
            binv = pow(b, -1, H)
            ts = set()
            for pat, L, e in r['hits']:
                full = {}
                for S in roots_mod(K, b, H):
                    full[(S * binv) % H] = pat[S if 2 * S <= H else H - S]
                ts.add(tuple(sorted(full.items())))
            say(f"   K={K} b={b}: {len(ts)} hit types; equal to b=1: {base is None or ts == base}")
            if base is None:
                base = ts
    OUT.close()


if __name__ == '__main__':
    main()
