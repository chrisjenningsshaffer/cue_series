"""Character analysis of sign patterns on the root set bU (mod H)."""
import math, itertools
from fractions import Fraction
from engine import roots_mod


def local_signs(K, H):
    """Generators of the group G = {u mod H : u * roots = roots} as 'local sign'
    characters: list of (name, function u -> +-1)."""
    import sympy
    out = []
    fac = sympy.factorint(H)
    for p, v in fac.items():
        if p == 2:
            if v >= 2:
                out.append(('chi-4', lambda u: 1 if u % 4 == 1 else -1))
            if v >= 3:
                # u = +-1 mod 2^v ... distinguishes classes mod 2^v of G
                M = 2 ** v
                out.append((f't{M}', lambda u, M=M: 1 if u % M in (1, M - 1) else -1))
        else:
            M = p ** v
            out.append((f's{M}', lambda u, M=M: 1 if u % M == 1 else -1))
    return out


def group(K, b, H):
    RH = roots_mod(K, b, H)
    R = set(RH)
    G = [u for u in range(1, H) if math.gcd(u, H) == 1 and all((u * S) % H in R for S in RH)]
    return RH, G


def decompose(K, b, H, psi_free):
    """psi_free: dict root (<= H/2) -> sign.  Returns dict char-name -> coefficient,
    characters written as products of local signs on u = S/b."""
    RH, G = group(K, b, H)
    psi = {}
    for S in RH:
        r = S if 2 * S <= H else H - S
        psi[S] = psi_free[r]
    loc = local_signs(K, H)
    # keep only local signs that are nontrivial on G and independent
    vecs = []
    names = []
    for nm, f in loc:
        v = tuple(f(u) for u in G)
        if all(x == 1 for x in v):
            continue
        vecs.append(v)
        names.append(nm)
    out = {}
    for sub in itertools.product((0, 1), repeat=len(names)):
        chi = [1] * len(G)
        for s, v in zip(sub, vecs):
            if s:
                chi = [x * y for x, y in zip(chi, v)]
        c = Fraction(sum(psi[(b * u) % H] * x for u, x in zip(G, chi)), len(G))
        if c:
            nm = '*'.join(n for s, n in zip(sub, names) if s) or '1'
            out[nm] = c
    return out, names, len(G)


def even_characters(K, b, H):
    """All even characters chi of G, as psi_free dicts (root <= H/2 -> sign), with names."""
    RH, G = group(K, b, H)
    loc = local_signs(K, H)
    vecs, names = [], []
    for nm, f in loc:
        v = {u: f(u) for u in G}
        if all(x == 1 for x in v.values()):
            continue
        vecs.append(v)
        names.append(nm)
    out = []
    seen = set()
    for sub in itertools.product((0, 1), repeat=len(names)):
        chi = {u: 1 for u in G}
        for s, v in zip(sub, vecs):
            if s:
                chi = {u: chi[u] * v[u] for u in G}
        Hm = H
        if chi[(Hm - 1) % Hm] != 1:
            continue  # odd
        psi = {}
        ok = True
        for S in RH:
            if 2 * S <= H:
                u = None
                # S = b*u mod H
                for uu in G:
                    if (b * uu) % H == S:
                        u = uu
                        break
                psi[S] = chi[u]
        key = tuple(sorted(psi.items()))
        if key in seen:
            continue
        seen.add(key)
        nm = '*'.join(n for s, n in zip(sub, names) if s) or '1'
        out.append((nm, psi))
    return out


def pure_tensor_patterns(K, b, H):
    """All even sign patterns psi (root <= H/2 -> sign) that are pure tensors over the
    primes p | H: psi(S) = prod_p f_p(S mod p^{v_p(H)}), f_p(b) = 1.
    Returns list of (descr, psi_free); descr = tuple of (p, local function as tuple)."""
    from cusp import factor
    RH = roots_mod(K, b, H)
    fac = factor(H)
    locs = []
    for p, v in sorted(fac.items()):
        M = p ** v
        Rp = sorted(set(S % M for S in RH))
        others = [r for r in Rp if r != b % M]
        opts = []
        for signs in itertools.product((1, -1), repeat=len(others)):
            fp = {b % M: 1}
            fp.update(dict(zip(others, signs)))
            opts.append(fp)
        locs.append((p, M, opts))
    out = []
    seen = set()
    for combo in itertools.product(*[l[2] for l in locs]):
        psi = {}
        for S in RH:
            val = 1
            for (p, M, _), fp in zip(locs, combo):
                val *= fp[S % M]
            psi[S] = val
        if any(psi[S] != psi[H - S] for S in RH):
            continue  # not even
        free = {S: psi[S] for S in RH if 2 * S <= H}
        key = tuple(sorted(free.items()))
        if key in seen:
            continue
        seen.add(key)
        descr = tuple((p, tuple(sorted(fp.items()))) for (p, M, _), fp in zip(locs, combo))
        out.append((descr, free))
    return out
