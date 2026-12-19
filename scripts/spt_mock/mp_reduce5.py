import sys
sys.path.insert(0, __import__("os").path.dirname(__import__("os").path.abspath(__file__)))
from mp_setup5 import *
from cue_series.mock import prove_theta_identity

def build(k):
    """Terms of Z_k = 0 (class variable), without the sigma term; returns (appell_terms, theta_terms, t)."""
    if k == 0:
        t = 2
        thetas = [E5 / R * g for g in G[2]] + [E5 * g * (-1) for g in G[1]] + [E5 * R * g * (-1) for g in G[0]]
        app = [(R * q * (-lam), b, c) for b, c, lam in APP[0]]
    else:
        t = 3
        thetas = [E5 / R * g for g in G[3]] + [E5 * g * (-1) for g in G[2]] + [E5 * R * g * (-1) for g in G[1]]
        app = [(R.inverse() * q * lam, b, c) for b, c, lam in APP[3]]
    app += [(cf * (-12), b, c) for cf, b, c in D_t(t)]
    return app, thetas, t

if __name__ == "__main__":
    for k in (0, 3):
        app, thetas, t = build(k)
        terms = []
        for cf, b, c in app:
            terms += [(cf * th_, kind, args) for th_, kind, args in appell_A(b, c, 5)]
        nf = normalize(terms)
        print("k =", k)
        for key in sorted(nf, key=str):
            if key[0] in ("m", "Dm"):
                cs = combine(nf[key])
                r = prove_theta_identity(cs) if cs else None
                print("  ", key, len(cs), "terms;", r.holds if r else "empty", r.reason if r else "")
        Ekeys = [key for key in nf if key[0] == "E"]
        print("   E keys:", Ekeys)
        ones = combine(nf[("1",)])
        # weights of the pure theta terms
        from collections import Counter
        wts = Counter()
        for tt in ones:
            try:
                c_, off, Gq = tt.to_geq(); wts[(Gq.weight, off % 1)] += 1
            except ValueError:
                wts["nonsym"] += 1
        print("   pure theta terms by (weight, offset mod 1):", dict(wts))
        wt = Counter()
        for tt in thetas:
            c_, off, Gq = tt.to_geq(); wt[(Gq.weight, off % 1)] += 1
        print("   modular-part terms:", dict(wt))
        for key in Ekeys:
            wt = Counter()
            for tt in combine(nf[key]):
                c_, off, Gq = tt.to_geq(); wt[(Gq.weight, off % 1)] += 1
            print("   E", key, dict(wt))

def remainder(k):
    """The weight-2 remainder: list of (Theta, Ekey or None); plus the sigma class t."""
    app, thetas, t = build(k)
    terms = []
    for cf, b, c in app:
        terms += [(cf * th_, kind, args) for th_, kind, args in appell_A(b, c, 5)]
    nf = normalize(terms)
    for key, ths in nf.items():
        if key[0] in ("m", "Dm"):
            assert prove_theta_identity(combine(ths)).holds
    rem = [(tt, None) for tt in combine(thetas + nf.get(("1",), []))]
    for key, ths in nf.items():
        if key[0] == "E":
            rem += [(tt, key) for tt in combine(ths)]
    return rem, t
