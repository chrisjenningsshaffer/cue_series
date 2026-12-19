"""Pretzel tails P(2k+1, 2u+1, 2) (Osburn-Storzer (5.4)): saddle, V, C, d_1, d_2 with interval enclosures
(Krawczyk-certified saddle), and the Bloch element xi = -sum_j e_j [z_j] at all complex embeddings of the saddle
field (found by findpoly/PSLQ at high precision: numerical, not certified).
Usage: .venv/bin/python scripts/knot_tails/pretzel_table.py k u [k u ...]
"""

import sys

sys.path.insert(0, __import__("os").path.dirname(__file__))
import mpmath as mp
from laplace_generic import pretzel, run, solve_saddle_mp


def bloch_wigner(z):
    return mp.im(mp.polylog(2, z)) + mp.arg(1 - z) * mp.log(abs(z))


def field_and_bloch(D, dps=400, maxdeg=15):
    lam = solve_saddle_mp(D, dps=dps)
    mp.mp.dps = dps
    xs = [mp.exp(-l) for l in lam]
    # primitive element candidates: x_0, then x_0 + x_1, ...
    for cand in [xs[0], xs[0] + xs[-1], xs[0] + 2 * xs[-1]]:
        poly = None
        for deg in range(1, maxdeg + 1):
            poly = mp.findpoly(cand, deg, maxcoeff=10**14)
            if poly:
                break
        if not poly:
            continue
        d = len(poly) - 1
        basis = [cand**m for m in range(d)]
        reps = []
        ok = True
        for x in xs:
            rel = mp.pslq([x] + basis, maxcoeff=10**30, maxsteps=10**6)
            if not rel or rel[0] == 0:
                ok = False
                break
            reps.append([mp.mpf(-c) / rel[0] for c in rel[1:]])
        if not ok:
            continue
        roots = mp.polyroots(poly, maxsteps=400, extraprec=2 * dps)
        out = []
        for r in roots:
            xr = [sum(c * r**m for m, c in enumerate(rep)) for rep in reps]
            zr = [mp.fprod(xr[i] ** w[i] for i in range(D.N)) for w in D.W]
            Dxi = -sum(e * bloch_wigner(z) for z, e in zip(zr, D.E))
            # residual of the saddle equations prod_k x_k^{A_ik} = prod_j (1-z_j)^{e_j w_ji}
            res = max(
                abs(
                    mp.fprod(xr[k] ** int(D.A[i][k]) for k in range(D.N))
                    - mp.fprod((1 - z) ** (e * w[i]) for z, e, w in zip(zr, D.E, D.W))
                )
                for i in range(D.N)
            )
            out.append((r, Dxi, res))
        return poly, out
    return None, []


if __name__ == "__main__":
    args = [int(a) for a in sys.argv[1:]] or [1, 1, 1, 2, 2, 2, 1, 3]
    for k, u in zip(args[::2], args[1::2]):
        D = pretzel(k, u)
        r = run(D, order=2, dps=40, interval=True, verbose=False)
        f = lambda z: f"[{mp.nstr(float(z.a), 16)}, {mp.nstr(float(z.b), 16)}]"
        print(
            f"== {D.name}: N={D.N}, sigma={D.sigma}, kappa={r['kappa']}, saddle certified={r['certified_saddle']}"
        )
        print(
            "   V  in", f(r["V"]), "  V/pi^2 ~", mp.nstr(float(r["V"].a) / mp.pi**2, 12)
        )
        print("   C  in", f(r["C"]))
        print("   d1 in", f(r["d"][0]))
        print("   d2 in", f(r["d"][1]), " nonzero:", r["d"][1].a > 0 or r["d"][1].b < 0)
        poly, out = field_and_bloch(D)
        if poly is None:
            print("   field: not found")
            continue
        print(
            "   minimal polynomial of primitive element (degree %d):" % (len(poly) - 1),
            poly,
        )
        for root, Dxi, res in out:
            if abs(mp.im(root)) > 1e-30:
                print(
                    "     complex embedding: root",
                    mp.nstr(root, 12),
                    " D(xi) =",
                    mp.nstr(Dxi, 20),
                    " saddle-eq residual",
                    mp.nstr(res, 3),
                )
            else:
                print(
                    "     real embedding:    root",
                    mp.nstr(mp.re(root), 12),
                    " D(xi) =",
                    mp.nstr(mp.re(Dxi), 5),
                    " residual",
                    mp.nstr(res, 3),
                )
        sys.stdout.flush()
