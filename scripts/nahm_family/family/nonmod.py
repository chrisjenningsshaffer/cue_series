"""Real-ray asymptotics of F_g = f_{A,(0,0)} - f_{A,(1,0)} + f_{A,(1,1)}, A = A_g, via laplace_generic (Theorem A).

log F_g(e^{-h}) = V/h + kappa log h + log C_F + sum_m D_m h^m.  A weakly holomorphic modular q^c F_g forces D_m = 0
for m >= 2 (Theorem B of KNOT_TAILS.md).  Interval arithmetic (mpmath.iv) with a Krawczyk-certified saddle.
"""
import sys, os
from fractions import Fraction as Fr
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '../../knot_tails'))
import mpmath as mp
from mpmath import iv
import laplace_generic as LG

def A_of(g):
    g = Fr(g); return [[8*g, 4*g-1], [4*g-1, 2*g]]

TERMS = [(1, (0, 0)), (-1, (1, 0)), (1, (1, 1))]

def series_exp(d, M, one, zero):
    """coefficients of exp(sum_{m>=1} d[m-1] h^m) up to h^M."""
    c = [one] + [zero]*M
    for n in range(1, M+1):
        t = zero
        for k in range(1, n+1):
            t += k * d[k-1] * c[n-k]
        c[n] = t / n
    return c

def series_log(c, M, zero):
    """log(c(h)/c0) coefficients D_1..D_M."""
    c0 = c[0]
    a = [x / c0 for x in c]
    D = [zero]*(M+1)
    for n in range(1, M+1):
        t = n * a[n]
        for k in range(1, n):
            t -= k * D[k] * a[n-k]
        D[n] = t / n
    return D[1:]

def analyse(g, M=4, dps=40, interval=True):
    A = A_of(g)
    D0 = LG.Datum(A=A, B=[0, 0], W=[[1, 0], [0, 1]], E=[1, 1], s=0, name=f"g={g}")
    lam = LG.solve_saddle_mp(D0, None, dps)
    if interval:
        ok, box = LG.krawczyk(D0, lam, dps=dps)
        assert ok, "Krawczyk failed"
        ctx = LG.Ctx(True, dps); lamc = box
    else:
        ctx = LG.Ctx(False, dps); lamc = lam
    one, zero = ctx.num(1), ctx.num(0)
    m = ctx.m
    tot = [zero]*(M+1)
    res0 = None
    for s, b in TERMS:
        D = LG.Datum(A=A, B=list(b), W=[[1, 0], [0, 1]], E=[1, 1], s=0)
        r = LG.expansion(D, lamc, ctx, M)
        if res0 is None: res0 = r
        w = m.exp(-(ctx.num(b[0])*lamc[0] + ctx.num(b[1])*lamc[1]))   # C_b / C_0
        c = series_exp(r['d'], M, one, zero)
        for i in range(M+1):
            tot[i] += s * w * c[i]
    Dm = series_log(tot, M, zero)
    Q = [m.exp(-l) for l in lamc]
    return dict(Q=Q, V=res0['V'], C=res0['C']*tot[0], lead=tot[0], D=Dm, ceff=res0['V']*6/m.pi**2)

if __name__ == "__main__":
    M = int(sys.argv[1]) if len(sys.argv) > 1 else 4
    gs = [Fr(1, n) for n in range(1, 8)] + [Fr(2,3), Fr(3,4), Fr(3,2), Fr(2), Fr(2,5), Fr(3,5), Fr(2,7), Fr(3,7)]
    for g in gs:
        r = analyse(g, M, interval=True)
        f = lambda z: mp.nstr(mp.mpf(z.mid), 18) + f" (+-{mp.nstr(mp.mpf(z.delta)/2, 2)})"
        print(f"g = {g}: Q = ({mp.nstr(mp.mpf(r['Q'][0].mid),12)}, {mp.nstr(mp.mpf(r['Q'][1].mid),12)}), c_eff = 6V/pi^2 = {f(r['ceff'])}")
        print("    1 - Q1 + Q1 Q2 =", f(r['lead']), "  D_1 =", f(r['D'][0]))
        for k in range(2, M+1):
            z = r['D'][k-1]
            excl = (z.a > 0) or (z.b < 0)
            print(f"    D_{k} = {f(z)}  {'nonzero (certified)' if excl else 'contains 0'}")
