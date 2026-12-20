"""Compare [q^n] G_zeta (exact, from data_mod.json) with partial sums of the circle-method series
sum_{k<=K} sum_h sum_j C_j(h,k) e(-nh/k) (2pi/k)(m_j/n)^{1/4} I_{1/2}(4 pi sqrt(m_j n)/k)."""
import json, sys, time
from circle import *
from fractions import Fraction as Fr
mp.dps = 50
D = json.load(open("data_mod.json"))

def aG_exact(a, c, n):
    zeta = e(Fr(a, c))
    row = [int(x) for x in D[str(c)][n]]
    S = sum(row[j] * zeta ** j for j in range(c))   # [q^n] O_2(zeta)
    return ((1 + zeta) / (1 - zeta) * S + (1 if n == 0 else 0)) / 2

if __name__ == "__main__":
    a, c = int(sys.argv[1]), int(sys.argv[2])
    ns = [int(x) for x in sys.argv[3].split(",")]
    Ks = [int(x) for x in sys.argv[4].split(",")]
    beta = Fr(a, c)
    cache = {}
    for n in ns:
        ex = aG_exact(a, c, n)
        s = mpc(0); out = []
        kk = 0
        for K in Ks:
            while kk < K:
                kk += 1
                s += kth_term(beta, kk, n, cache)
            out.append(s - ex)
        print(f"a/c={a}/{c} n={n} exact={mpm.nstr(ex, 15)}  errors(K={Ks}): " + ", ".join(mpm.nstr(x, 4) for x in out), flush=True)
