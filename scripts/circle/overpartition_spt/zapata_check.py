"""Check Zapata Rolon's constants delta_r (arXiv:1402.0398, Thm 1.3(ii)) for even r:
   Mbar_r^+(N) - Nbar_r^+(N) ~ delta_r N^{r/2-3/2} e^{pi sqrt N},
   delta_r = r! pi^{1-r} 2^{r-7/2} [zeta(r-2)(1-2^{3-r}) + zeta(r-1)(1-2^{2-r})/2].
Moment generating functions (even k), from the Lambert-series forms of the rank/crank GFs:
   sum Nbar_k(n) q^n = -4 Pbar sum_{n>=1} (-1)^n q^{n^2} (1-q^n)/(1+q^n) sum_{m>=1} m^k q^{mn}
   sum Mbar_k(n) q^n = -2 Pbar sum_{n>=1} (-1)^n q^{n(n-1)/2} (1-q^n) sum_{m>=1} m^k q^{mn}
"""
import mpmath as mp
from series import pbar, mul, spt_family
N = 1500
P = pbar(N)
def lam(k, rank):
    s = [0] * (N + 1)
    n = 1
    while True:
        e0 = n * n if rank else n * (n - 1) // 2
        if e0 + n > N: break
        base = [0] * (N + 1)  # q^{e0} (1-q^n) [/(1+q^n)] sum m^k q^{mn}
        for m in range(1, (N - e0) // n + 1):
            base[e0 + m * n] += m ** k
        b2 = list(base)
        for i in range(N, n - 1, -1):
            b2[i] -= base[i - n]
        if rank:
            for i in range(n, N + 1):
                b2[i] -= b2[i - n]
        for i in range(N + 1):
            s[i] += (-1) ** n * b2[i]
        n += 1
    return mul(P, s, N)
fam = spt_family(N)
for k in [2, 4, 6]:
    Nk = [-4 * x for x in lam(k, True)]
    Mk = [-2 * x for x in lam(k, False)]
    if k == 2:
        assert all((Mk[n] - Nk[n]) // 2 == fam["sptbar"][n] and (Mk[n]-Nk[n]) % 2 == 0 for n in range(1, N + 1))
    d = mp.factorial(k) * mp.pi ** (1 - k) * mp.mpf(2) ** (k - 3.5) * (
        (mp.zeta(k - 2) * (1 - mp.mpf(2) ** (3 - k)) if k != 3 else mp.log(2)) +
        (mp.zeta(k - 1) * (1 - mp.mpf(2) ** (2 - k)) if k != 2 else mp.log(2)) / 2)
    for n in [500, 1500]:
        diff = mp.mpf(Mk[n] - Nk[n]) / 2   # positive moments are half the full even moments
        ratio = diff / (mp.mpf(n) ** (k / 2 - 1.5) * mp.e ** (mp.pi * mp.sqrt(n)))
        print("r=%d n=%d  (M^+ - N^+)/(N^{r/2-3/2}e^{pi sqrt N}) = %s   delta_r(ZR) = %s" % (k, n, mp.nstr(ratio, 8), mp.nstr(d, 8)))

print("part (i): Mbar_r^+ ~ gamma_r N^{r/2-1} e^{pi sqrt N}, gamma_r = r! zeta(r)(1-2^{1-r}) pi^{-r} 2^{r-3}")
for k in [2, 4, 6]:
    Nk = [-4 * x for x in lam(k, True)]
    Mk = [-2 * x for x in lam(k, False)]
    g = mp.factorial(k) * mp.zeta(k) * (1 - mp.mpf(2) ** (1 - k)) * mp.pi ** (-k) * mp.mpf(2) ** (k - 3)
    for n in [500, 1500]:
        sc = mp.mpf(n) ** (k / 2 - 1) * mp.e ** (mp.pi * mp.sqrt(n))
        print("r=%d n=%d  M^+/scale = %s  N^+/scale = %s  gamma_r = %s" % (k, n, mp.nstr(Mk[n] / 2 / sc, 8), mp.nstr(Nk[n] / 2 / sc, 8), mp.nstr(g, 8)))
