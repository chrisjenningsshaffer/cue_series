"""Size of the non-principal remainder on the Farey arcs (Lemma 5 check):
E(z) = G(tau) - sum_j C_j z^{-1/2} e^{2 pi m_j/(kz)},  tau = h/k + i/N^2 + phi,  z = k/N^2 - i k phi, |phi| <= 1/(kN).
Prints max over sampled points of |E| |z|^{1/2} and of |E|.
G(tau) is evaluated from the exact transformation identity (checked to 1e-30 in transform_verify.py), since the
direct q-series loses all digits to cancellation in P(tau)*A(tau) when Im(tau) = 1/N^2 is small."""
import circle
import sys
from fractions import Fraction as Fr
from math import gcd
import mpmath as mpm
from mpmath import mp, mpf, mpc, pi, sqrt, exp
import zw
from fast import principal_fast, fm, e
mp.dps = 20; zw.mp.dps = 20
I = mpc(0, 1)

def Gdirect(beta, tau):
    q = zw.e(tau)
    M = int(sqrt(mpf(60) / (2 * pi * mpm.im(tau)))) + 10
    A = sum((-1) ** n * q ** (n * n) / (1 - e(beta) * q ** (2 * n)) for n in range(-M, M + 1))
    return zw.eta(2 * tau) / zw.eta(tau) ** 2 * A

def Gtrans(beta, h, k, z):
    _, inf = circle.principal_part(beta, h, k)
    g, k2, h2p = inf['g'], inf['k2'], inf['h2p']
    z2 = 2 * z / g; T = 2 * (h + I * z) / k
    Tp = (h2p + I / z2) / k2
    u0 = fm(inf['au0']) * Tp + fm(inf['bu0']); v0 = fm(inf['av0']) * Tp + fm(inf['bv0'])
    K = circle.e(inf['K0ph'] + inf['redph']) * inf['sign']
    Xpre = exp(2 * pi * I * (-fm(inf['alpha0']) ** 2 / 2) * Tp)
    return K * (I * z2) ** (-mpf(1) / 2) * Xpre * zw.mut(u0, v0, Tp) + e(-beta / 2) * exp(-pi * I * T / 4) * zw.R(fm(beta) + T / 2, T) / 2

if __name__ == "__main__":
    for beta in (Fr(1, 3), Fr(1, 5), Fr(2, 5), Fr(1, 4)):
        for N in (6, 12, 24, 40):
            worst_scaled = 0; worst = 0; arg = None
            for k in range(1, N + 1):
                for h in range(k):
                    if gcd(h, k) != 1: continue
                    terms = principal_fast(beta, h, k)
                    mmax = max([float(m) for (m, _) in terms] + [0])
                    mp.dps = zw.mp.dps = 25 + int(2 * 3.1416 * mmax * N * N / (k * k * 2.3))
                    terms = principal_fast(beta, h, k)
                    for t in (-1, 0, 1):
                        phi = mpf(t) / (k * N)
                        z = mpf(k) / N ** 2 - I * k * phi
                        tau = (h + I * z) / k
                        G = Gtrans(beta, h, k, z)
                        main = sum(C * z ** (-mpf(1) / 2) * exp(2 * pi * fm(m) / (k * z)) for (m, C) in terms)
                        E = abs(G - main)
                        if E * abs(z) ** 0.5 > worst_scaled: worst_scaled = E * abs(z) ** 0.5; arg = (h, k, t)
                        worst = max(worst, E)
            print(f"beta={beta} N={N}: max|E| = {float(worst):.3g}, max|E||z|^(1/2) = {float(worst_scaled):.3g} at (h,k,t)={arg}", flush=True)
