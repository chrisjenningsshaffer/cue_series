"""Verify the transformation law of G_zeta at the cusp h/k (Lemma 3 of RESULTS.md):
  (a) exact identity G = K (i z2)^{-1/2} X^{-alpha0^2/2} mutilde(u0,v0;T') + G_R  (to working precision);
  (b) the principal part: |G - sum_j C_j z^{-1/2} e^{2 pi m_j/(kz)}| stays bounded as z -> 0 (Re(1/z) = k fixed),
      while the principal terms grow.
"""
import sys
from circle import *
import zw
from fractions import Fraction as Fr
mp.dps = 30; zw.mp.dps = 30

def Gdirect(beta, tau, M=None):
    q = zw.e(tau)
    if M is None: M = int(sqrt(mpf(80)/(2*pi*mpm.im(tau))))+10
    A = sum((-1)**n*q**(n*n)/(1-e(beta)*q**(2*n)) for n in range(-M, M+1))
    return zw.eta(2*tau)/zw.eta(tau)**2*A

def check(beta, h, k, z):
    terms, inf = principal_part(beta, h, k)
    g, h2, k2, h2p = inf['g'], inf['h2'], inf['k2'], inf['h2p']
    tau = (h + I*z)/k
    z2 = 2*z/g
    T = 2*tau
    Tp = (h2p + I/z2)/k2
    u0 = fm(inf['au0'])*Tp + fm(inf['bu0']); v0 = fm(inf['av0'])*Tp + fm(inf['bv0'])
    a0 = inf['alpha0']
    K = e(inf['K0ph'] + inf['redph'])*inf['sign']
    Xpre = exp(2*pi*I*(-fm(a0)**2/2)*Tp)
    exact = K*(I*z2)**(-mpf(1)/2)*Xpre*zw.mut(u0, v0, Tp) + e(-beta/2)*exp(-pi*I*T/4)*zw.R(fm(beta)+T/2, T)/2
    Gd = Gdirect(beta, tau)
    main = sum(Cc*z**(-mpf(1)/2)*exp(2*pi*fm(m)/(k*z)) for (m, Cc) in terms)
    return Gd, exact, main, terms

if __name__ == "__main__":
    # (a) the exact identity at one point of each Ford circle (direct q-series needs moderate Im tau, so t is small)
    mp.dps = 25; zw.mp.dps = 25
    worst = 0
    for beta in (Fr(1,3), Fr(2,5), Fr(1,4), Fr(1,7), Fr(5,6)):
        for (h,k) in [(0,1),(1,2),(1,3),(2,3),(1,4),(3,4),(2,5),(1,6),(5,6),(3,7),(1,8),(4,9),(3,10)]:
            z = 1/mpc(k, 1.3*k)
            Gd, ex, main, terms = check(beta, h, k, z)
            rel = abs(Gd-ex)/max(abs(Gd), 1)
            worst = max(worst, rel)
            print(f"beta={beta} h/k={h}/{k}: |G - transformed|/max(|G|,1) = {float(rel):.1e}; principal m = {[str(m) for m,_ in terms]}", flush=True)
    print("max relative discrepancy:", float(worst))
