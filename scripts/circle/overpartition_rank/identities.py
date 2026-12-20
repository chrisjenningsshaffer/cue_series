"""Numerical checks of the structural identities (Section 2 of RESULTS.md).

(I1) O_2(zeta;q) = (1-zeta)/(1+zeta) * (-1 + 2 G_zeta(tau)),
     G_zeta(tau) = P(tau) * sum_n (-1)^n q^{n^2}/(1 - zeta q^{2n}),  P = (-q)_inf/(q)_inf = eta(2tau)/eta(tau)^2,
(I2) G_zeta(tau) = i zeta^{-1/2} q^{-1/4} mu(beta, -tau; 2tau),   zeta = e(beta),
(I3) (1+z)/(1-z) O_1(z;q) = (1+z^2)/(1-z^2) O_2(z^2;q) + 2 z P(tau) (q^2;q^2)^2/((z^2 q^2;q^2)(q^2/z^2;q^2))  ... (as (1-z^2)-free form below)
"""
from zw import *
mp.dps = 30

def Pfun(tau): return eta(2*tau)/eta(tau)**2
def Odirect(d, z, tau, M=60):
    q = e(tau)
    s = mpc(1)
    for n in range(1, M):
        x = q**(d*n)
        s += 2*(1-z)*(1-1/z)*(-1)**n*q**(n*n+d*n)/((1-z*x)*(1-x/z))
    return Pfun(tau)*s
def Asum(zeta, tau, M=60):
    q = e(tau)
    return sum((-1)**n*q**(n*n)/(1-zeta*q**(2*n)) for n in range(-M, M+1))
def G(beta, tau): return Pfun(tau)*Asum(e(beta), tau)

for (beta, tau) in [(mpf(1)/3, mpc(0.1, 0.3)), (mpf(2)/5, mpc(-0.23, 0.17)), (mpf(1)/7, mpc(0.31, 0.12)), (mpf(3)/8, mpc(0.05,0.2))]:
    z = e(beta)
    lhs = Odirect(2, z, tau)
    rhs = (1-z)/(1+z)*(-1+2*G(beta, tau))
    g2 = I*e(-tau/4)*e(-beta/2)*mu(beta, -tau, 2*tau)
    q = e(tau)
    # (I3): O_1 relation
    w = z*z
    theta_term = qp(q**2,q**2)**2/(qp(w*q**2,q**2)*qp(q**2/w,q**2))
    lhs3 = (1+z)/(1-z)*Odirect(1, z, tau)
    rhs3 = (1+w)/(1-w)*Odirect(2, w, tau) + 2*z/(1-w)*Pfun(tau)*theta_term
    print(f"beta={beta}: |I1|={float(abs(lhs-rhs)):.2e}  |I2|={float(abs(G(beta,tau)-g2)):.2e}  |I3|={float(abs(lhs3-rhs3)):.2e}")
