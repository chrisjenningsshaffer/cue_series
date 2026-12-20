# Zwegers-type functions with mpmath, for numerical checks of 1706.00521
from mpmath import mp, mpf, mpc, exp, pi, sqrt, erf, erfc, im, re, floor, fabs, log
mp.dps = 40
I = mpc(0,1)
def e(x): return exp(2*pi*I*x)
def qp(a, Q, tol=None):
    p = mpc(1); k=0
    t = mpc(1)
    while True:
        term = a*t
        p *= (1-term)
        if k>5 and fabs(term) < mpf(10)**(-mp.dps-5): break
        t *= Q; k+=1
        if k>2000000: raise RuntimeError
    return p
def theta(z, tau):
    q = e(tau)
    return -I*e(tau/8)*exp(-pi*I*z)*qp(e(z),q)*qp(q/e(z),q)*qp(q,q)
def mu(u, v, tau, M=None):
    q = e(tau)
    y = im(tau)
    if M is None: M = int(sqrt(mp.dps*2.3/(pi*y)))+15
    s = mpc(0)
    for n in range(-M, M+1):
        s += (-1)**n*exp(pi*I*n*(n+1)*tau+2*pi*I*n*v)/(1-exp(2*pi*I*n*tau+2*pi*I*u))
    return exp(pi*I*u)/theta(v,tau)*s
def E(x): return erf(sqrt(pi)*x)
def R(u, tau, M=None):
    y = im(tau); a = im(u)/y
    if M is None: M = int(sqrt(mp.dps*2.3/(pi*y)))+int(abs(a))+15
    s = mpc(0)
    for k in range(-M, M):
        nu = mpf(k)+mpf(1)/2
        x = (nu+a)*sqrt(2*y)
        sg = 1 if nu>0 else -1
        if (x>0) == (sg>0):
            w = sg*erfc(sqrt(pi)*abs(x))
        else:
            w = sg - E(x)
        s += w*(-1)**k*exp(-pi*I*nu**2*tau-2*pi*I*nu*u)
    return s
def mut(u,v,tau): return mu(u,v,tau)+I/2*R(u-v,tau)
def eta(tau):
    q=e(tau); return e(tau/24)*qp(q,q)
def klein(a1,a2,tau):
    q=e(tau); zeta=e(a1*tau+a2)
    B2=a1**2-a1+mpf(1)/6
    return -e(tau*(B2/2-mpf(1)/12))*exp(pi*I*a2*(a1-1))*qp(zeta,q)*qp(q/zeta,q)/qp(q,q)**2
def fNr(N,rho,tau):
    q=e(tau); Q=q**N
    return e(tau*mpf((N-2*rho)**2)/(8*N))*qp(q**rho,Q)*qp(q**(N-rho),Q)*qp(Q,Q)
