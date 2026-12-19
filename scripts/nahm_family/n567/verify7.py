"""gamma=1/7.  x = q^(1/112).
(a) (q)_oo F = phi(-q^{1/7}) * JS(q) + 2 q^{1/16} T3 / (q;q^2)_oo,  JS = sum q^{2m^2}/(q)_{2m},  T3 = sum_{mu=3 (8)} q^{mu^2/112}
(b) D1: sum_{L,s} (-1)^s q^{C(L+1,2) - s^2 + s}/((q)_{L-2s}(q)_{L+2s}) = JS(q)
(c) D2: sum_{l>=0} sum_{rho=-l-1}^{l} (-1)^{l+rho+1} q^{l^2/2+l+(rho-rho^2)/4} /((q)_{l-rho}(q)_{l+rho+1}) * [T-class weights]  (see PROOF.md)
"""
from xser import *
X=112
S.N=X*30
cache={}
def ip(n):
    if n not in cache: cache[n]=inv(poch(X,X,n))
    return cache[n]
F=S()
for n1 in range(0,40):
    for n2 in range(0,60):
        # Q_{1/7} = (4n1^2-3n1n2+n2^2)/7 -> x-exp 16*(...)
        e=16*(4*n1*n1-3*n1*n2+n2*n2)
        if e>=S.N: continue
        w=S.mono(e)-S.mono(e+X*n1)+S.mono(e+X*(n1+n2))
        F=F+w*(ip(n1)*ip(n2))
lhs=poch(X,X)*F
JS=S()
for m in range(0,30):
    e=X*2*m*m
    if e>=S.N: break
    JS=JS+S.mono(e)*ip(2*m)
phi=S()
for k in range(-40,41):
    if 16*k*k<S.N: phi=phi+(-1)**(k%2)*S.mono(16*k*k)
T3x=S()   # q^{1/16} T3 = sum_{mu=3 mod 8} q^{(mu^2+7)/112}
for mu in range(-300,301):
    if mu%8==3 and mu*mu+7<S.N: T3x=T3x+S.mono(mu*mu+7)
oddp=inv(poch(X,2*X))  # 1/(q;q^2)
rhs=phi*JS+2*(T3x*oddp)
print("gamma=1/7 decomposition (a) holds to q^%d:"%(S.N//X), lhs==rhs)
D1=S()
for L in range(0,40):
    for s in range(-L,L+1):
        if L-2*s<0 or L+2*s<0: continue
        e=X*(L*(L+1)//2 - s*s + s)
        if 0<=e<S.N: D1=D1+(-1)**(s%2)*S.mono(e)*ip(L-2*s)*ip(L+2*s)
print("D1 = Jackson-Slater:", D1==JS)
# D2: split by class: T1 if l+floor(rho/2) even (weight for T1), T3 otherwise; check T1-part = 0 and T3-part = q^{-1/2}/(q;q^2) (times 2 q^{9/16} overall)
P1=S(); P3=S()
off=56  # add q^{1/2} to keep exponents >= 0 : x^{56}
for l in range(0,40):
    for rho in range(-l-1,l+1):
        e4=2*l*l+4*l+rho-rho*rho   # 4*(l^2/2+l+(rho-rho^2)/4)
        e=28*e4+off
        if e>=S.N: continue
        assert e>=0
        term=(-1)**((l+rho+1)%2)*S.mono(e)*ip(l-rho)*ip(l+rho+1)
        if (l+rho//2)%2==0: P1=P1+term
        else: P3=P3+term
print("D2: T1-class sum = 0:", P1==S(), "  T3-class sum = q^{-1/2}/(q;q^2):", P3==oddp)
