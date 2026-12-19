import sympy as sp
Q=sp.symbols('Q'); q=Q**2
def qbin(n,k):
    if k<0 or k>n: return sp.Integer(0)
    return sp.cancel(sp.prod([1-q**(n-i) for i in range(k)])/sp.prod([1-q**(i+1) for i in range(k)]))
m1=sp.Integer(-1)
print("V_L = sum_r (-1)^r Q^r [2L;L+r]")
for L in range(0,6):
    P=sum(m1**r*Q**r*qbin(2*L,L+r) for r in range(-L,L+1)); print(L,sp.factor(sp.expand(P*Q**L)))
print("W_l = sum_rho (-1)^(rho+1) Q^rho [2l+1;l-rho]")
for l in range(0,6):
    P=sum(m1**(rho+1)*Q**rho*qbin(2*l+1,l-rho) for rho in range(-l-1,l+1)); print(l,sp.factor(sp.expand(P*Q**(l+1))))
