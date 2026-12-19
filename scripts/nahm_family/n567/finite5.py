import sympy as sp
t=sp.symbols('t'); q=t**4   # t=q^(1/4)
def qbin(n,k):
    if k<0 or k>n: return sp.Integer(0)
    return sp.cancel(sp.prod([1-q**(n-i) for i in range(k)])/sp.prod([1-q**(i+1) for i in range(k)]))
m1=sp.Integer(-1)
print("C1-type: sum_s (-1)^s q^{s^2+s}[2L;L+2s]")
for L in range(0,6):
    P=sum(m1**s*q**(s*s+s)*qbin(2*L,L+2*s) for s in range(-L,L+1)); print(L,sp.factor(P))
for name in ('+','-'):
    print("half",name,": sum_rho (-1)^{rho+1}(-1)^{floor(rho/2)?} q^{rho(rho+3)/4}[2l+1;l-rho]")
    for l in range(0,6):
        P=0
        for rho in range(-l-1,l+1):
            sg=m1**(rho+1)*(m1**(rho//2) if name=='-' else 1)
            P+=sg*t**(rho*(rho+3))*qbin(2*l+1,l-rho)
        print(l,sp.factor(sp.expand(P)))
