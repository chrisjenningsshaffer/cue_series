"""gamma=1/5:  (q)_oo F = phi(-q^{1/5}) S61(q) + q^{1/5} psi(q^{1/10}) S31(q^{1/2}) + q^{1/5}(q^{1/10};q^{1/5})(q^{2/5};q^{2/5}) S31(-q^{1/2})
S61(q) = (q^6,q^8,q^14;q^14)/(q)_oo ,  S31(q) = (q,q^6,q^7;q^7)/(q^2;q^2)_oo.   x = q^(1/80)."""
from xser import *
import flint
X=80
S.N=X*50
cache={}
def ip(n):
    if n not in cache: cache[n]=inv(poch(X,X,n))
    return cache[n]
F=S()
for n1 in range(0,60):
    for n2 in range(0,90):
        e=16*(4*n1*n1-n1*n2+n2*n2)
        if e>=S.N: continue
        w=S.mono(e)-S.mono(e+X*n1)+S.mono(e+X*(n1+n2))
        F=F+w*(ip(n1)*ip(n2))
lhs=poch(X,X)*F
def pr(facs):  # facs: list (a, m, power, sign) for (sign x^a; x^m)^power
    out=S([1])
    for a,m,pw,sg in facs:
        p=poch(a,m,sign=sg)
        out=out*(p if pw>0 else inv(p))
    return out
phi=pr([(16,16,1,1),(16,16,1,1),(32,32,-1,1)])          # (q^{1/5};q^{1/5})^2/(q^{2/5};q^{2/5})
psi=pr([(16,16,1,1),(8,16,-1,1)])                       # (q^{1/5};q^{1/5})/(q^{1/10};q^{1/5})
tm=pr([(8,16,1,1),(32,32,1,1)])                          # (q^{1/10};q^{1/5})(q^{2/5};q^{2/5})
S61=pr([(6*X,14*X,1,1),(8*X,14*X,1,1),(14*X,14*X,1,1),(X,X,-1,1)])
def S31(sgn):
    # (Q,Q^6,Q^7;Q^7)/(Q^2;Q^2) as series in Q, then Q -> sgn*x^40
    base=pr([(1,7,1,1),(6,7,1,1),(7,7,1,1),(2,2,-1,1)]).coeffs()
    out=[0]*S.N
    for n,v in enumerate(base):
        if 40*n<S.N: out[40*n]=v*(sgn**n)
    return S(out)
rhs=phi*S61+(psi*S31(1)+tm*S31(-1)).shift(16)
print("gamma=1/5 decomposition holds to q^%d:"%(S.N//X), lhs==rhs)
print(" lhs head",[(i,c) for i,c in enumerate(lhs.coeffs()[:200]) if c][:8])
