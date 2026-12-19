"""gamma=1/6 (t = q^(1/6), here x = q^(1/96) for safety):
 (q)_oo F = phi(-q^{1/6}) Ra(-q^{1/2}) + 2 q^{1/6} psi(q^{1/3}) Rc(-q^{1/2}),
 Ra(x) = sum x^{n^2}/(x;x)_{2n},  Rc(x) = sum x^{n^2+n}/(x;x)_{2n+1}  (sums computed directly),
 and the product forms Ra(-Q) = 1/((-Q;Q^2)(Q^4,Q^16;Q^20)), Rc(-Q) = 1/((-Q;Q^2)(Q^2,Q^3;Q^5))."""
from xser import *
X=96
S.N=X*40
cache={}
def ip(n):
    if n not in cache: cache[n]=inv(poch(X,X,n))
    return cache[n]
F=S()
for n1 in range(0,60):
    for n2 in range(0,90):
        # Q_{1/6} = (2/3)n1^2 - n1 n2/3 + n2^2/6 -> x-exp 16*(4n1^2-2n1n2+n2^2)
        e=16*(4*n1*n1-2*n1*n2+n2*n2)
        if e>=S.N: continue
        w=S.mono(e)-S.mono(e+X*n1)+S.mono(e+X*(n1+n2))
        F=F+w*(ip(n1)*ip(n2))
lhs=poch(X,X)*F
h=48  # Q = q^{1/2} = x^48
def sumR(c):  # sum_n (-Q)^{n^2+c n}/((-Q;-Q)_{2n+c})
    out=S()
    for n in range(0,40):
        e=h*(n*n+c*n)
        if e>=S.N: break
        sgn=(-1)**((n*n+c*n)%2)
        # (-Q;-Q)_m = prod_{k=1}^m (1-(-Q)^k)
        m=2*n+c; d=S([1])
        for k in range(1,m+1): d=d*(S([1])-((-1)**k)*S.mono(h*k))
        out=out+sgn*S.mono(e)*inv(d)
    return out
Ra=sumR(0); Rc=sumR(1)
def pr(facs):
    out=S([1])
    for a,m,pw,sg in facs:
        p=poch(a,m,sign=sg); out=out*(p if pw>0 else inv(p))
    return out
phi=pr([(16,16,1,1),(16,16,1,1),(32,32,-1,1)])      # (q^{1/6};q^{1/6})^2/(q^{1/3};q^{1/3})
psi=pr([(64,64,1,1),(32,64,-1,1)])                  # psi(q^{1/3}) = (q^{2/3};q^{2/3})/(q^{1/3};q^{2/3})
rhs=phi*Ra+2*(psi*Rc).shift(16)
print("gamma=1/6 decomposition holds to q^%d:"%(S.N//X), lhs==rhs)
RaP=inv(pr([(h,2*h,1,-1),(4*h,20*h,1,1),(16*h,20*h,1,1)]))
RcP=inv(pr([(h,2*h,1,-1),(2*h,5*h,1,1),(3*h,5*h,1,1)]))
print("Rogers mod 20 product forms:", Ra==RaP, Rc==RcP)
# family agent: (q)_oo F = (-Q;q)_oo [J_{7,15} - q J_{2,15} + 2 q^{2/3} J_{3,15}]
J=lambda a,m: pr([(X*a,X*m,1,1),(X*(m-a),X*m,1,1),(X*m,X*m,1,1)])
fam=poch(h,X,sign=-1)*(J(7,15)-J(2,15).shift(X)+2*J(3,15).shift(64))
print("matches family agent's RHS:", lhs==fam)
