"""Checks for the proof of Lemma 2 (finite identities (B1)-(B6)) in PROOF.md.

(1) GR (II.11) and (II.10) in the terminating cases used.
(2) s1(n) = 3phi2(q^-n, q^n, 0; q^(1/2), -q^(1/2); q, q) = (-1)^(n/2) q^(n^2/4) [n even], 0 [n odd]
    and U(n) = 3phi2(q^-n, q^(n+1), 0; -q, -q^(3/2); q, q) = closed forms in PROOF.md.
(3) Bailey inversion of beta reproduces the alphas.
Work with t = q^(1/2) as the variable (so q = t^2)."""
import sympy as sp
t=sp.symbols('t'); q=t**2
def P(a,n,base=None):
    b=q if base is None else base
    return sp.prod([1-a*b**i for i in range(n)])
ok=True
for n in range(0,11):
    # (II.11): sum_k (a,b)_k q^{k(k+1)/2}/((q)_k (abq;q^2)_k) = (aq,bq;q^2)/(q,abq;q^2) with a=q^-n, b=q^n
    lhs=sum(P(q**-n,k)*P(q**n,k)*q**(k*(k+1)//2)/(P(q,k)*P(q,k,q**2)) for k in range(n+1))
    rhs= (0 if n%2 else (-1)**(n//2)*q**(-(n*n)//4))
    r1=sp.simplify(lhs-rhs)==0; ok&=r1
    if not r1: print('II.11 fail',n)
    # s1
    s1=sum(P(q**-n,k)*P(q**n,k)*q**k/(P(q,k)*P(q,k,q**2)) for k in range(n+1))
    r2=sp.simplify(s1-(0 if n%2 else (-1)**(n//2)*q**((n*n)//4)))==0; ok&=r2
    if not r2: print('s1 fail',n)
    # (II.10): sum_k (b,q/b)_k (-1)^k q^{C(k,2)} (-c)^k /((q,c,-q)_k) = (cq/b, bc; q^2)_oo/(c;q)_oo, b=q^-n, c=-q^{3/2}
    c=-t**3
    lhs=sum(P(q**-n,k)*P(q**(n+1),k)*sp.Integer(-1)**k*q**(k*(k-1)//2)*(t**3)**k/(P(q,k)*P(c,k)*P(-q,k)) for k in range(n+1))
    m=n//2
    if n%2==0: V=t**(-2*m*m+m)*(1+t)/(1+t**(4*m+1))
    else:      V=t**(-2*m*m-m)*(1+t)/(1+t**(4*m+3))
    r3=sp.simplify(lhs-V)==0; ok&=r3
    if not r3: print('II.10 fail',n, sp.factor(lhs), sp.factor(V))
    # U(n) = V(1/q)
    U=sum(P(q**-n,k)*P(q**(n+1),k)*q**k/(P(q,k)*P(-q,k)*P(-t**3,k)) for k in range(n+1))
    r4=sp.simplify(U-V.subs(t,1/t))==0; ok&=r4
    if not r4: print('U fail',n)
print("GR (II.10),(II.11) instances, s1, U closed forms (n<=10):",ok)
# (3) Bailey inversion: alpha_n = (1-a q^{2n}) sum_j (aq)_{n+j-1} (-1)^{n-j} q^{C(n-j,2)} beta_j/(q)_{n-j}
def invert(beta,a,n):
    if n==0: return beta(0)
    return sp.simplify((1-a*q**(2*n))*sum(P(a*q,n+j-1)*sp.Integer(-1)**(n-j)*q**((n-j)*(n-j-1)//2)*beta(j)/P(q,n-j) for j in range(n+1)))
ok2=True
b1=lambda j: sp.Integer(1)/(P(q,j)*P(q,j,q**2))
for n in range(0,9):
    al=invert(b1,1,n)
    if n==0: ex=1
    elif n%2: ex=0
    else:
        s=n//2; ex=(-1)**s*q**(3*s*s)*(q**s+q**(-s))
    rr=sp.simplify(al-ex)==0; ok2&=rr
    if not rr: print('B1 inv fail',n,al,ex)
b2=lambda j: t**-1*P(t,j+1)/P(q,2*j+1)   # beta for (B2), relative to a=q
for n in range(0,8):
    al=invert(b2,q,n)
    cr=lambda r: sp.Integer(-1)**(r+1)*t**(r*(3*r+5)//2)
    ex=(cr(n)+cr(-1-n))/(1-q)
    rr=sp.simplify(al-ex)==0; ok2&=rr
    if not rr: print('B2 inv fail',n,sp.factor(al),sp.factor(ex))
print("Bailey inversions for (B1),(B2) reproduce the alphas (n<=8):",ok2)
