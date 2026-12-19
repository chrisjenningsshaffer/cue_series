"""Exact checks (n <= 30) of the finite identities used for gamma = 1/5 and 1/6 (polynomials in Q = q^(1/2)).
 (B1') sum_s (-1)^s q^{s^2+s}[2n;n+2s] = q^{C(n,2)} (-q;q)_n
 (B2') sum_rho (-1)^{rho+1} Q^{rho(rho+3)/2}[2n+1;n-rho] = (-1)^n Q^{n^2-1} (Q;Q^2)_{n+1}
 (B3') sum_rho (-1)^{rho+1+floor(rho/2)} Q^{rho(rho+3)/2}[2n+1;n-rho] = -Q^{n^2-1} (-Q;Q^2)_{n+1}
 (V)   sum_r (-1)^r Q^r [2n;n+r] = (-1)^n Q^{-n} (Q;Q^2)_n (-Q^2;Q^2)_n
 (W)   sum_rho (-1)^{rho+1} Q^rho [2n+1;n-rho] = (-1)^n Q^{-n-1} (Q;Q^2)_{n+1} (-Q^2;Q^2)_n"""
import flint
P=flint.fmpz_poly
def mono(e): return P([0]*e+[1])
def qp(a,step,n,sign=1):
    out=P([1])
    for i in range(n): out*=(P([1])-sign*mono(a+i*step))
    return out
def gauss(N,K):
    if K<0 or K>N: return P([0])
    qq,r=divmod(qp(2*(N-K+1),2,K),qp(2,2,K)); assert r==0; return qq
def sg(k): return 1 if k%2==0 else -1
ok=True
for n in range(0,31):
    sh=6*n*n+40
    lhs=sum((sg(s)*mono(2*(s*s+s)+sh)*gauss(2*n,n+2*s) for s in range(-n,n+1)),P([0]))
    ok&= lhs==mono(n*(n-1)+sh)*qp(2,2,n,-1)
    lhs=sum((sg(r+1)*mono(r*(r+3)//2+sh)*gauss(2*n+1,n-r) for r in range(-n-1,n+1)),P([0]))
    ok&= lhs==sg(n)*mono(n*n-1+sh)*qp(1,2,n+1)
    lhs=sum((sg(r+1+r//2)*mono(r*(r+3)//2+sh)*gauss(2*n+1,n-r) for r in range(-n-1,n+1)),P([0]))
    ok&= lhs==-mono(n*n-1+sh)*qp(1,2,n+1,-1)
    lhs=sum((sg(r)*mono(r+sh)*gauss(2*n,n+r) for r in range(-n,n+1)),P([0]))
    ok&= lhs==sg(n)*mono(sh-n)*qp(1,2,n)*qp(2,2,n,-1)
    lhs=sum((sg(r+1)*mono(r+sh)*gauss(2*n+1,n-r) for r in range(-n-1,n+1)),P([0]))
    ok&= lhs==sg(n)*mono(sh-n-1)*qp(1,2,n+1)*qp(2,2,n,-1)
    if not ok: print("fail",n); break
print("finite identities for gamma=1/5,1/6 hold for n<=30:",ok)
