"""Exact check of the six finite identities (B1)-(B6) of PROOF.md for n <= NMAX.
Polynomials in Q = q^(1/2) (we multiply by a power of Q to clear negative exponents)."""
import flint
NMAX=30
P=flint.fmpz_poly
def mono(e): return P([0]*e+[1])
def qpoch_Q(a, step, n, sign=1):  # prod_{i<n} (1 - sign Q^{a+i step})
    out=P([1])
    for i in range(n): out*= (P([1]) - sign*mono(a+i*step))
    return out
def gauss(N,K):   # [N;K]_{q}, q = Q^2, exact polynomial in Q
    if K<0 or K>N: return P([0])
    num=qpoch_Q(2*(N-K+1),2,K); den=qpoch_Q(2,2,K)
    qq,r=divmod(num,den); assert r==0; return qq
def check(name, terms, rhs, shift):
    """terms: list of (sign, Qexp, N, K); compare sum sign*Q^{Qexp+shift}[N;K] with rhs*Q^shift"""
    tot=P([0])
    for sg,e,N,K in terms:
        assert e+shift>=0
        tot+= sg*mono(e+shift)*gauss(N,K)
    return tot==rhs*mono(shift)
def fl(x,y): return x//y
def sg(k): return 1 if k%2==0 else -1
ok=True
for n in range(0,NMAX+1):
    sh=4*n*n+20
    # (B1) sum_s (-1)^s q^{3s^2+s}[2n;n+2s] = (-q;q)_n
    t=[(sg(s),2*(3*s*s+s),2*n,n+2*s) for s in range(-n,n+1)]
    ok&=check('B1',t,qpoch_Q(2,2,n,-1),sh)
    # (B4) sum_r (-1)^r Q^{r(3r-1)/2}[2n;n+r] = (Q;Q^2)_n
    t=[(sg(r),r*(3*r-1)//2,2*n,n+r) for r in range(-n,n+1)]
    ok&=check('B4',t,qpoch_Q(1,2,n),sh)
    # (B5) sum_r (-1)^{r+ceil(r/2)} Q^{r(3r-1)/2}[2n;n+r] = (-Q;Q^2)_n
    t=[(sg(r-fl(-r,2)),r*(3*r-1)//2,2*n,n+r) for r in range(-n,n+1)]
    ok&=check('B5',t,qpoch_Q(1,2,n,-1),sh)
    # (B2) sum_rho (-1)^{rho+1} Q^{rho(3rho+5)/2}[2n+1;n-rho] = Q^{-1}(Q;Q^2)_{n+1}
    t=[(sg(rho+1),rho*(3*rho+5)//2+1,2*n+1,n-rho) for rho in range(-n-1,n+1)]
    ok&=check('B2',t,qpoch_Q(1,2,n+1),sh)
    # (B3) sum_rho (-1)^{rho+1+floor(rho/2)} Q^{rho(3rho+5)/2}[2n+1;n-rho] = -Q^{-1}(-Q;Q^2)_{n+1}
    t=[(sg(rho+1+fl(rho,2)),rho*(3*rho+5)//2+1,2*n+1,n-rho) for rho in range(-n-1,n+1)]
    ok&=check('B3',t,-qpoch_Q(1,2,n+1,-1),sh)
    # (B6) sum_s (-1)^s q^{3s^2+s}[2n+1;n-2s] = (-q;q)_n
    t=[(sg(s),2*(3*s*s+s),2*n+1,n-2*s) for s in range(-n-1,n+1)]
    ok&=check('B6',t,qpoch_Q(2,2,n,-1),sh)
    if not ok: print("FAIL at n",n); break
print("finite identities (B1)-(B6) hold for all n <=",NMAX,":",ok)
