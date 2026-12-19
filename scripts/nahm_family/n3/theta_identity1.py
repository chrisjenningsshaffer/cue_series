"""Step 4 for identity (1): the theta-function identity, proved by the valence formula
(cue_series.mock.prove_theta_identity).  Variable t = q^(1/6).

 (t^2;t^2)^2/(t^4;t^4) * Y0(t^6) + t^2 (t^2;t^2)/(t;t^2) * P(-t^3) + t^2 (t;t^2)(t^4;t^4) * P(t^3)
   = j(t^60;t^126) - t^6 j(t^24;t^126) + 2 t^8 j(t^18;t^126)
with Y0(q) = J_2 J_14^3/(J_1 J_{2,14} J_{3,14} J_{4,14}),  P(Q) = J_2 J_{4,28} J_{5,14}/(J_1 J_4 J_28).
"""
import sys, time
from fractions import Fraction
from cue_series.mock import Theta, Mono, prove_theta_identity, theta_const
def poch(a, m, power=1):
    """(t^a; t^m)_oo^power, 0 < a <= m"""
    assert 0 < a <= m
    E=[0]*m
    E[a % m]+=power
    return Theta.make(1,0,m,E)
def J(m): return poch(m,m)
def Jam(a,m): return poch(a,m)*poch(m-a,m)*poch(m,m)
def scale(th, k):
    """f(t) -> f(t^k)"""
    M=th.M*k; E=[0]*M
    for i,x in enumerate(th.E): E[(i*k)%M]+=x  # residue i mod M -> ik mod kM
    return Theta.make(th.c, th.e*k, M, E)
def neg_poch(a,m):  # (-t^a;t^m) = (t^{2a};t^{2m})/(t^a;t^m)
    return poch(2*a,2*m)/poch(a,m)
# building blocks in variable Q (then scaled)
Y0 = J(2)*J(14)**3/(J(1)*Jam(2,14)*Jam(3,14)*Jam(4,14))
P  = J(2)*Jam(4,28)*Jam(5,14)/(J(1)*J(4)*J(28))
# P(-Q) = (Q^4,Q^24;Q^28)(-Q^5,-Q^9;Q^14)(Q^14;Q^14)/((-Q;Q^2)(Q^4;Q^4))
Pm = poch(4,28)*poch(24,28)*neg_poch(5,14)*neg_poch(9,14)*poch(14,14)/(neg_poch(1,2)*poch(4,4))
phi = poch(2,2)**2/poch(4,4)                 # phi(-q^{1/3}) in t
A  = Theta.make(1,2,1,[0])*poch(2,2)/poch(1,2)  # t^2 (t^2;t^2)/(t;t^2)
B  = Theta.make(1,2,1,[0])*poch(1,2)*poch(4,4)  # t^2 (t;t^2)(t^4;t^4)
lhs_terms=[phi*scale(Y0,6), A*scale(Pm,3), B*scale(P,3)]
rhs_terms=[Jam(60,126), Theta.make(-1,6,1,[0])*Jam(24,126), Theta.make(2,8,1,[0])*Jam(18,126)]
if __name__=="__main__":
    # quick series check first
    prec=400
    tot=None
    for th in lhs_terms+[x*(-1) for x in rhs_terms]:
        s=th.series(prec); tot=s if tot is None else tot+s
    print("series check to t^%d:"%prec, tot.is_zero())
    t0=time.time()
    res=prove_theta_identity(lhs_terms+[x*(-1) for x in rhs_terms])
    print("valence-formula proof:", res.holds, res.reason, res.detail, "%.1fs"%(time.time()-t0))
