"""Step 4 for identity (2): theta-function identity, valence formula.  t = q^(1/6).
 (t^2;t^2)/(t;t^2) P2(-t^3) + (t;t^2)(t^4;t^4) P2(t^3) + t^4 (t^2;t^2)^2/(t^4;t^4) C3(t^6)
   = 2 j(t^54;t^126) + t^4 j(t^30;t^126) + t^10 j(t^12;t^126)
P2(Q) = J_2 J_{1,14} J_{12,28}/(J_1 J_4 J_28)  (Slater (118)),  C3(q) = J_2 J_14^3/(J_1 J_{2,14} J_{5,14} J_{6,14})  (Slater (82)).
"""
import time
from cue_series.mock import Theta, prove_theta_identity
from theta_identity1 import poch, J, Jam, scale, neg_poch
P2 = J(2)*Jam(1,14)*Jam(12,28)/(J(1)*J(4)*J(28))
P2m = neg_poch(1,14)*neg_poch(13,14)*poch(14,14)*poch(12,28)*poch(16,28)/(neg_poch(1,2)*poch(4,4))
C3 = J(2)*J(14)**3/(J(1)*Jam(2,14)*Jam(5,14)*Jam(6,14))
A = poch(2,2)/poch(1,2)
B = poch(1,2)*poch(4,4)
Cc = Theta.make(1,4,1,[0])*poch(2,2)**2/poch(4,4)
lhs_terms=[A*scale(P2m,3), B*scale(P2,3), Cc*scale(C3,6)]
rhs_terms=[Jam(54,126)*2, Theta.make(1,4,1,[0])*Jam(30,126), Theta.make(1,10,1,[0])*Jam(12,126)]
if __name__=="__main__":
    prec=400
    tot=None
    for th in lhs_terms+[x*(-1) for x in rhs_terms]:
        s=th.series(prec); tot=s if tot is None else tot+s
    print("series check to t^%d:"%prec, tot.is_zero())
    t0=time.time()
    res=prove_theta_identity(lhs_terms+[x*(-1) for x in rhs_terms])
    print("valence-formula proof:", res.holds, res.reason, res.detail, "%.1fs"%(time.time()-t0))
