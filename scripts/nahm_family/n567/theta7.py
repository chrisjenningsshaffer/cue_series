"""gamma=1/7 final theta identity (t = q^(1/14)):
 phi(-q^{1/7}) JS(q) + 2 q^{1/16} T3 /(q;q^2)_oo = [(-q^{1/2};q)_oo phi(q^{1/14}) + (q^{1/2};q)_oo phi(-q^{1/14})]/2
 JS = (-q^3,-q^5,q^8;q^8)/(q^2;q^2) (Slater 39),  2 q^{1/16} T3 = 2 q^{1/7} (q^{8/7};q^{8/7})(-q,-q^{1/7};q^{8/7})."""
import time
from fractions import Fraction
from cue_series.mock import Theta, prove_theta_identity
from _thetalib import poch, neg_poch
c=lambda k,e: Theta.make(k,e,1,[0])
A1=poch(2,2)**2/poch(4,4)*neg_poch(42,112)*neg_poch(70,112)*poch(112,112)/poch(28,28)
A2=c(2,2)*poch(16,16)*neg_poch(14,16)*neg_poch(2,16)/poch(14,28)
B1=c(Fraction(1,2),0)*neg_poch(7,14)*neg_poch(1,2)**2*poch(2,2)
B2=c(Fraction(1,2),0)*poch(7,14)*poch(1,1)**2/poch(2,2)
terms=[A1,A2,B1*(-1),B2*(-1)]
tot=None
for th in terms:
    s=th.series(600); tot=s if tot is None else tot+s
print("series check to t^600:",tot.is_zero())
t0=time.time(); res=prove_theta_identity(terms)
print("valence:",res.holds,res.reason,res.detail,"%.1fs"%(time.time()-t0))
