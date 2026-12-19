"""gamma=1/6 final theta identity (t = q^(1/6)), proved by the valence formula:
 phi(-t)/((-t^3;t^6)(t^12,t^48;t^60)) + 2t psi(t^2)/((-t^3;t^6)(t^6,t^9;t^15))
   = (-t^3;t^6)[ J(t^42;t^90) - t^6 J(t^12;t^90) + 2 t^4 J(t^18;t^90) ]."""
import time
from cue_series.mock import Theta, prove_theta_identity
from _thetalib import poch, Jam, neg_poch
c=lambda k,e: Theta.make(k,e,1,[0])
nq=neg_poch(3,6)
A1=poch(1,1)**2/poch(2,2)/(nq*poch(12,60)*poch(48,60))
A2=c(2,1)*poch(4,4)/poch(2,4)/(nq*poch(6,15)*poch(9,15))
R=[nq*Jam(42,90), c(-1,6)*nq*Jam(12,90), c(2,4)*nq*Jam(18,90)]
terms=[A1,A2]+[x*(-1) for x in R]
tot=None
for th in terms:
    s=th.series(400); tot=s if tot is None else tot+s
print("series check to t^400:",tot.is_zero())
t0=time.time(); res=prove_theta_identity(terms)
print("valence:",res.holds,res.reason,res.detail,"%.1fs"%(time.time()-t0))
