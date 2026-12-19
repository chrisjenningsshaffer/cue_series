"""Step 1 check: for each b used in (1),(2),
 (q)_oo f_b = sum_{j,k>=0} sum_{mu = 3j+k mod 8} (-1)^j q^{mu^2/48 + b1 mu/8 + L^2/2 + 3r^2/4 + cL L + cr r}/((q)_j (q)_k),
 L=(j+k)/2, r=(j-k)/2, cL = 1/2 - b1/2 + b2, cr = 1/2 - b1/4 - b2.   Series in x = q^(1/48)."""
from fractions import Fraction as Fr
from xser import *
S.N=48*30
cache={}
def ip(n):
    if n not in cache: cache[n]=inv(poch(48,48,n))
    return cache[n]
eta=poch(48,48)
def direct(b):
    b1,b2=Fr(b[0]),Fr(b[1]); out=S()
    for n1 in range(0,30):
        for n2 in range(0,45):
            e=Fr(16)*(4*n1*n1+n1*n2+n2*n2)+48*(b1*n1+b2*n2)
            assert e.denominator==1; e=int(e)
            if 0<=e<S.N: out=out+S.mono(e)*ip(n1)*ip(n2)
            elif e<0: raise ValueError
    return eta*out
def triple(b):
    b1,b2=Fr(b[0]),Fr(b[1]); cL=Fr(1,2)-b1/2+b2; cr=Fr(1,2)-b1/4-b2
    out=S()
    for j in range(0,40):
        for k in range(0,40):
            L=Fr(j+k,2); r=Fr(j-k,2)
            base=24*L*L+36*r*r+48*(cL*L+cr*r)
            for n in range(-30,30):
                mu=8*n+3*j+k
                e=mu*mu+6*b1*mu+base
                assert e.denominator==1; e=int(e)
                if e<S.N:
                    assert e>=0
                    out=out+(-1)**j*S.mono(e)*ip(j)*ip(k)
    return out
for b in [(0,0),(1,0),(1,1),(Fr(-1,3),Fr(1,3)),(Fr(1,3),Fr(-1,3)),(Fr(2,3),Fr(1,3))]:
    print(b, direct(b)==triple(b))
