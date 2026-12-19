"""Verify (q)_oo G = q^{-1/48}[(T1+T3) P2(-q^{1/2}) + (T1-T3) P2(q^{1/2})] + q^{2/3}(T0-T4) P3,
G = f(-1/3,1/3) + f(1/3,-1/3) - f(2/3,1/3); P2 = Slater (118) product, P3 = Slater (82) product.  x = q^(1/48)."""
from xser import *
S.N=48*80
def T(rho):
    out=S()
    for m in range(-300,301):
        if (m-rho)%8==0 and m*m<S.N: out=out+S.mono(m*m)
    return out
eta=poch(48,48)
cache={}
def ip(n):
    if n not in cache: cache[n]=inv(poch(48,48,n))
    return cache[n]
G=S()
for n1 in range(0,60):
    for n2 in range(0,90):
        e=16*(4*n1*n1+n1*n2+n2*n2)
        terms=[(1,e+16*(-n1+n2)),(1,e+16*(n1-n2)),(-1,e+16*(2*n1+n2))]
        base=None
        for c,ee in terms:
            if ee<S.N:
                assert ee>=0
                if base is None: base=ip(n1)*ip(n2)
                G=G+c*(S.mono(ee)*base)
lhs=eta*G
# the sums
A=S(); B=S(); C=S()
for L in range(0,60):
    e=24*L*L+48*L
    if e<S.N:
        d=inv(poch(48,48,2*L))
        A=A+(-1)**L*S.mono(e)*poch(24,48,L)*d          # sum (-1)^L q^{L^2/2+L}(q^{1/2};q)_L/(q)_{2L}
        B=B+S.mono(e)*poch(24,48,L,sign=-1)*d          # sum q^{L^2/2+L}(-q^{1/2};q)_L/(q)_{2L}
    e2=24*L*L+72*L
    if e2<S.N:
        C=C+S.mono(e2)*poch(48,48,L,sign=-1)*inv(poch(48,48,2*L+1))  # sum q^{l^2/2+3l/2}(-q;q)_l/(q)_{2l+1}
# q^{-1/48}*(T1+T3) has integer x-exponents since T1,T3 start at x^1
TT1=T(1)+T(3); TT2=T(1)-T(3)
part1=TT1*A+TT2*B
c=part1.coeffs(); assert c[0]==0
part1=S(c[1:])           # divide by x^1
rhs=part1+((T(0)-T(4))*C).shift(32)
print("decomposition (2) holds to q^%d:"%(S.N//48), lhs==rhs)
print("lhs head:",[(i,v) for i,v in enumerate(lhs.coeffs()[:120]) if v][:8])
import flint
def series_Q_prod(factors, NQ):
    p=flint.fmpz_poly([1])
    for a,m,pw in factors:
        k=0
        while a+m*k<NQ:
            e=a+m*k
            for _ in range(abs(pw)):
                if pw>0:
                    p=flint.fmpz_poly((p*flint.fmpz_poly([1]+[0]*(e-1)+[-1])).coeffs()[:NQ])
                else:
                    cc=p.coeffs()+[0]*NQ; cc=cc[:NQ]
                    for i in range(e,NQ): cc[i]+=cc[i-e]
                    p=flint.fmpz_poly(cc)
            k+=1
    cc=[int(v) for v in p.coeffs()]; return cc+[0]*(NQ-len(cc))
NQ=S.N//24
# Slater (118): J2 J_{1,14} J_{12,28} / (J1 J4 J28)
R118=series_Q_prod([(2,2,1),(1,14,1),(13,14,1),(14,14,1),(12,28,1),(16,28,1),(28,28,1),(1,1,-1),(4,4,-1),(28,28,-1)],NQ)
def mapQ(cc,sgn):
    out=[0]*S.N
    for n,v in enumerate(cc):
        if 24*n<S.N: out[24*n]=v*(sgn**n)
    return S(out)
print("B = (118)(q^{1/2}):", B==mapQ(R118,1), "  A = (118)(-q^{1/2}):", A==mapQ(R118,-1))
NQ2=S.N//48
R82=series_Q_prod([(2,2,1),(14,14,3),(1,1,-1),(2,14,-1),(12,14,-1),(14,14,-1),(5,14,-1),(9,14,-1),(14,14,-1),(6,14,-1),(8,14,-1),(14,14,-1)],NQ2)
out=[0]*S.N
for n,v in enumerate(R82): out[48*n]=v
print("C = (82):", C==S(out))
from prodmake import prodmake
cq=[C.coeffs()[48*k] for k in range(S.N//48)]
a=prodmake(cq,len(cq)-1); print([(n,a[n]) for n in range(1,len(a)) if a[n]])
