"""Verify (q)_oo F = (T0 - T4) Y0 + q^{13/16}[(T3+T1) U+ + (T3-T1) U-] in x = q^(1/48)."""
from fractions import Fraction as Fr
from xser import *
S.N=48*80
Q=48   # q = x^48
def qp(e):  # x-exponent of q^e
    v=Fr(e)*48; assert v.denominator==1; return int(v)
def T(rho):
    out=S()
    m=-200
    for m in range(-300,301):
        if (m-rho)%8==0 and m*m<S.N: out=out+S.mono(m*m)
    return out
eta=poch(48,48)
invq=lambda n: inv(poch(48,48,n))
# F = f00 - f10 + f11 with f_b = sum q^{Q(n)+b.n}/((q)_{n1}(q)_{n2}), Q=(4n1^2+n1n2+n2^2)/3 -> x-exp 16*(4n1^2+n1n2+n2^2)
F=S()
cache={}
def ip(n):
    if n not in cache: cache[n]=invq(n)
    return cache[n]
for n1 in range(0,60):
    for n2 in range(0,90):
        e=16*(4*n1*n1+n1*n2+n2*n2)
        if e>=S.N: continue
        base=ip(n1)*ip(n2)
        w=S.mono(e)-S.mono(e+48*n1)+S.mono(e+48*(n1+n2))
        F=F+w*base
lhs=eta*F
Y0=S()
for n in range(0,60):
    e=48*n*(n+1)//2
    if e>=S.N: break
    Y0=Y0+S.mono(e)*inv(poch(48,48,n)*poch(48,96,n))
Up=S(); Um=S()
for l in range(0,60):
    e=24*l*l+48*l   # q^{l^2/2+l}
    if e>=S.N: break
    d=inv(poch(48,48,2*l+1))
    Up=Up+(-1)**l*S.mono(e)*poch(24,48,l+1)*d
    Um=Um+S.mono(e)*poch(24,48,l+1,sign=-1)*d
# U+ = q^{-1/2} Up , U- = -q^{-1/2} Um ; times q^{13/16}: q^{13/16-1/2}=q^{5/16} -> x^15
rhs=(T(0)-T(4))*Y0 + ((T(3)+T(1))*Up - (T(3)-T(1))*Um).shift(15)
print("decomposition holds to x^%d (q^%d):"%(S.N,S.N//48), lhs==rhs)
# also check the product forms of Y0 (S.81) and U-sums (S.119 at +-q^{1/2})
J=lambda a,m: poch(48*a,48*m)*poch(48*(m-a),48*m)*poch(48*m,48*m)
JJ=lambda m: poch(48*m,48*m)
S81=JJ(2)*JJ(14)*JJ(14)*JJ(14)*inv(JJ(1)*J(2,14)*J(3,14)*J(4,14))
print("Y0 = J2 J14^3/(J1 J_{2,14} J_{3,14} J_{4,14}):", Y0==S81)
print("sample coefficients lhs:", [ (i,c) for i,c in enumerate(lhs.coeffs()[:200]) if c][:10])
# S.119 in variable Q: compute RHS series in Q with N_Q = S.N//24 terms, then map Q^n -> (+-1)^n x^{24n}
def series_Q_prod(factors, NQ):
    """factors: list of (a, m, power): prod_{n>=0} (1-Q^{a+mn})^power"""
    import flint
    p=flint.fmpz_poly([1])
    for a,m,pw in factors:
        k=0
        while a+m*k<NQ:
            e=a+m*k
            f=flint.fmpz_poly([1]+[0]*(e-1)+[-1])
            if pw>0:
                for _ in range(pw): p=flint.fmpz_poly((p*f).coeffs()[:NQ])
            else:
                # multiply by 1/(1-Q^e)
                for _ in range(-pw):
                    c=p.coeffs()+[0]*(NQ); c=c[:NQ]
                    for i in range(e,NQ): c[i]+=c[i-e]
                    p=flint.fmpz_poly(c)
            k+=1
    c=[int(v) for v in p.coeffs()]; return c+[0]*(NQ-len(c))
NQ=S.N//24
# J2 J_{4,28} J_{5,14} / (J1 J4 J28)
fac=[(2,2,1),(4,28,1),(24,28,1),(28,28,1),(5,14,1),(9,14,1),(14,14,1),(1,1,-1),(4,4,-1),(28,28,-1)]
R=series_Q_prod(fac,NQ)
def mapQ(c,sgn):
    out=[0]*S.N
    for n,v in enumerate(c):
        if 24*n<S.N: out[24*n]=v*(sgn**n)
    return S(out)
print("Um = (2.20)(Q=q^{1/2}):", Um==mapQ(R,1))
print("Up = (2.20)(Q=-q^{1/2}):", Up==mapQ(R,-1))
