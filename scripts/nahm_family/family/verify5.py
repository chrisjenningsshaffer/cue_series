"""n = 5: F_{1/5} = q^{1/21} eta(tau) [c_0^0 + 2 c_2^0 + 2 c_4^0](tau), c^l_m the su(2)_5 string functions (Z_5 parafermions).
Checked via the Kac-Peterson Hecke form eta^3 c^l_m = sum sgn(x) q^{7x^2-5y^2}:
   (q;q)_oo^2 F_{1/5} = q^{-1/28} [H_{0,0} + 2 H_{0,2} + 2 H_{0,4}].
"""
import sys, math
from fractions import Fraction as Fr
from ser import S, qpoch_inf
from fser import cached
T = int(sys.argv[1]) if len(sys.argv) > 1 else 300
k = 5; N = 140
def hecke(l, m):
    out = {}
    R = int(math.isqrt(T)) + 4
    for (x0, y0) in [(Fr(l+1, 2*(k+2)), Fr(m, 2*k)), (Fr(1, 2) - Fr(l+1, 2*(k+2)), Fr(1, 2) + Fr(m, 2*k))]:
        for i in range(-R, R+1):
            x = x0 + i
            if x == 0: continue
            j0 = math.floor(-abs(x) - y0) - 1
            for j in range(j0, j0 + 2*int(abs(x)) + 4):
                y = y0 + j
                if -abs(x) < y <= abs(x):
                    e = (k+2)*x*x - k*y*y
                    if e < T + 1: out[e] = out.get(e, 0) + (1 if x > 0 else -1)
    return out
raw = cached(Fr(1, 5), T); F = S(raw[0], T, raw[2]).regrid(N)
E = F*qpoch_inf(N, T)*qpoch_inf(N, T)
R = S(N, T)
for coef, m in [(1, 0), (2, 2), (2, 4)]:
    for e, v in hecke(0, m).items():
        ee = e - Fr(1, 28)
        if v and ee < T:
            R = R + S.mono(N, T, ee, coef*v)
print("n=5: (q)_oo^2 F_{1/5} = q^{-1/28}[H00 + 2H02 + 2H04]:", "verified through q^%d" % T if (E-R).is_zero() else f"FAILS {(E-R).first_nonzero()}")
