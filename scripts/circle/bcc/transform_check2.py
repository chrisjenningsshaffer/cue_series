"""Further checks of the transformation inputs.

 (b') odd-k law for f (Andrews Thm 2.1 as printed, translated; h' EVEN):
      f(q) = C^odd_{h,k} z^{-1/2} e^{-2pi/(3kz) - pi z/(12k)} omega(q1^{1/2})
             + (2/k) omega_{h,k} z^{1/2} e^{-pi z/(12k)} sum_nu (-1)^nu e(h'(nu-3nu^2)/(2k)) I_{k,nu}(z),
      q1^{1/2} = e^{pi i (h' + i/z)/k}, h h' = -1 (mod k), h' even.  We solve for C^odd at two z and compare.
 (c) leading constants of xi and g2 (common.C_xi, C_g2) against direct evaluation at small z.
 (d) Lemma 4 (cancellation C_xi C_f + C_g2 = 0 for k = 2 mod 4) and |D| = 2 for 4|k, all h, k < 400,
     and the Dedekind-sum identity omega_{h,2m}^4 = (-1)^{1+h'(1-3m)/2} omega_{h,m}^2 (m odd, hh' = -1 mod 2m).
Writes transform_check2_output.txt.
"""
import sys, os, time, math, cmath
sys.path.insert(0, os.path.dirname(__file__))
import mpmath as mp
from transform_check import f_mock, omega_mock, I_mordell, qpoch_inf
from common import omega, C_xi, C_g2, C_f_even, omega_c, hp_any

mp.mp.dps = 25
t0 = time.time()
out = []
P = out.append

P("(b') odd k, h' even: C^odd from two z values")
for (h, k) in [(1, 3), (2, 5), (3, 7), (4, 9), (2, 11)]:
    hp = [x for x in range(2 * k) if (h * x + 1) % k == 0 and x % 2 == 0][0]
    Cs = []
    for z in [mp.mpf('0.45') + 0.3j, mp.mpf('0.6') - 0.25j]:
        z = z * (1 if k < 6 else mp.mpf(k) / 6)
        q = mp.expjpi(2 * (h + 1j * z) / k)
        S = sum((-1) ** nu * mp.expjpi(mp.mpf(hp * (nu - 3 * nu * nu)) / k) * I_mordell(k, nu, z) for nu in range(k))
        mord = 2 / mp.mpf(k) * omega(h, k, mp) * mp.sqrt(z) * mp.exp(-mp.pi * z / (12 * k)) * S
        base = z ** (-0.5) * mp.exp(-2 * mp.pi / (3 * k * z) - mp.pi * z / (12 * k)) * omega_mock(mp.expjpi((hp + 1j / z) / k))
        Cs.append((f_mock(q) - mord) / base)
    P(f"   h/k={h}/{k}, h'={hp}: |C1-C2| = {mp.nstr(abs(Cs[0] - Cs[1]), 3)},  |C| = {mp.nstr(abs(Cs[0]), 12)},  "
      f"arg(C/omega_hk)/(2pi) = {mp.nstr(mp.arg(Cs[0] / omega(h, k, mp)) / (2 * mp.pi), 10)}")

P("")
P("(c) xi((h+iz)/k) / (C_xi z^{1/2} e^{pi b/(kz)})  and  g2 / (C_g2 e^{pi b'/(kz)} e^{-pi z/(12k)}) at z = 0.1(1+0.5i)/k")


def xi_val(q):
    return qpoch_inf(q ** 4) / qpoch_inf(q ** 2) ** 2


def g2_val(q):
    return qpoch_inf(q) ** 3 * qpoch_inf(q ** 4) / qpoch_inf(q ** 2) ** 4


for (h, k) in [(0, 1), (1, 2), (1, 3), (1, 4), (3, 4), (1, 6), (2, 5), (3, 8), (5, 12)]:
    z = mp.mpf('0.1') * (1 + 0.5j) / k
    q = mp.expjpi(2 * (h + 1j * z) / k)
    cx, b = C_xi(h, k)
    cg, bg = C_g2(h, k)
    rx = xi_val(q) / (mp.mpc(cx) * mp.sqrt(z) * mp.exp(mp.pi * mp.mpf(b.numerator) / b.denominator / (k * z)))
    rg = g2_val(q) / (mp.mpc(cg) * mp.exp(mp.pi * mp.mpf(bg.numerator) / bg.denominator / (k * z) - mp.pi * z / (12 * k)))
    P(f"   h/k={h}/{k}: b={b}, xi ratio = {mp.nstr(rx, 8)};  b'={bg}, g2 ratio = {mp.nstr(rg, 8)}")

P("")
mx2 = 0; vals4 = set(); mxd = 0; cnt = 0
for k in range(2, 400):
    for h in range(k):
        if math.gcd(h, k) != 1:
            continue
        if k % 4 == 2:
            mx2 = max(mx2, abs(C_xi(h, k)[0] * C_f_even(h, k) + C_g2(h, k)[0]))
            m = k // 2
            hp = hp_any(h, k)
            lhs = omega_c(h, k) ** 4
            rhs = (-1) ** (1 + hp * (1 - 3 * m) // 2) * omega_c(h, m) ** 2
            mxd = max(mxd, abs(lhs - rhs)); cnt += 1
        elif k % 4 == 0:
            vals4.add(round(abs(C_xi(h, k)[0] * C_f_even(h, k) + C_g2(h, k)[0]), 9))
P(f"(d) k = 2 mod 4, k < 400: max |C_xi C_f + C_g2| = {mx2:.2e};  Dedekind identity max error = {mxd:.2e} ({cnt} pairs)")
P(f"    4 | k, k < 400: set of |D_hk| = {vals4}")
P(f"\nrun time {time.time() - t0:.1f} s")
with open(__file__.replace('.py', '_output.txt'), 'w') as fh:
    fh.write("\n".join(out) + "\n")
print("\n".join(out))
