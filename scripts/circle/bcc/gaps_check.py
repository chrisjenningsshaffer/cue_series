"""Numerical checks for GAPS.md.

 (G1) explicit odd-k constant: with h' = 0 (mod 8), hh' = -1 (mod k),
        C^odd_{h,k} = 2 (-1)^{(k-1)/2} omega_{h,k} e^{3 pi i h'/(4k)} = 2 (-1)^{(k-1)/2} omega_{h,k} e(-3 * inv(8h)/k),
      and q1^{1/2} = e^{pi i (h''+i/z)/k} with h'' the even representative of h' mod 2k.
      Checked by fitting the constant in f(q) - Mordell = C z^{-1/2} e^{-2pi/(3kz) - pi z/(12k)} omega(q1^{1/2}).
 (G2) gcd(k,6)=1: closed forms of every odd-k remainder multiplier (inv = inverse mod k, h' = -inv(h)):
        M1 = C_xi omega_{h,k}        = (-1)^{(k-1)/2} e((inv24 h - 7 inv96 h')/k)
        M2 = C_g2                    = 2 e((inv24 h + 5 inv96 h')/k)
        M3 = C_xi C^odd              = 2 e((inv24 h + 29 inv96 h')/k)
 (G3) all k <= KMAX, every remainder multiplier M of Theorem B and EVERY twist B mod k:
        |sum_h^* M(h,k) e((B h' - n h)/k)|  <=  k0^{1/2} tau(k) gcd(24n-1,k)^{1/2} k^{1/2}     (k0 = {2,3}-part of k)
      Multipliers: k odd: M1, M2, M3;  k = 2 mod 4: C_xi omega, C_xi C_f, C_g2;  4|k: C_xi omega (xi*Mordell remainder),
      C_xi C_f, C_g2.  We report max ratio to the bound, and to the bound without k0^{1/2}.
Writes gaps_check_output.txt.
"""
import sys, os, time, math, cmath
sys.path.insert(0, os.path.dirname(__file__))
import mpmath as mp
from common import C_xi, C_g2, C_f_even, omega_c, hp_any, omega

t0 = time.time()
out = []
P = out.append


def e(x):
    return cmath.exp(2j * math.pi * x)


def C_odd(h, k):
    inv8h = pow(8 * h, -1, k) if k > 1 else 0
    return 2 * (-1) ** ((k - 1) // 2) * omega_c(h, k) * e(-3 * inv8h / k)


# ---------------- (G1)
from transform_check import f_mock, omega_mock, I_mordell
mp.mp.dps = 25
P("(G1) explicit C^odd vs fitted constant (two z values)")
for (h, k) in [(0, 1), (1, 3), (2, 5), (3, 7), (4, 9), (2, 11), (5, 13), (7, 15)]:
    hp_any_ = hp_any(h, k)
    hp = hp_any_ if hp_any_ % 2 == 0 else hp_any_ + k      # even representative mod 2k
    fits = []
    for z in [mp.mpf('0.45') + 0.3j, mp.mpf('0.6') - 0.25j]:
        z = z * (1 if k < 6 else mp.mpf(k) / 6)
        q = mp.expjpi(2 * (h + 1j * z) / k)
        S = sum((-1) ** nu * mp.expjpi(mp.mpf(hp * (nu - 3 * nu * nu)) / k) * I_mordell(k, nu, z) for nu in range(k))
        mord = 2 / mp.mpf(k) * omega(h, k, mp) * mp.sqrt(z) * mp.exp(-mp.pi * z / (12 * k)) * S
        base = z ** (-0.5) * mp.exp(-2 * mp.pi / (3 * k * z) - mp.pi * z / (12 * k)) * omega_mock(mp.expjpi((hp + 1j / z) / k))
        fits.append((f_mock(q) - mord) / base)
    pred = C_odd(h, k)
    P(f"   h/k={h}/{k}: |fit1-fit2| = {mp.nstr(abs(fits[0] - fits[1]), 3)}, |fit - C^odd| = {mp.nstr(abs(fits[0] - mp.mpc(pred)), 3)}")

# ---------------- (G2)
mx = [0, 0, 0]; cnt = 0
for k in range(5, 400):
    if math.gcd(k, 6) != 1:
        continue
    i24, i96 = pow(24, -1, k), pow(96, -1, k)
    for h in range(1, k):
        if math.gcd(h, k) != 1:
            continue
        hp = hp_any(h, k)
        cnt += 1
        M1 = C_xi(h, k)[0] * omega_c(h, k)
        M2 = C_g2(h, k)[0]
        M3 = C_xi(h, k)[0] * C_odd(h, k)
        mx[0] = max(mx[0], abs(M1 - (-1) ** ((k - 1) // 2) * e(((i24 * h - 7 * i96 * hp) % k) / k)))
        mx[1] = max(mx[1], abs(M2 - 2 * e(((i24 * h + 5 * i96 * hp) % k) / k)))
        mx[2] = max(mx[2], abs(M3 - 2 * e(((i24 * h + 29 * i96 * hp) % k) / k)))
P("")
P(f"(G2) gcd(k,6)=1, k<400 ({cnt} pairs): max errors of closed forms  M1: {mx[0]:.1e}  M2: {mx[1]:.1e}  M3: {mx[2]:.1e}")

# ---------------- (G3)
KMAX = int(os.environ.get("KMAX", 150))


def split6(k):
    k0 = 1
    while k % 2 == 0:
        k //= 2; k0 *= 2
    while k % 3 == 0:
        k //= 3; k0 *= 3
    return k0


def tau(k):
    return sum(1 for d in range(1, k + 1) if k % d == 0)


def multipliers(k):
    hs = [h for h in range(k) if math.gcd(h, k) == 1] if k > 1 else [0]
    res = {}
    if k % 2:
        res['C_xi*omega (Mordell)'] = [(h, C_xi(h, k)[0] * omega_c(h, k)) for h in hs]
        res['C_g2'] = [(h, C_g2(h, k)[0]) for h in hs]
        res['C_xi*C_odd'] = [(h, C_xi(h, k)[0] * C_odd(h, k)) for h in hs]
    else:
        res['C_xi*omega (Mordell)'] = [(h, C_xi(h, k)[0] * omega_c(h, k)) for h in hs]
        res['C_xi*C_f'] = [(h, C_xi(h, k)[0] * C_f_even(h, k)) for h in hs]
        res['C_g2'] = [(h, C_g2(h, k)[0]) for h in hs]
    return res


worst = {}
worst_nok0 = {}
worst5 = {}
cnt = 0
for k in range(1, KMAX + 1):
    k0 = split6(k)
    T = [e(j / k) for j in range(k)]
    cls = 'odd' if k % 2 else ('2mod4' if k % 4 == 2 else '0mod4')
    for name, rows in multipliers(k).items():
        rows2 = [(h, hp_any(h, k), c) for h, c in rows]
        for n in (1, 2, 5, 13):
            g = math.gcd(24 * n - 1, k)
            bound0 = tau(k) * math.sqrt(g * k)
            for B in range(k):
                s = sum(c * T[(B * hp - n * h) % k] for h, hp, c in rows2)
                cnt += 1
                r = abs(s) / (math.sqrt(k0) * bound0)
                r0 = abs(s) / bound0
                key = (cls, name)
                if r > worst.get(key, (0,))[0]:
                    worst[key] = (r, k, n, B)
                if r0 > worst_nok0.get(key, (0,))[0]:
                    worst_nok0[key] = (r0, k, n, B)
                if k >= 5 and r0 > worst5.get(key, (0,))[0]:
                    worst5[key] = (r0, k, n, B)
P("")
P(f"(G3) {cnt} twisted sums, k <= {KMAX}, n in {{1,2,5,13}}, all twists B mod k.")
P("     max |sum| / (k0^{1/2} tau(k) gcd(24n-1,k)^{1/2} k^{1/2})   [and the same without k0^{1/2}], with worst (k,n,B):")
for key in sorted(worst):
    r, k, n, B = worst[key]
    r0, k_, n_, B_ = worst_nok0[key]
    r5 = worst5[key]
    P(f"   {key[0]:>6} {key[1]:<22}: {r:.4f} at (k,n,B)=({k},{n},{B});   without k0^(1/2): {r0:.4f} at ({k_},{n_},{B_});"
      f"  without k0^(1/2), k>=5: {r5[0]:.4f} at ({r5[1]},{r5[2]},{r5[3]})")
P(f"\nrun time {time.time() - t0:.1f} s")
with open(__file__.replace('.py', '_output.txt'), 'w') as fh:
    fh.write("\n".join(out) + "\n")
print("\n".join(out))
