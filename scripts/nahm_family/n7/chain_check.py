"""Exact power-series check (in Q = q^{1/2}, truncated at Q^NQ) of every intermediate
expression in the proofs of D1 and D2 (see RESULTS.md, sections 3-4).
Index ranges for D1, D2 are those of ../n567/verify7.py:
  D1: L>=0, s in Z with L-2s>=0, L+2s>=0;
  D2: l>=0, -l-1<=rho<=l, class 1 iff (l + floor(rho/2)) even.
All series are integer power series in Q after multiplying by an explicit Q^shift."""
from qlib import tee_output as _tee; _tee(__file__)
import sys, time
from flint import fmpz_poly
from qlib import trunc, series_inv

NQ = int(sys.argv[1]) if len(sys.argv) > 1 else 240
t0 = time.time()
ONE = fmpz_poly([1])
def mono(e, c=1):
    assert e >= 0
    return fmpz_poly([0] * e + [c]) if e < NQ else fmpz_poly([0])
def mul(a, b): return trunc(a * b, NQ)
def poch(a, step, n, sign=1):
    """prod_{i<n} (1 - sign*Q^{a+i*step}); n=None -> infinite (truncated)"""
    r = ONE; i = 0
    while n is None or i < n:
        e = a + i * step
        if e >= NQ: break
        r = trunc(r * (ONE - sign * fmpz_poly([0] * e + [1])), NQ); i += 1
    return r
_inv = {}
def inv(p):
    key = tuple(p.coeffs())
    if key not in _inv: _inv[key] = series_inv(p, NQ)
    return _inv[key]
def qq(n): return poch(2, 2, n)          # (q;q)_n
iqq = lambda n: inv(qq(n))

def report(name, a, b):
    ok = (trunc(a - b, NQ) == 0)
    print(f"{name}: {'OK' if ok else 'FAIL'}  (to Q^{NQ}, i.e. q^{NQ//2})")
    return ok
allok = True

# ---------- D1 ----------
D1 = fmpz_poly([0])
for L in range(0, 200):
    if L * L // 4 > NQ: break
    for s in range(-(L // 2), L // 2 + 1):
        e = L * (L + 1) - 2 * s * s + 2 * s      # in Q units: 2*(C(L+1,2)-s^2+s)
        if e >= NQ: continue
        D1 += (-1) ** (s % 2) * mul(mono(e), mul(iqq(L - 2 * s), iqq(L + 2 * s)))
D1 = trunc(D1, NQ)
JS = fmpz_poly([0])
for m in range(0, 100):
    e = 4 * m * m
    if e >= NQ: break
    JS += mul(mono(e), iqq(2 * m))
allok &= report("D1 == JS", D1, JS)
# indefinite-form rewrite (RESULTS 3.2 by-product): j=L-2s, k=L+2s, j≡k (mod 4), sign (-1)^((k-j)/4),
# exponent (j^2+6jk+k^2)/16 + k/2  -> in Q units: (j^2+6jk+k^2)/8 + k
D1jk = fmpz_poly([0])
for j in range(0, 400):
    if j * j // 8 >= NQ: break
    for k in range(j % 4, 400, 4):
        e = (j * j + 6 * j * k + k * k) // 8 + k
        if e >= NQ: break
        D1jk += (-1) ** (((k - j) // 4) % 2) * mul(mono(e), mul(iqq(j), iqq(k)))
allok &= report("D1 == indefinite (j,k) form with j≡k mod 4, sign (-1)^((k-j)/4), linear term k/2", D1, trunc(D1jk, NQ))
# JS = ((-Q;Q^2)_oo + (Q;Q^2)_oo)/2
allok &= report("JS == ((-Q;Q^2)+(Q;Q^2))/2", 2 * JS, poch(1, 2, None, -1) + poch(1, 2, None, 1))

# E1 = sum_{n,m} (-1)^m q^{C(m,2)+m/2+C(n,2)+n/2} (-q)_n /((q)_{2n}(q)_m(-q^{n+1/2})_m)
E1 = fmpz_poly([0])
for n in range(0, 100):
    en = n * (n - 1) + n
    if en >= NQ: break
    base = mul(mono(en), mul(poch(2, 2, n, -1), iqq(2 * n)))
    for m in range(0, 100):
        em = m * (m - 1) + m
        if en + em >= NQ: break
        term = mul(base, mul(mono(em), mul(iqq(m), inv(poch(2 * n + 1, 2, m, -1)))))
        E1 += (-1) ** m * term
E1 = trunc(E1, NQ)
allok &= report("D1 == E1 (after inverting the half Bailey step and swapping sums)", D1, E1)

# E2 = (Q;Q^2)_oo/(-Q;Q^2)_oo * sum_{n,k} Q^{(n+k)^2} /((Q;Q)_{2n} (Q;Q)_{2k})
def QQ(n): return poch(1, 1, n)
S2 = fmpz_poly([0])
for n in range(0, 100):
    for k in range(0, 100):
        e = (n + k) ** 2
        if e >= NQ: break
        S2 += mul(mono(e), mul(inv(QQ(2 * n)), inv(QQ(2 * k))))
E2 = mul(mul(poch(1, 2, None, 1), inv(poch(1, 2, None, -1))), S2)
allok &= report("E1 == E2 (1phi1 symmetry)", E1, E2)
# theta step: S2 = (1/2)[ theta(Q)/(Q;Q)_oo + (-Q;Q^2)_oo ]
theta = fmpz_poly([0])
for t in range(-30, 31):
    if t * t < NQ: theta += mono(t * t)
allok &= report("2*S2 == theta(Q)/(Q)_oo + (-Q;Q^2)_oo", 2 * S2, mul(theta, inv(poch(1, 1, None))) + poch(1, 2, None, -1))

# ---------- D2 ----------
# P_i: (-1)^{l+rho+1} q^{l^2/2+l+(rho-rho^2)/4}/((q)_{l-rho}(q)_{l+rho+1}); Q-exponent l^2+2l+(rho-rho^2)/2.
# shift everything by Q^2 (q^{1/2}) to keep exponents >= 0: min exponent is at l=0, rho in {-1,0}: -1 -> use shift 2.
SH = 2
P1 = fmpz_poly([0]); P3 = fmpz_poly([0])
for l in range(0, 200):
    if l * l // 2 - 2 > NQ: break
    for rho in range(-l - 1, l + 1):
        e = l * l + 2 * l + (rho - rho * rho) // 2 + SH
        if e >= NQ: continue
        assert e >= 0
        term = (-1) ** ((l + rho + 1) % 2) * mul(mono(e), mul(iqq(l - rho), iqq(l + rho + 1)))
        if (l + rho // 2) % 2 == 0: P1 += term
        else: P3 += term
P1 = trunc(P1, NQ); P3 = trunc(P3, NQ)
oddinv = inv(poch(2, 4, None))     # 1/(q;q^2)_oo
allok &= report("D2a: P1 == 0", P1, fmpz_poly([0]))
allok &= report("D2b: P3 == q^{-1/2}/(q;q^2)_oo", P3, mul(mono(SH - 1), oddinv))
P = P1 + P3
# P(-Q) == P1 - P3
Pm = fmpz_poly([c * (-1) ** (i % 2) for i, c in enumerate(P.coeffs())]) if P != 0 else P
# careful: P carries the shift Q^SH (SH even), so Q -> -Q on the shifted series is the same.
allok &= report("P(-Q) == P1 - P3", Pm, P1 - P3)

def beta5(n):
    """(-1)^{n+1} q^{(n^2-1)/2} (q^{1/2};q)_{n+1}/(q)_{2n+1}, times Q^{SH}: exponent n^2-1+SH"""
    return (-1) ** ((n + 1) % 2) * mul(mono(n * n - 1 + SH), mul(poch(1, 2, n + 1), iqq(2 * n + 1)))
# check beta5 against its defining sum (B2')
for n in range(0, 12):
    s = fmpz_poly([0])
    for rho in range(-n - 1, n + 1):
        e = (rho * rho + 3 * rho) // 2 + SH
        s += (-1) ** (rho % 2) * mul(mono(e), mul(iqq(n - rho), iqq(n + rho + 1)))
    assert trunc(s, NQ) == beta5(n), n
print("beta5 closed form (B2') OK for n<12 (series)")
# F1 = sum_n (-1)^{n+1} q^{n/2} beta5_n sum_m q^{C(m,2)+m/2}/((q)_m(-q^{n+1})_m)
F1 = fmpz_poly([0])
for n in range(0, 100):
    if n * n - 1 + SH + n >= NQ: break
    b = mul(mono(n), beta5(n)) * (-1) ** ((n + 1) % 2)
    inner = fmpz_poly([0])
    for m in range(0, 100):
        em = m * (m - 1) + m
        if em >= NQ: break
        inner += mul(mono(em), mul(iqq(m), inv(poch(2 * n + 2, 2, m, -1))))
    F1 += mul(b, inner)
F1 = trunc(F1, NQ)
allok &= report("P == F1 (after inverting the half Bailey step, a=q)", P, F1)
# F2 = q^{-1/2} (-q^{1/2})_oo/(-q)_oo sum_{n,k} q^{((n+k)^2+n+k)/2}/((q)_n(-q^{1/2})_{n+1}(q)_k(-q^{1/2})_k)
S = fmpz_poly([0])
for n in range(0, 100):
    for k in range(0, 100):
        N = n + k; e = N * N + N
        if e >= NQ: break
        S += mul(mono(e), mul(mul(iqq(n), inv(poch(1, 2, n + 1, -1))), mul(iqq(k), inv(poch(1, 2, k, -1)))))
F2 = mul(mono(SH - 1), mul(mul(poch(1, 2, None, -1), inv(poch(2, 2, None, -1))), S))
allok &= report("F1 == F2 (1phi1 symmetry)", F1, F2)
print("ALL OK" if allok else "SOME FAILED", f"  time {time.time()-t0:.1f}s")
