"""n = 2, A = [[4,1],[1,1]]: F = (-q^{1/2};q)_oo G(-q^{1/2}).  Numerical check of each step of the hand proof.

Step 1 (Euler in n2):  f_{(b1,b2)} = sum_i q^{2i^2+b1 i}/(q)_i (-q^{i+b2+1/2};q)_oo.
Step 2:  F/(-q^{1/2};q)_oo = T1 - T2,  T1 = sum q^{2i^2}/((q)_i(-q^{1/2};q)_i),  T2 = sum q^{2i^2+2i+1/2}/((q)_i(-q^{1/2};q)_{i+1}).
Step 3:  with t = q^{1/2}, T1(-t) - T2(-t) = sum_m t^{m^2}/(t;t)_m = G(t)   (split m even / odd).
"""
from fractions import Fraction as Fr
from ser import S, qpoch_inf, inv_qpoch_inf, inv_series
from fser import cached
T = 150; N = 4
def poch_fin(a, step, n):        # (q^a; q^step)_n as series
    s = S.mono(N, T, 0); e = Fr(a)
    for _ in range(n): s = s - s.shift(e); e += step
    return s
def negpoch_fin(a, step, n):     # (-q^a; q^step)_n
    s = S.mono(N, T, 0); e = Fr(a)
    for _ in range(n): s = s + s.shift(e); e += step
    return s
raw = cached(Fr(1, 2), T); F = S(N, T, raw[2])
T1 = S(N, T); T2 = S(N, T); i = 0
while 2*i*i < T:
    T1 = T1 + inv_series(poch_fin(1, 1, i)*negpoch_fin(Fr(1,2), 1, i)).shift(2*i*i)
    if 2*i*i + 2*i + Fr(1,2) < T:
        T2 = T2 + inv_series(poch_fin(1, 1, i)*negpoch_fin(Fr(1,2), 1, i+1)).shift(2*i*i + 2*i + Fr(1,2))
    i += 1
negt = qpoch_inf(N, T, 1, 2)*inv_qpoch_inf(N, T, Fr(1,2), 1)      # (-q^{1/2};q)_oo
print("Step 2: F = (-q^{1/2};q)_oo (T1 - T2):", (F - negt*(T1 - T2)).is_zero())
def flip(s):   # t -> -t
    return S(s.N, s.T, [x*(-1)**int(Fr(k, s.N)*2) for k, x in enumerate(s.c)])
G_t = inv_qpoch_inf(N, T, Fr(1,2), Fr(5,2))*inv_qpoch_inf(N, T, 2, Fr(5,2))    # G(t) = 1/((t;t^5)(t^4;t^5))
print("Step 3: T1(-t) - T2(-t) = G(t):", (flip(T1 - T2) - G_t).is_zero())
print("Result: F = (-q^{1/2};q)_oo G(-q^{1/2}):", (F - negt*flip(G_t)).is_zero(), f"(through q^{T})")
