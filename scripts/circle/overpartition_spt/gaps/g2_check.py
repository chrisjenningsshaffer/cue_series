"""G2: numerical verification of every identity used to prove that the completed overpartition
rank-parity function  fhat = fbar - 4 N_H  is modular on all of Gamma_0(2) with Pbar's multiplier,
and of the cusp-0 identification used for Theorem 3.  All code is my own.

Notation.  Hhat = Zagier's weight-3/2 Eisenstein series
   Hhat(t) = sum_{n>=0} H(n) q^n + y^{-1/2} sum_{f in Z} beta(4 pi f^2 y) q^{-f^2},
   beta(x) = (1/16pi) int_1^oo u^{-3/2} e^{-xu} du,   H(0) = -1/12          (Hirzebruch-Zagier, Ch. 2, Thm 2)
theta(t) = sum q^{n^2};  hhat_j(t) = components of Hhat(t/4) with exponents = -j^2/4 mod 1 (j = 0, 1).
f|W4 := (-2i t)^{-3/2} f(-1/(4t)).

Checks (results in g2_check_output.txt):
 1. H(4n) = 2 H(n) + r_3(n)/12 for 0 <= n <= 5000 (exact rationals).
 2. Bringmann-Lovejoy:  fbar(-q) = -16 sum H(n) q^n - theta^3/3, to q^2000 (exact).
 3. vector-valued law: (hhat_0, hhat_1)(-1/t) = e^{i pi/4} t^{3/2} (1/sqrt2) [[1,1],[1,-1]] (hhat_0, hhat_1)(t),
    hhat_1(t+1) = -i hhat_1(t)   (nonholomorphic parts included).
 4. W4 law:  Hhat|W4 = -Hhat - theta^3/24,  equivalently  Phi|W4 = -Phi  for Phi := -16 Hhat - theta^3/3.
 5. hhat_0 = 2 Hhat + theta^3/12 as functions (holomorphic and nonholomorphic parts).
 6. Gamma_0(2):  Pbar(Ut) = e^{i pi/4} (2t+1)^{-1/2} Pbar(t),  fhat(Ut) = e^{i pi/4} (2t+1)^{3/2} fhat(t),
    U = (1 0; 2 1), with fhat computed from the q-series definition of fbar (not from Hhat), and
    fhat(t) = Phi(t + 1/2) as functions.
 7. ABL (4.7): hbar|W16 = sqrt8 gbar, and the new cusp-0 identity
        fhat|W16 = 16 sqrt2 * ( sum_{n>=1} H(8n-1) q^{8n-1} + N_H2 ),   f|W16 := (-4it)^{-3/2} f(-1/(16t)),
    N_H2 = (1/(4 sqrt2 pi i)) int_{-tbar}^{i oo} [eta(16w)^2/eta(8w)] (-i(t+w))^{-3/2} dw  (ABL (5.2)).

Run: .venv/bin/python scripts/circle/overpartition_spt/gaps/g2_check.py
"""
from fractions import Fraction as Fr
import math
import mpmath as mp

mp.mp.dps = 40
OUT = []


def log(s):
    print(s)
    OUT.append(s)


# ---------------------------------------------------------------- class numbers and r_3
def hurwitz_table(N):
    H = [Fr(0)] * (N + 1)
    H[0] = Fr(-1, 12)
    a = 1
    while 3 * a * a <= N:
        for b in range(-a + 1, a + 1):
            c = max(a, (b * b + 4 * a) // (4 * a))
            while True:
                D = 4 * a * c - b * b
                if D > N:
                    break
                if D > 0 and c >= a and not (b < 0 and (a == c)):
                    w = Fr(1)
                    if a == c and b == 0:
                        w = Fr(1, 2)
                    elif a == b == c:
                        w = Fr(1, 3)
                    H[D] += w
                c += 1
        a += 1
    return H


def r3_table(N):
    sq = [0] * (N + 1)
    m = 0
    while m * m <= N:
        sq[m * m] += 1 if m == 0 else 2
        m += 1
    def conv(A, B):
        C = [0] * (N + 1)
        for i, x in enumerate(A):
            if x:
                for j in range(0, N + 1 - i):
                    if B[j]:
                        C[i + j] += x * B[j]
        return C
    return conv(conv(sq, sq), sq)


NMAX = 20000
H = hurwitz_table(NMAX)
assert H[3] == Fr(1, 3) and H[4] == Fr(1, 2) and H[7] == 1 and H[8] == 1 and H[15] == 2 and H[23] == 3
r3 = r3_table(5000)
bad = [n for n in range(0, 5001) if H[4 * n] != 2 * H[n] + Fr(r3[n], 12)]
log("1. H(4n) = 2H(n) + r3(n)/12 for 0<=n<=5000: %s" % ("TRUE" if not bad else "FAILS at %s" % bad[:5]))


# ---------------------------------------------------------------- BL identity (exact q-series)
def series_mul(A, B, N):
    C = [0] * (N + 1)
    for i, x in enumerate(A[:N + 1]):
        if x:
            for j in range(0, N + 1 - i):
                C[i + j] += x * B[j]
    return C


def pbar_series(N):
    # prod (1+q^n)/(1-q^n)
    P = [0] * (N + 1)
    P[0] = 1
    for n in range(1, N + 1):
        # multiply by (1+q^n): P[k] += P[k-n] (descending)
        for k in range(N, n - 1, -1):
            P[k] += P[k - n]
        # divide by (1-q^n): P[k] += P[k-n] ascending
        for k in range(n, N + 1):
            P[k] += P[k - n]
    return P


def fbar_series(N):
    # fbar = 4 Pbar (1/4 + 2 sum_{m>=1} (-1)^m q^{m^2+m}/(1+q^m)^2), as exact rationals scaled by 1
    V = [Fr(0)] * (N + 1)
    V[0] = Fr(1, 4)
    m = 1
    while m * m + m <= N:
        s = (-1) ** m
        k = 0
        while m * m + m + m * k <= N:
            V[m * m + m + m * k] += 2 * s * (-1) ** k * (k + 1)
            k += 1
        m += 1
    P = pbar_series(N)
    return [4 * x for x in series_mul(P, V, N)]


N2 = 2000
fb = fbar_series(N2)
th3 = r3_table(N2)
ok = all(fb[n] * (-1) ** n == -16 * H[n] - Fr(th3[n], 3) for n in range(N2 + 1))
log("2. fbar(-q) = -16 sum H(n)q^n - theta^3/3 to q^%d: %s" % (N2, ok))

# ---------------------------------------------------------------- analytic functions
Hf = [mp.mpf(x.numerator) / x.denominator for x in H[:4001]]


def beta(x):
    if x == 0:
        return 1 / (8 * mp.pi)
    return mp.sqrt(x) * mp.gammainc(-0.5, x) / (16 * mp.pi)


def nonhol_terms(t, scale, fpar=None):
    """y'^{-1/2} sum_{f} beta(4 pi f^2 y') e(-f^2 t') with t' = t/scale; restricted to f = fpar mod 2."""
    tp = t / scale
    y = mp.im(tp)
    s = 0
    f = 0
    while True:
        if fpar is None or f % 2 == fpar:
            term = beta(4 * mp.pi * f * f * y) * mp.exp(-2j * mp.pi * f * f * tp)
            s += term if f == 0 else 2 * term
            if f > 0 and abs(term) < mp.mpf(10) ** (-mp.mp.dps - 5):
                break
        f += 1
        if f > 400:
            break
    return s / mp.sqrt(y)


def Hhat(t):
    q = mp.exp(2j * mp.pi * t)
    s = 0
    for n in range(len(Hf)):
        if Hf[n]:
            s += Hf[n] * q ** n
    return s + nonhol_terms(t, 1)


def hhat(j, t):
    s = 0
    for n in range(len(Hf)):
        if Hf[n] and n % 4 == (0 if j == 0 else 3):
            s += Hf[n] * mp.exp(2j * mp.pi * n * t / 4)
    return s + nonhol_terms(t, 4, fpar=j)


def theta(t):
    return mp.jtheta(3, 0, mp.exp(2j * mp.pi * t))  # sum_n q^{n^2}, nome q = e(t)


pts = [mp.mpc(0.11, 0.47), mp.mpc(-0.2, 0.43), mp.mpc(0.31, 0.39), mp.mpc(0.0, 0.5), mp.mpc(0.05, 0.62)]
w3 = 0
wT = 0
for t in pts:
    for tt in (t, 2 * t):  # points with |t| near 1/2 and near 1
        h0, h1 = hhat(0, tt), hhat(1, tt)
        g0, g1 = hhat(0, -1 / tt), hhat(1, -1 / tt)
        fac = mp.exp(1j * mp.pi / 4) * mp.power(tt, 1.5) / mp.sqrt(2)
        w3 = max(w3, abs(g0 - fac * (h0 + h1)), abs(g1 - fac * (h0 - h1)))
        wT = max(wT, abs(hhat(1, tt + 1) + 1j * h1))
log("3. (h0,h1)(-1/t) = e^{i pi/4} t^{3/2} 2^{-1/2} [[1,1],[1,-1]] (h0,h1)(t): max err %s;  h1(t+1) = -i h1(t): %s"
    % (mp.nstr(w3, 3), mp.nstr(wT, 3)))

w4 = 0
w4p = 0
w5 = 0
for t in pts:
    A = Hhat(-1 / (4 * t))
    B = mp.power(-2j * t, 1.5) * (-Hhat(t) - theta(t) ** 3 / 24)
    w4 = max(w4, abs(A - B))
    Phi = lambda z: -16 * Hhat(z) - theta(z) ** 3 / 3
    w4p = max(w4p, abs(Phi(-1 / (4 * t)) + mp.power(-2j * t, 1.5) * Phi(t)))
    w5 = max(w5, abs(hhat(0, t) - 2 * Hhat(t) - theta(t) ** 3 / 12))
log("4. Hhat(-1/4t) = (-2it)^{3/2}(-Hhat - theta^3/24): max err %s;  Phi(-1/4t) = -(-2it)^{3/2}Phi(t): max err %s"
    % (mp.nstr(w4, 3), mp.nstr(w4p, 3)))
log("5. hhat_0 = 2 Hhat + theta^3/12 (as functions): max err %s" % mp.nstr(w5, 3))
log("   value at the W4-fixed point t=i/2: Hhat(i/2) + theta(i/2)^3/48 = %s" %
    mp.nstr(Hhat(mp.mpc(0, 0.5)) + theta(mp.mpc(0, 0.5)) ** 3 / 48, 3))


# ---------------------------------------------------------------- Gamma_0(2)
def eta(t):
    q = mp.exp(2j * mp.pi * t)
    return mp.exp(1j * mp.pi * t / 12) * mp.qp(q, q)


def Pbar(t):
    return eta(2 * t) / eta(t) ** 2


def E2(t):
    q = mp.exp(2j * mp.pi * t)
    return 1 - 24 * mp.nsum(lambda n: n * q ** n / (1 - q ** n), [1, mp.inf])


def Ebar(t):
    return 2 * E2(2 * t) - E2(t)


def hbar(t):
    return Ebar(t) * Pbar(t)


def fbar(t):
    q = mp.exp(2j * mp.pi * t)
    s = mp.mpf(1) / 4 + 2 * mp.nsum(lambda m: (-1) ** int(m) * q ** (m * m + m) / (1 + q ** m) ** 2, [1, mp.inf])
    return 4 * Pbar(t) * s


def eichler(t, coeffs):
    """int_{-tbar}^{i oo} sum_A c_A e(A w) (-i(t+w))^{-3/2} dw, closed form term by term."""
    x, y = mp.re(t), mp.im(t)
    s = 0
    for A, cA in coeffs:
        if A == 0:
            s += cA * 1j * 2 / mp.sqrt(2 * y)
        else:
            s += cA * 1j / mp.sqrt(2 * y) * mp.exp(-2j * mp.pi * A * t) * mp.sqrt(4 * mp.pi * A * y) * \
                mp.gammainc(-0.5, 4 * mp.pi * A * y)
    return s


def NH(t):
    co = [(0, 1)] + [(n * n, 2 * (-1) ** n) for n in range(1, 60)]
    return eichler(t, co) / (2 * mp.sqrt(2) * mp.pi * 1j)


def fhat(t):
    return fbar(t) - 4 * NH(t)


def NH2(t):
    co = [((2 * n + 1) ** 2, 1) for n in range(0, 40)]
    return eichler(t, co) / (4 * mp.sqrt(2) * mp.pi * 1j)


def M2H(t):
    q = mp.exp(2j * mp.pi * t)
    return sum(Hf[8 * n - 1] * q ** (8 * n - 1) for n in range(1, 500)) + NH2(t)


def gbar(t):
    return Ebar(8 * t) * eta(8 * t) / eta(16 * t) ** 2


w6a = w6b = w6c = 0
for t in [mp.mpc(0.1, 0.6), mp.mpc(-0.23, 0.45), mp.mpc(0.37, 0.8), mp.mpc(-0.4, 0.35)]:
    Ut = t / (2 * t + 1)
    j = 2 * t + 1
    w6a = max(w6a, abs(Pbar(Ut) - mp.exp(1j * mp.pi / 4) * mp.power(j, -0.5) * Pbar(t)))
    w6b = max(w6b, abs(fhat(Ut) - mp.exp(1j * mp.pi / 4) * mp.power(j, 1.5) * fhat(t)))
    w6c = max(w6c, abs(fhat(t) - (-16 * Hhat(t + 0.5) - theta(t + 0.5) ** 3 / 3)))
log("6. Pbar(Ut) = e^{i pi/4}(2t+1)^{-1/2}Pbar(t): %s;  fhat(Ut) = e^{i pi/4}(2t+1)^{3/2}fhat(t): %s;"
    "  fhat(t) = Phi(t+1/2): %s" % (mp.nstr(w6a, 3), mp.nstr(w6b, 3), mp.nstr(w6c, 3)))

w7a = w7b = 0
for t in [mp.mpc(0.01, 0.11), mp.mpc(-0.03, 0.09), mp.mpc(0.04, 0.13)]:
    s = -1 / (16 * t)
    fac = mp.power(-4j * t, -1.5)
    w7a = max(w7a, abs(fac * hbar(s) - mp.sqrt(8) * gbar(t)))
    w7b = max(w7b, abs(fac * fhat(s) - 16 * mp.sqrt(2) * M2H(t)) / abs(M2H(t)))
log("7. hbar|W16 = sqrt8 gbar: max err %s;  fhat|W16 = 16 sqrt2 (sum H(8n-1)q^{8n-1} + N_H2): max rel err %s"
    % (mp.nstr(w7a, 3), mp.nstr(w7b, 3)))

with open(__file__.replace(".py", "_output.txt"), "w") as fh:
    fh.write("\n".join(OUT) + "\n")
