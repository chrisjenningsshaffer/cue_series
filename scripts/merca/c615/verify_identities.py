"""Symbolic / exact checks of every identity used in the proof (RESULTS.md, Section 5).
Output: verify_identities.out
"""
import time
import sympy as sp
from biv import Box, B_factors

t0 = time.time()
out = []
a, Q, z, u, w, X, U, v, t = sp.symbols('a Q z u w X U v t')


def qp(x, base, n):
    r = sp.Integer(1)
    for i in range(n):
        r *= (1 - x * base**i)
    return r


def g(m, aa):
    return (-1)**m * aa**(2 * m) * Q**(m * (m - 1) // 2) / qp(-aa, Q, m + 1)


def ok(expr):
    return sp.simplify(sp.together(expr)) == 0


# (L1) recurrences behind Ramanujan's partial theta identity (Lemma 1)
r1 = all(ok(a**3 * Q * g(m - 1, a * Q) + a * (1 + a) * Q**m * g(m, a)) for m in range(1, 9))
H = lambda m: (1 + a * Q**m) * g(m, a)
r2 = all(ok(H(m) - H(m + 1) - (1 + a * (1 + a) * Q**m) * g(m, a)) for m in range(0, 9))
r3 = ok(g(0, a) + H(1) - (1 - a))
out.append(f"(L1) a^3 Q g_(m-1)(aQ) = -a(1+a)Q^m g_m(a), m=1..8: {r1}")
out.append(f"(L1) H_m - H_(m+1) = (1+a(1+a)Q^m) g_m, m=0..8: {r2};  g_0 + H_1 = 1 - a: {r3}")

# (L1') exact integer series check of G(a;Q) = sum_m a^{3m} Q^{m(3m-1)/2}(1 - aQ^m) in Z[[a,Q]],
#       all coefficients with a-degree <= DEG and Q-degree <= DEG
DEG = 60
def zero2():
    return [[0] * (DEG + 1) for _ in range(DEG + 1)]
lhs = zero2()
for m in range(0, DEG // 2 + 1):
    c = zero2()
    if 2 * m <= DEG and m * (m - 1) // 2 <= DEG:
        c[2 * m][m * (m - 1) // 2] = (-1)**m
    for i in range(m + 1):          # divide by (1 + a Q^i)
        for A in range(1, DEG + 1):
            for B in range(i, DEG + 1):
                c[A][B] -= c[A - 1][B - i]
    for A in range(DEG + 1):
        for B in range(DEG + 1):
            lhs[A][B] += c[A][B]
rhs = zero2()
m = 0
while 3 * m <= DEG:
    e = m * (3 * m - 1) // 2
    if e <= DEG:
        rhs[3 * m][e] += 1
    if 3 * m + 1 <= DEG and e + m <= DEG:
        rhs[3 * m + 1][e + m] -= 1
    m += 1
bad = lhs != rhs
out.append(f"(L1') G(a;Q) = sum a^(3m) Q^(m(3m-1)/2)(1-aQ^m), all a^i Q^j with i,j <= {DEG}: {not bad}")

# (P) pairing: g_{2j}(a)+g_{2j+1}(a) = a^{4j} Q^{j(2j-1)} (1 + aQ^{2j+1} - a^2 Q^{2j}) / (-a;Q)_{2j+2}
pr = all(ok(g(2 * j, a) + g(2 * j + 1, a)
            - a**(4 * j) * Q**(j * (2 * j - 1)) * (1 + a * Q**(2 * j + 1) - a**2 * Q**(2 * j)) / qp(-a, Q, 2 * j + 2))
         for j in range(0, 6))
out.append(f"(P) pairing identity, j=0..5: {pr}")

# (T) tail identity: -sum_{|n|>=K+1} A_n = q^alpha [Gs(a_-) - z^{6K+5} Gs(a_+)], as multisets of monomials
def tail_ok(K, NMAX=40):
    lhs = {}
    for n in range(K + 1, NMAX):
        for nn in (n, -n):
            b = nn * (3 * nn + 1) // 2
            for (ez, c) in ((-3 * nn, -1), (3 * nn + 1, +1)):
                lhs[(b, ez)] = lhs.get((b, ez), 0) + c
    rhs = {}
    P0 = (K + 1) * (3 * K + 2) // 2
    for mm in range(0, NMAX - K - 1):
        for (sgn, zsh) in ((+1, 0), (-1, 6 * K + 5)):
            # a_- = Q^{K+1}/z, a_+ = Q^{K+1} z
            ez_a = -1 if sgn == 1 else 1
            base_Q = P0 + 3 * mm * (K + 1) + mm * (3 * mm - 1) // 2
            base_z = -(3 * K + 2) + zsh + 3 * mm * ez_a
            for (dQ, dz, c) in ((0, 0, 1), (K + 1 + mm, ez_a, -1)):
                key = (base_Q + dQ, base_z + dz)
                rhs[key] = rhs.get(key, 0) + sgn * c
    lhs = {k_: c for k_, c in lhs.items() if c}
    rhs = {k_: c for k_, c in rhs.items() if c}
    # compare monomials of Q-degree below the truncation point
    cut = (NMAX - 1) * (3 * (NMAX - 1) - 1) // 2
    L_ = {k_: c for k_, c in lhs.items() if k_[0] < cut}
    R_ = {k_: c for k_, c in rhs.items() if k_[0] < cut}
    return L_ == R_


tl = all(tail_ok(K) for K in range(0, 25))
out.append(f"(T) tail = q^alpha[G(a_-) - z^(6K+5) G(a_+)] (monomial multisets), K=0..24: {tl}")

# (S) Lemma 2: subset expansion, M = 1..4, w = z^L symbolic, [C]_z = (1-z^C)/(1-z)
def lemma2(M):
    xs = sp.symbols(f'x0:{M}')
    D_ = (1 - z)
    P_ = 1
    for xi in xs:
        D_ *= (1 - xi) * (1 - z**2 * xi)
        P_ *= (1 - xi**2) * (1 - z**4 * xi**2)
    Delta = (1 + U - X) / sp.prod([1 + xi for xi in xs]) - w * (1 + U * z**2 - X * z**4) / sp.prod([1 + z**2 * xi for xi in xs])
    rhs = 0
    from itertools import combinations
    for r in range(M + 1):
        for I in combinations(range(M), r):
            yI = sp.prod([z**2 * xs[i] for i in I])
            zC = w * z**(-2 * r)
            br = lambda e: (1 - zC * z**e) / (1 - z)
            rhs += yI * (br(0) + U * br(2) - X * br(4))
    return ok(Delta / D_ - rhs / P_)


l2 = all(lemma2(M) for M in range(1, 5))
out.append(f"(S) Lemma 2 (subset expansion), M=1..4, symbolic z^L: {l2}")

# brackets with w = z^C
br = lambda e: (1 - w * z**e) / (1 - z)   # [C+e]_z
Y = X * z**4
# (W1) K>=1: W_C(U, X=Uv) = [C](1-Y) + U[C+2](1-v) + Y[C-2]
Xv = U * v
Yv = Xv * z**4
w1 = ok((br(0) + U * br(2) - Xv * br(4)) - (br(0) * (1 - Yv) + U * br(2) * (1 - v) + Yv * br(-2)))
out.append(f"(W1) W_C(U,Uv) = [C](1-Y) + U[C+2](1-v) + Y[C-2]: {w1}")
# (W0) K=0: U = Xz: W_C = [C] - X(1+z^{C+3}) = (1-X)(1-Y) J_C,
#      J_C = z^{C-1}/(1-X) + 1/(1-Y) + (z+...+z^{C-2})/((1-X)(1-Y))  (C>=2)
W0 = br(0) + X * z * br(2) - X * br(4)
w0a = ok(W0 - (br(0) - X * (1 + w * z**3)))
inner = (z - w / z) / (1 - z)     # z + ... + z^{C-2}
JC = w / z / (1 - X) + 1 / (1 - Y) + inner / ((1 - X) * (1 - Y))
w0b = ok(W0 - (1 - X) * (1 - Y) * JC)
out.append(f"(W0) U=Xz: W_C = [C] - X(1+z^(C+3)): {w0a};  W_C = (1-X)(1-Y)J_C: {w0b}")

# (J0) K=0, j=0 special case: X = Q^2/z^2, b = Q^4/z^2, E = (1-X)(1-Xz^4)
Xs = Q**2 / z**2
bs = Q**4 / z**2
E = (1 - Xs) * (1 - Xs * z**4)


def Jc(C):
    return (sum(z**i for i in range(C)) - Xs * (1 + z**(C + 3))) / E


j1 = ok(Jc(1) - (1 - Q**4 / E))
j3 = ok(Jc(3) - ((z + z**2) / (1 - Xs) + 1 / (1 - Xs * z**4) + Xs * z**5 / E))
lhs = (Jc(5) + (Q * z + Q**2 * z) * Jc(3) + Q**3 * z**2 * Jc(1)) / ((1 - bs) * (1 - bs * z**4))
J5 = z**4 / (1 - Xs) + 1 / (1 - Xs * z**4) + (z + z**2 + z**3) / E
J3 = z**2 / (1 - Xs) + 1 / (1 - Xs * z**4) + z / E
rhs = ((J5 + Q**2 * z * J3 + Q**3 * z**2 + Q * z * ((z + z**2) / (1 - Xs) + 1 / (1 - Xs * z**4)))
       / ((1 - bs) * (1 - bs * z**4)) + Q * z * Xs * z**5 / (E * (1 - bs * z**4)))
j17 = ok(lhs - rhs)
j5 = ok(Jc(5) - J5) and ok(Jc(3) - J3)
out.append(f"(J0) J_1 = 1 - Q^4/E: {j1}; J_3 split: {j3}; J_5, J_3 general split: {j5}; final formula (3.17): {j17}")

# (M) monomial bookkeeping in (x,u): z = x, Q = xu. All denominators/prefactors used are listed
#     with their (x,u)-exponents in verify_proof.py, which asserts nonnegativity and B-membership.
out.append("(M) denominator exponents / B-membership: asserted inside verify_proof.py (see verify_proof.out)")
out.append(f"ALL OK: {all([r1, r2, r3, not bad, pr, tl, l2, w1, w0a, w0b, j1, j3, j5, j17])}")
out.append(f"# time {time.time()-t0:.1f}s")
open('verify_identities.out', 'w').write("\n".join(out) + "\n")
print("\n".join(out))
