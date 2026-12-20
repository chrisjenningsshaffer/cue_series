"""The representation rho_V of Mp2(Z) carried by the completed functions  (GAPS.md section 3).

Slots (c odd, (x,y) a primitive c-torsion pair mod c, taken modulo (x,y) ~ (-x,-y)):
   E_(x,y)(tau)  = X^{-(a-1/2)^2/2} mu~(aT+b, T/2; T),   T = 2 tau,  X = e(T)
   O_(x,y)(tau)  = X^{-a^2/2}       mu~(aT+b, 1/2; T),   T = tau/2, X = e(T)
   O'_(x,y)(tau) = O_(x,y)(tau+1)
with a = x/c, b = y/c and mu~ = mu + (i/2)R Zwegers' completion.  G^_beta := G_beta - G_R = -i e(beta/2) E_(0,j) for beta=j/c.

Convention (Andersen-Anderson (2.3), weight k=1/2):  f_alpha(g tau) = phi(tau) sum_beta rho_{alpha beta}(g) f_beta(tau),
for g = (gamma, phi) in Mp2(Z).  rho(T), rho(S) are found by matching function values (they are monomial).

Checks written to rho_V_output_c<c>.md:
  (1) rho(T), rho(S) monomial with unimodular entries (so rho is unitary), relations S^2 = (ST)^3 = Z, rho(Z) = -i;
  (2) order of rho(T); rho(gamma~) = (c/d) I for random gamma in Gamma(L) (theta splitting), L = 16 c^2;
  (3) Lemma 3 of RESULTS.md = the matrix entries of rho: for every h/k (k <= KMAX) the factor K_{h,k}
      equals the rho-entry computed from words in S and T;  hence the Kloosterman sums A_{k,lambda}(beta;n)
      of Conjecture 4 are the Kloosterman sums of rho (row of G^_beta);
  (4) the slot that rho(S) attaches to G^_beta and its T^{2c}-eigenvalue (exponent class used in Lemma 3.6).
"""
import sys, time, random
from fractions import Fraction as Fr
from math import gcd
import mpmath as mpm
from mpmath import mp, mpf, mpc, pi, sqrt, exp
import zw, circle
from fast import fm, e

I = mpc(0, 1)
ONORM = [mpf(1)]   # normalization of the O, O' slots; set to 1/sqrt(2) in main() (makes rho unitary)


def canon(x, y, c):
    p = (x % c, y % c); q = ((-x) % c, (-y) % c)
    return min(p, q)


def slots(c):
    P = sorted({canon(x, y, c) for x in range(c) for y in range(c) if gcd(gcd(x, y), c) == 1})
    return [(f, x, y) for f in ('E', 'O', 'Op') for (x, y) in P]


def fval(s, tau, c):
    f, x, y = s
    a, b = mpf(x) / c, mpf(y) / c
    if f == 'E':
        T = 2 * tau
        return exp(2 * pi * I * (-(a - mpf(1) / 2) ** 2 / 2) * T) * zw.mut(a * T + b, T / 2, T)
    if f == 'Op':
        tau = tau + 1
    T = tau / 2
    return ONORM[0] * exp(2 * pi * I * (-a * a / 2) * T) * zw.mut(a * T + b, mpf(1) / 2, T)


class Rep:
    """monomial matrix: rho e_beta = ph[beta] e_{sig[beta]}  (so rho_{sig[beta], beta} = ph[beta])."""

    def __init__(self, sig, ph):
        self.sig, self.ph = sig, ph

    def __mul__(self, o):
        n = len(self.sig)
        return Rep([self.sig[o.sig[b]] for b in range(n)], [o.ph[b] * self.ph[o.sig[b]] for b in range(n)])

    def inv(self):
        n = len(self.sig); sig = [0] * n; ph = [0] * n
        for b in range(n):
            sig[self.sig[b]] = b; ph[self.sig[b]] = 1 / self.ph[b]
        return Rep(sig, ph)

    def scal(self, s):
        return Rep(list(self.sig), [p * s for p in self.ph])

    def row(self, a):
        """the unique nonzero entry in row a: (beta, value)."""
        b = self.sig.index(a)
        return b, self.ph[b]

    def dist_id(self, s=1):
        return max([abs(self.ph[b] - s) if self.sig[b] == b else mpf(1e9) for b in range(len(self.sig))])


def find_monomial(S, c, gmap, phi, pts):
    """rho(g) from f_alpha(g tau) = phi(tau) rho_{alpha beta} f_beta(tau)."""
    n = len(S)
    vals = {p: [fval(s, p, c) for s in S] for p in pts}
    gv = {p: [fval(s, gmap(p), c) / phi(p) for s in S] for p in pts}
    sig = [None] * n; ph = [None] * n
    for al in range(n):
        found = None
        for be in range(n):
            r = [gv[p][al] / vals[p][be] for p in pts]
            if all(abs(r[i] - r[0]) < mpf(10) ** (-mp.dps + 8) for i in range(1, len(r))):
                found = (be, r[0]); break
        assert found is not None, ("no match", S[al])
        be, r = found
        sig[be] = al; ph[be] = r
    assert None not in sig
    return Rep(sig, ph)


def word(g, rT, rS):
    """rho(gamma~) for gamma~ = (gamma, principal sqrt(c tau + d)), via a word in S and T."""
    tau0 = mpc('0.1234', '1.0731')
    a, b, cc, d = g

    def rec(a, b, cc, d):
        # returns (Rep, phi(tau0)) for the word lift of (a b; cc d)
        if cc == 0:
            if a == 1:
                return rT_pow(b), mpc(1)
            # -T^{-b} = Z T^{-b}: Z = (-I, i)
            R, ph = rT_pow(-b), mpc(1)
            return Z * R, I * ph
        q = (2 * a + cc) // (2 * cc) if cc > 0 else (-2 * a - cc) // (-2 * cc)   # nearest integer to a/cc
        a1, b1 = a - q * cc, b - q * d
        # (a1 b1; cc d) = S (cc d; -a1 -b1)
        R2, ph2 = rec(cc, d, -a1, -b1)
        t2 = mobius((cc, d, -a1, -b1), tau0)
        return rT_pow(q) * rS * R2, sqrt(t2) * ph2

    def mobius(m, t):
        return (m[0] * t + m[1]) / (m[2] * t + m[3])

    cacheT = {}

    def rT_pow(m):
        if m not in cacheT:
            R = Rep(list(range(len(rT.sig))), [mpc(1)] * len(rT.sig))
            base = rT if m >= 0 else rT.inv()
            for _ in range(abs(m)):
                R = base * R
            cacheT[m] = R
        return cacheT[m]

    Z = rS * rS
    R, ph = rec(a, b, cc, d)
    princ = sqrt(cc * tau0 + d)
    eps = ph / princ
    assert abs(abs(eps) - 1) < 1e-20 and min(abs(eps - 1), abs(eps + 1)) < 1e-15, eps
    if abs(eps + 1) < 1e-10:
        R = R * (Z * Z)    # (I,-1) = Z^2
    return R


def kron(cc, d):
    """Kronecker symbol (c/d) for d odd positive, as used in nu_theta."""
    return mpm.mpf(int(__import__('sympy').jacobi_symbol(cc % d, d))) if d > 1 else 1


def main(c, KMAX):
    t0 = time.time()
    mp.dps = zw.mp.dps = circle.mp.dps = 30
    ONORM[0] = 1 / sqrt(2)
    S = slots(c); n = len(S)
    idx = {s: i for i, s in enumerate(S)}
    out = [f"# rho_V for c = {c}\n", f"{n} slots (families E, O, O' times {n // 3} primitive torsion pairs mod +-); O and O' slots scaled by 1/sqrt(2)\n"]
    pts = [mpc('0.2113', '0.9871'), mpc('-0.3471', '1.1213'), mpc('0.0517', '0.8123')]
    rT = find_monomial(S, c, lambda t: t + 1, lambda t: mpc(1), pts)
    rS = find_monomial(S, c, lambda t: -1 / t, lambda t: sqrt(t), pts)
    mods = max(max(abs(abs(p) - 1) for p in rT.ph), max(abs(abs(p) - 1) for p in rS.ph))
    out.append(f"(1) rho(T), rho(S) found as monomial matrices; max | |entry| - 1 | = {mpm.nstr(mods, 3)}  (unitary)")
    Z = rS * rS
    ST3 = (rS * rT) * (rS * rT) * (rS * rT)
    out.append(f"    rho(S)^2 = {mpm.nstr(Z.ph[0], 6)} * I ? dist = {mpm.nstr(Z.dist_id(Z.ph[0]), 3)};  rho(Z) = -i: dist = {mpm.nstr(Z.dist_id(-I), 3)}")
    out.append(f"    (rho(S)rho(T))^3 = rho(S)^2: dist = {mpm.nstr(max(abs(ST3.ph[b] - Z.ph[b]) if ST3.sig[b] == Z.sig[b] else 1e9 for b in range(n)), 3)}")
    # order of rho(T)
    R = rT; order = 1
    while R.dist_id(1) > 1e-20:
        R = rT * R; order += 1
        if order > 10 ** 5: break
    out.append(f"(2) order of rho(T) = {order}  (16 c^2 = {16 * c * c})")
    # Gamma(L) check with theta splitting
    L = 16 * c * c
    random.seed(1)
    worst = mpf(0); worst1 = mpf(0); cnt = 0
    while cnt < 12:
        # random element of Gamma(L): product of generators T^L, (1 0; L 1) and conjugates
        A = [[1, 0], [0, 1]]
        for _ in range(4):
            g = random.choice([[[1, L], [0, 1]], [[1, 0], [L, 1]], [[1 + L, L], [-L, 1 - L]], [[1 - L, L], [-L, 1 + L]]])
            if random.random() < 0.5:
                g = [[g[1][1], -g[0][1]], [-g[1][0], g[0][0]]]
            A = [[A[0][0] * g[0][0] + A[0][1] * g[1][0], A[0][0] * g[0][1] + A[0][1] * g[1][1]],
                 [A[1][0] * g[0][0] + A[1][1] * g[1][0], A[1][0] * g[0][1] + A[1][1] * g[1][1]]]
        a, b, cc, d = A[0][0], A[0][1], A[1][0], A[1][1]
        if cc <= 0 or d <= 0: continue
        Rg = word((a, b, cc, d), rT, rS)
        kr = kron(cc, d)
        worst = max(worst, Rg.dist_id(kr)); worst1 = max(worst1, Rg.dist_id(1)); cnt += 1
    out.append(f"    rho(gamma~) = (c/d) I for {cnt} random gamma in Gamma({L}) (c>0,d>0): max dist = {mpm.nstr(worst, 3)} (to I: {mpm.nstr(worst1, 3)})")
    # (3) Lemma 3 factors versus rho-entries
    worst = mpf(0); cnt = 0
    for j in range(1, c):
        if gcd(j, c) != 1: continue
        beta = Fr(j, c)
        a0 = idx[('E',) + canon(0, j, c)]
        # normalization of the E slot relative to E_(0,j)
        cE = fval(S[a0], pts[0], c) / fval(('E', 0, j), pts[0], c)
        for k in range(1, KMAX + 1):
            for h in range(k):
                if gcd(h, k) != 1: continue
                terms, inf = circle.principal_part(beta, h, k)
                g, k2, h2p, (A_, B_, C_, D_) = inf['g'], inf['k2'], inf['h2p'], inf['gamma']
                if g == 1:
                    gam = (2 * h2p, B_, k, -h)           # T' = gamma(tau)/2
                    fam = 'O'
                else:
                    if B_ % 2 != 0:
                        continue                         # this choice of h2' does not lift; skip (other lift is equivalent)
                    gam = (h2p, B_ // 2, k, -h)          # T' = 2 gamma(tau)
                    fam = 'E'
                assert gam[0] * gam[3] - gam[1] * gam[2] == 1
                Rg = word(gam, rT, rS).inv()             # f(tau) = (iz)^{-1/2} rho(g~)^{-1} f(g tau)
                s, val = Rg.row(a0)
                x = int(inf['au0'] * c); y = int(inf['bu0'] * c)
                target = (fam,) + canon(x, y, c)
                assert S[s] == target, (h, k, S[s], target)
                # Lemma 3: G^ = K (i z2)^{-1/2} X^{-alpha0^2/2} mu~(u0,v0;T'),  z2 = 2z/g
                K = circle.e(inf['K0ph'] + inf['redph']) * inf['sign']
                lhs = K * (mpf(2) / g) ** (-mpf(1) / 2) / (ONORM[0] if fam == 'O' else 1)
                ratio_t = fval((fam, x, y), pts[1], c) / fval(target, pts[1], c)
                rhs = -I * e(beta / 2) / cE * val / ratio_t
                worst = max(worst, abs(lhs - rhs)); cnt += 1
    out.append(f"(3) Lemma 3 factor K_(h,k) (iz2/iz)^(-1/2) versus rho-entry from S,T words: {cnt} cusps (k <= {KMAX}, all coprime beta=j/{c}), max diff = {mpm.nstr(worst, 3)}")
    # (4) slot attached to G^_beta by rho(S)
    for j in range(1, c):
        if gcd(j, c) != 1: continue
        a0 = idx[('E',) + canon(0, j, c)]
        # row a0 of rho(S): f_a0(-1/tau) = sqrt(tau) rho_{a0,s} f_s(tau)
        s, val = rS.row(a0)
        # T^{2c} eigenvalue on slot s
        R2c = Rep(list(range(n)), [mpc(1)] * n)
        for _ in range(2 * c): R2c = rT * R2c
        assert R2c.sig[s] == s
        ev = R2c.ph[s]
        ex = mpm.arg(ev) / (2 * pi) / (2 * c)
        theta1 = Fr((c - 2 * j) ** 2, 16 * c * c)
        diff = (ex + fm(theta1)) * 2 * c
        out.append(f"(4) beta={j}/{c}: rho(S) maps the G^ slot to {S[s]}; exponents there lie in "
                   f"(arg/2pi + Z)/(2c) = {mpm.nstr(ex, 8)} + Z/{2 * c}; -(c-2j)^2/(16c^2) = {mpm.nstr(-fm(theta1), 8)}; "
                   f"difference x 2c = {mpm.nstr(diff, 6)} (integer?)")
    out.append(f"\nRun time: {time.time() - t0:.0f} s\n")
    open(f"rho_V_output_c{c}.md", "w").write("\n".join(out))
    print("\n".join(out))


if __name__ == "__main__":
    c = int(sys.argv[1]) if len(sys.argv) > 1 else 3
    KMAX = int(sys.argv[2]) if len(sys.argv) > 2 else 30
    main(c, KMAX)
