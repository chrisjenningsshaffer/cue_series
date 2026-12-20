"""Lemma 5 (GAPS.md section 1): the non-holomorphic remainder is a period integral.

Claim (proved in GAPS.md, Prop. 1.2):  at tau = (h + i z)/k, with the notation of Lemma 3 of RESULTS.md,
    H(tau) := G(tau) - K (i z2)^{-1/2} X^{-alpha0^2/2} [ mu(u0,v0;T') + (i/2) R_hol(u0-v0;T') ] - 1/2
            = (i/2) J(T),     J(T) := int_{rho}^{i oo} g(w) (-i(w+T))^{-1/2} dw,   rho = -h2/k2,
where g(w) = g_{1,1/2-beta}(w) = sum_{nu in Z} nu (-1)^nu e(-nu beta) e^{pi i nu^2 w}  (Zwegers' unary theta)
and R_hol includes the boundary half-integer (sgn 0 = 0 convention), as in circle.py.

Part A checks the identity H = (i/2) J against the q-series for G (independent of Lemma 3).
Part B measures sup |J| / k2^{1/2} on Farey arcs (the bound J << k^{1/2} of Prop. 1.3),
and the constant M_g = sup_{x,t} t^{3/4}|g(x+it)| used in the proof.
Writes lemma5_period_output.md.
"""
import sys, time
from fractions import Fraction as Fr
from math import gcd, lcm
import mpmath as mpm
from mpmath import mp, mpf, mpc, pi, sqrt, exp
import circle, zw
from fast import fm, e

I = mpc(0, 1)


def Gdirect(beta, tau):
    q = zw.e(tau)
    M = int(sqrt(mpf(2.3 * mp.dps + 20) / (2 * pi * mpm.im(tau)))) + 10
    A = sum((-1) ** n * q ** (n * n) / (1 - e(beta) * q ** (2 * n)) for n in range(-M, M + 1))
    return zw.eta(2 * tau) / zw.eta(tau) ** 2 * A


class Theta:
    """g(rho + i t) for rho = -h2/k2, by the direct series or by Poisson summation (whichever is shorter)."""

    def __init__(self, beta, h2, k2):
        self.beta, self.h2, self.k2 = beta, h2, k2
        c = beta.denominator
        self.M = M = lcm(2 * c, 2 * k2)
        phi = [(-1) ** r * e(-r * beta) * e(Fr(-r * r * h2, 2 * k2)) for r in range(M)]
        self.phi = phi
        # hat phi(l) = sum_r phi(r) e(l r / M), l mod M
        self.hat = [sum(phi[r] * e(Fr(l * r, M)) for r in range(M)) for l in range(M)]
        self.D = mpf(2.3) * mp.dps + 10

    def __call__(self, t):
        t = mpf(t)
        n_dir = sqrt(self.D / (pi * t)) + 2
        n_poi = self.M * sqrt(self.D * t / pi) + 2
        if n_dir <= n_poi:
            s = mpc(0)
            for nu in range(1, int(n_dir) + 1):
                ph = (-1) ** nu * e(Fr(-nu * self.h2, 2 * self.k2) * nu)
                s += nu * exp(-pi * nu * nu * t) * (ph * e(-nu * self.beta) - ph * e(nu * self.beta))
            return s
        M = self.M
        s = mpc(0)
        for l in range(1, int(n_poi) + 1):
            w = l * exp(-pi * l * l / (M * M * t))
            s += w * (self.hat[l % M] - self.hat[(-l) % M])
        return -I / (M * M * t ** mpf(1.5)) * s


class ThetaF:
    """Double-precision version of Theta (used for the size measurements of Part B)."""

    def __init__(self, beta, h2, k2):
        import cmath
        self.cm = cmath
        c = beta.denominator
        self.M = M = lcm(2 * c, 2 * k2)
        b = float(beta)
        self.phi = [(-1) ** r * cmath.exp(2j * cmath.pi * (-r * b - ((r * r * h2) % (2 * k2)) / (2 * k2))) for r in range(M)]
        self.hat = {}
        self.h2, self.k2, self.b = h2, k2, b
        self.D = 2.3 * 16 + 10

    def H(self, l):
        l %= self.M
        if l not in self.hat:
            M = self.M; cm = self.cm
            self.hat[l] = sum(self.phi[r] * cm.exp(2j * cm.pi * ((l * r) % M) / M) for r in range(M))
        return self.hat[l]

    def __call__(self, t):
        import math
        t = float(t); cm = self.cm
        n_dir = math.sqrt(self.D / (math.pi * t)) + 2
        n_poi = self.M * math.sqrt(self.D * t / math.pi) + 2
        if n_dir <= n_poi:
            s = 0j
            for nu in range(1, int(n_dir) + 1):
                ph = (-1) ** nu * cm.exp(-2j * cm.pi * ((nu * nu * self.h2) % (2 * self.k2)) / (2 * self.k2))
                s += nu * math.exp(-math.pi * nu * nu * t) * (ph * cm.exp(-2j * cm.pi * nu * self.b) - ph * cm.exp(2j * cm.pi * nu * self.b))
            return mpc(s)
        M = self.M
        s = 0j
        for l in range(1, int(n_poi) + 1):
            s += l * math.exp(-math.pi * l * l / (M * M * t)) * (self.H(l) - self.H(-l))
        return mpc(-1j / (M * M * t ** 1.5) * s)


def J_integral(th, z2, k2):
    a = z2 / k2
    f = lambda t: th(t) / sqrt(t + a)
    k2f = mpf(k2)
    pts = [0, mpf(1) / (4 * k2f ** 2), mpf(1) / k2f ** 2, mpf(1) / k2f, mpf(1) / 4, 1, 3, mpm.inf]
    pts = sorted(set(pts))
    return I * mpm.quad(f, pts)


def transformed_hol(beta, h, k, z):
    _, inf = circle.principal_part(beta, h, k)
    g, k2, h2p = inf['g'], inf['k2'], inf['h2p']
    z2 = 2 * z / g
    Tp = (h2p + I / z2) / k2
    u0 = fm(inf['au0']) * Tp + fm(inf['bu0']); v0 = fm(inf['av0']) * Tp + fm(inf['bv0'])
    K = circle.e(inf['K0ph'] + inf['redph']) * inf['sign']
    a0 = inf['alpha0']
    Xp = lambda ex: exp(2 * pi * I * fm(ex) * Tp)
    val = zw.mu(u0, v0, Tp)
    bw = inf['bu0'] - inf['bv0']
    for nuv in (Fr(-1, 2), Fr(1, 2)):
        s1 = 1 if nuv > 0 else -1
        x = nuv + a0
        s2 = (x > 0) - (x < 0)
        if s1 != s2:
            ex = -nuv * nuv / 2 - nuv * a0
            ph = (-1) ** ((nuv - Fr(1, 2)).numerator % 2)
            val += (I / 2) * (s1 - s2) * ph * e(-nuv * bw) * Xp(ex)
    return K * (I * z2) ** (-mpf(1) / 2) * Xp(-a0 * a0 / 2) * val, inf


def partA(out):
    mp.dps = zw.mp.dps = circle.mp.dps = 34
    out.append("## Part A: H(tau) = (i/2) J(T), G from its q-series\n")
    out.append("| beta | h/k | z | abs(H) | abs(H - (i/2)J) |")
    out.append("|---|---|---|---|---|")
    worst = mpf(0); count = 0
    for beta in (Fr(1, 3), Fr(2, 5), Fr(1, 4), Fr(1, 7), Fr(5, 6), Fr(3, 8)):
        for (h, k) in ((0, 1), (1, 2), (1, 3), (2, 3), (1, 4), (2, 5), (3, 7), (1, 6), (5, 8), (4, 9), (7, 10), (5, 12), (3, 13)):
            for z in (mpc('0.35', '-0.2'), mpc('0.12', '0.3')):
                tau = (h + I * z) / k
                G = Gdirect(beta, tau)
                Ht, inf = transformed_hol(beta, h, k, z)
                H = G - Ht - mpf(1) / 2
                g, k2, h2 = inf['g'], inf['k2'], inf['h2']
                th = Theta(beta, h2, k2)
                J = J_integral(th, 2 * z / g, k2)
                d = abs(H - I / 2 * J)
                worst = max(worst, d); count += 1
                out.append(f"| {beta} | {h}/{k} | {mpm.nstr(z, 3)} | {mpm.nstr(abs(H), 6)} | {mpm.nstr(d, 3)} |")
    out.append(f"\n{count} cases; max abs(H - (i/2)J) = {mpm.nstr(worst, 3)}\n")
    return worst


def partB(out, Kmax=60):
    mp.dps = zw.mp.dps = circle.mp.dps = 15
    out.append("## Part B: size of J on Farey arcs of order N = Kmax\n")
    out.append("tau = h/k + i/N^2 + phi, z = k/N^2 - i k phi, phi in {-1/(kN), 0, 1/(kN)}; T = 2 tau.\n")
    out.append("| beta | N | max abs(J)/sqrt(k2) | at (h,k,phi-index) | max abs(J)*abs(z)^(1/2) |")
    out.append("|---|---|---|---|---|")
    for beta in (Fr(1, 3), Fr(1, 5), Fr(2, 5), Fr(1, 4)):
        N = Kmax
        worst = mpf(0); arg = None; worst2 = mpf(0)
        for k in range(1, N + 1):
            g = gcd(2, k)
            hs = [h for h in range(k) if gcd(h, k) == 1]
            if len(hs) > 6:   # sample h: first, last, and a spread
                step = max(1, len(hs) // 6)
                hs = sorted(set(hs[::step] + [hs[-1]]))
            for h in hs:
                h2, k2 = 2 * h // g, k // g
                th = ThetaF(beta, h2, k2)
                for ti, t in enumerate((-1, 0, 1)):
                    phi = mpf(t) / (k * N)
                    z = mpf(k) / N ** 2 - I * k * phi
                    J = J_integral(th, 2 * z / g, k2)
                    r = abs(J) / sqrt(k2)
                    if r > worst: worst = r; arg = (h, k, t)
                    worst2 = max(worst2, abs(J) * abs(z) ** 0.5)
        out.append(f"| {beta} | {N} | {mpm.nstr(worst, 4)} | {arg} | {mpm.nstr(worst2, 4)} |")
    # constant M_g = sup t^{3/4} |g(x+it)| sampled over x in [0,1) (rational grid) and t
    out.append("\nSampled sup of t^{3/4}|g(x+it)| over x = -h2/k2 (k2 <= 30) and t in a log grid:\n")
    out.append("| beta | sampled sup |")
    out.append("|---|---|")
    for beta in (Fr(1, 3), Fr(1, 5), Fr(2, 5), Fr(1, 4)):
        best = mpf(0)
        for k2 in range(1, 31):
            for h2 in range(k2):
                if gcd(h2, k2) != 1: continue
                th = ThetaF(beta, h2, k2)
                for j in range(-40, 9):
                    t = mpf(10) ** (mpf(j) / 8)
                    best = max(best, t ** mpf(0.75) * abs(th(t)))
        out.append(f"| {beta} | {mpm.nstr(best, 4)} |")
    out.append("")


if __name__ == "__main__":
    t0 = time.time()
    out = ["# lemma5_period.py output\n"]
    partA(out)
    tA = time.time() - t0
    out.append(f"Part A run time: {tA:.0f} s\n")
    Kmax = int(sys.argv[1]) if len(sys.argv) > 1 else 60
    partB(out, Kmax)
    out.append(f"Total run time: {time.time() - t0:.0f} s\n")
    open("lemma5_period_output.md", "w").write("\n".join(out))
    print("\n".join(out))
