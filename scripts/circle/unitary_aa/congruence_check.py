"""Numerical checks for PROOF.md, Part 3 (levels of rho_u and rho_V).

All checks evaluate the actual functions at tau = -D/C + i/|C| (so that tau and gamma tau both have Im = 1/|C|).
j_theta(gamma, tau) := theta(gamma tau)/theta(tau), theta(tau) = sum_n q^{n^2}; on Gamma_1(4) this is the theta
splitting gamma -> (gamma, j_theta(gamma, .)) of Mp2(Z) (Lemma 5.1).
 (1) eta(gamma tau)/eta(tau) = j_theta(gamma,tau)                for gamma in Gamma(24)        [Lemma 5.2(a)]
 (2) theta(gamma tau/2)/theta(tau/2) = eta(gamma tau)^3/((c tau+d) eta(tau)^3)   for gamma in Gamma(8)  [Lemma 5.2(b)]
 (3) h_x(gamma tau)/h_x(tau) = j_theta(gamma,tau) for the mu~ torsion functions h_x, gamma in Gamma(8c^2)  [Prop. 5.5]
 (4) every slot function of V (E, O, O') satisfies f(gamma tau)/f(tau) = j_theta for gamma in Gamma(16c^2);
     and some slot fails for some gamma in Gamma(8c^2)                                       [Thm 5.6]
 (5) rho_u: M_u(gamma) = I exactly for gamma in Gamma(2u^2) (exact Fractions, vvmf.rho_entry)  [Prop. 5.3]
 (6) fhat_x(gamma tau)/fhat_x(tau) = j_theta for gamma in Gamma(lcm(2u^2,24))               [Cor. 5.4]
"""
import sys, random, time
from fractions import Fraction as Fr
from math import gcd
sys.path.insert(0, '../overpartition_rank'); sys.path.insert(0, '../rank_composite')
import mpmath as mpm
from mpmath import mp, mpf, mpc
mp.dps = 30
import zw
zw.mp = mp
I = mpc(0, 1)
random.seed(20261219)
OUT = []
def log(s):
    print(s, flush=True); OUT.append(s)

def theta(tau):
    y = mpm.im(tau); M = int(mpm.sqrt(mp.dps*2.4/(2*mpm.pi*y)))+3
    return 1 + 2*mpm.fsum(mpm.expjpi(2*n*n*tau) for n in range(1, M+1))
def eta(tau):
    y = mpm.im(tau); M = int(mpm.sqrt(mp.dps*2.4*24/(2*mpm.pi*y))/6)+3
    return mpm.fsum((-1)**n*mpm.expjpi(2*tau*(6*n+1)**2/mpf(24)) for n in range(-M, M+1))

def rand_gamma(N, cmult=(1, 2, 3)):
    """random gamma = (A,B,C,D) in Gamma(N) with C = N*t > 0, t small, D = 1 + N*i"""
    while True:
        t = random.choice(cmult); C = N*t
        i = random.randint(-6, 6); D = 1 + N*i
        if gcd(C, D) != 1: continue
        j = (-i*pow(D, -1, C)) % C
        A = 1 + N*j
        num = A*D - 1
        assert num % C == 0
        B = num//C
        assert B % N == 0 and A*D - B*C == 1
        return (A, B, C, D)
def mob(g, tau):
    A, B, C, D = g; return (A*tau+B)/(C*tau+D)
def pt(g):
    A, B, C, D = g; return mpf(-D)/C + I/abs(C)
def jth(g, tau): return theta(mob(g, tau))/theta(tau)

def check(label, f, gs, mult):
    worst = 0
    for g in gs:
        mp.dps = 30 + int(0.75*abs(g[2]))
        tau = pt(g)
        r = f(mob(g, tau))/f(tau)
        worst = max(worst, abs(r/mult(g, tau) - 1))
    log('%s: %d elements, max |ratio - 1| = %s' % (label, len(gs), mpm.nstr(worst, 3)))
    return worst

t0 = time.time()
# (1)
gs = [rand_gamma(24) for _ in range(8)]
check('(1) eta vs theta multiplier on Gamma(24)', eta, gs, jth)
gs12 = [rand_gamma(12) for _ in range(8)]
mp.dps = 60
w = max(abs(eta(mob(g, pt(g)))/eta(pt(g))/jth(g, pt(g)) - 1) for g in gs12)
log('    contrast Gamma(12): max |ratio - 1| = %s (nonzero: Gamma(12) does not suffice)' % mpm.nstr(w, 3))
# (2)
gs = [rand_gamma(8) for _ in range(8)]
check('(2) theta(tau/2) vs eta^3/(c tau+d) on Gamma(8)', lambda t: theta(t/2), gs,
      lambda g, t: (eta(mob(g, t))/eta(t))**3/(g[2]*t+g[3]))
# (3) torsion functions of mu~:  h_x(tau) = e(-(A^2 tau + A B)/2) mu~(a tau + b, a' tau + b'; tau), A=a-a', B=b-b'
def h(x, tau):
    (a, b), (a2, b2) = x
    A, B = a-a2, b-b2
    return mpm.expjpi(-(A*A*tau + A*B))*zw.mut(a*tau+b, a2*tau+b2, tau)
for c in (3, 5):
    xs = [((Fr(x, c), Fr(y, c)), v) for (x, y) in [(1, 0), (0, 1), (1, 2), (2, 1)] for v in [(Fr(1, 2), Fr(0)), (Fr(0), Fr(1, 2)), (Fr(1, 2), Fr(1, 2))]]
    gs = [rand_gamma(8*c*c, (1,)) for _ in range(3)]
    worst = 0
    for x in xs:
        xx = ((mpf(x[0][0].numerator)/x[0][0].denominator, mpf(x[0][1].numerator)/x[0][1].denominator),
              (mpf(x[1][0].numerator)/x[1][0].denominator, mpf(x[1][1].numerator)/x[1][1].denominator))
        for g in gs:
            mp.dps = 30 + int(0.75*abs(g[2])); tau = pt(g)
            worst = max(worst, abs(h(xx, mob(g, tau))/h(xx, tau)/jth(g, tau) - 1))
    log('(3) c=%d: mu~ torsion functions h_x, %d points x %d elements of Gamma(8c^2): max |ratio/j_theta - 1| = %s'
        % (c, len(xs), len(gs), mpm.nstr(worst, 3)))
# (4) slot functions of V, as in ../overpartition_rank/rho_V.py
import rho_V
rho_V.ONORM[0] = 1/mpm.sqrt(2)
for c in (3, 5):
    sl = rho_V.slots(c)
    sample = [s for s in sl if s[1] in (0, 1)][:9]
    gs = [rand_gamma(16*c*c, (1,)) for _ in range(2)]
    worst = 0
    for s in sample:
        for g in gs:
            mp.dps = 30 + int(0.75*abs(g[2])); tau = pt(g)
            worst = max(worst, abs(rho_V.fval(s, mob(g, tau), c)/rho_V.fval(s, tau, c)/jth(g, tau) - 1))
    log('(4) c=%d: %d slots x %d elements of Gamma(16c^2): max |ratio/j_theta - 1| = %s' % (c, len(sample), len(gs), mpm.nstr(worst, 3)))
    # Gamma(8c^2) but not Gamma(16c^2): some slot should fail
    g = None
    while g is None:
        g0 = rand_gamma(8*c*c, (1,))
        if any(v % (16*c*c) for v in (g0[0]-1, g0[1], g0[2], g0[3]-1)): g = g0
    mp.dps = 30 + int(0.75*abs(g[2])); tau = pt(g)
    devs = [(s, abs(rho_V.fval(s, mob(g, tau), c)/rho_V.fval(s, tau, c)/jth(g, tau) - 1)) for s in sample]
    log('    contrast gamma=%s in Gamma(8c^2)\\Gamma(16c^2): deviations by slot type: %s' %
        (g, ', '.join('%s%s:%s' % (s[0], s[1:], mpm.nstr(d, 2)) for s, d in devs)))
# (5) rho_u exact
import vvmf
for u in (4, 5, 6, 8, 9, 10, 12, 46):
    X = vvmf.points(u); bad = 0; cnt = 0
    for _ in range(25):
        N = 2*u*u
        A, B, C, D = rand_gamma(N, (1, 2, 5))
        g = (A, B, C, D)
        for x in X:
            y, t = vvmf.rho_entry(x, g)
            tM = (t + vvmf.psi_eta(g)) % 1
            cnt += 1
            if y != tuple(x) or tM != 0: bad += 1
    # sharpness: gamma in Gamma(u^2)
    bad2 = 0
    for _ in range(25):
        g = rand_gamma(u*u, (1, 3))
        for x in X:
            y, t = vvmf.rho_entry(x, g)
            if y != tuple(x) or (t + vvmf.psi_eta(g)) % 1 != 0: bad2 += 1; break
    log('(5) u=%d: M_u(gamma) = I on Gamma(2u^2): %d failures in %d (point, gamma) pairs; on Gamma(u^2): %d of 25 elements give M_u != I'
        % (u, bad, cnt, bad2))
# (6) fhat_x with theta multiplier on Gamma(lcm(2u^2,24))
for u in (4, 6, 5):
    N = 2*u*u*24//gcd(2*u*u, 24)
    X = vvmf.points(u)[:6]
    gs = [rand_gamma(N, (1,)) for _ in range(2)]
    worst = 0
    for x in X:
        for g in gs:
            mp.dps = 30 + int(0.75*abs(g[2])); vvmf.mp.mp.dps = mp.dps; tau = pt(g)
            f = lambda t: vvmf.fhat(x[0], x[1], t)
            worst = max(worst, abs(f(mob(g, tau))/f(tau)/jth(g, tau) - 1))
    log('(6) u=%d: fhat_x, %d points x %d elements of Gamma(%d): max |ratio/j_theta - 1| = %s' % (u, len(X), len(gs), N, mpm.nstr(worst, 3)))
log('run time %.0f s' % (time.time()-t0))
open('congruence_check_output.txt', 'w').write('\n'.join(OUT)+'\n')
