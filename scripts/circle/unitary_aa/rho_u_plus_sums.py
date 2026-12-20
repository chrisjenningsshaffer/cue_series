"""PROOF.md section 5.2 (corrected): GAPS-rank's circle-method c-sums are Kloosterman sums of rho_u^+ with
NO factor 2.

For x0 = (0, l/u), nu = n - 1/24, and each principal exponent m~ < 0, let Q = Q_{m~} in C^{X_u} be the vector of
q^{m~}-coefficients of the components fhat_y (vvmf.principal_part).  Checked:
 (a) Q is in V_{-i} = ker(rho_u(Z) + i) and rho_u(T) Q = e(m~) Q (exactly, in floating point to 1e-25);
 (b) GAPS's k-sum  G_k := e(1/8) sum_{h mod k}^* rho_u(g~_{h,k})_{x0,y} Q_y e((-m~ delta - nu h)/k),
     g_{h,k} = (h, beta; k, delta), y = r(x0 g_{h,k})  [as in ../rank_composite/g1_identify.py]
     equals S^{rho_u^+}_{Q, P e_{x0}}(m~, nu, c) for c = k AND c = -k, computed literally from (0.1):
     S = e(-sgn(c)/8) sum_{d mod |c|}^* < rho_u(g~)^{-1} Q, P e_{x0} > e((m~ a + nu d)/c),
     P = (1 + i rho_u(Z))/2 the orthogonal projection onto V_{-i};
 (c) the former claim "coset sums = 2 S^+" would instead give 2 S_Q (shown);
 (d) T_k^vec(n) = 2 i sin(pi l/u) (2 pi/k) sum_{m~} S_Q(m~,nu,k) (|m~|/nu)^{1/4} I_{1/2}(4 pi sqrt(|m~| nu)/k)
     equals Theorem C's T_k(n) (rc.kterm), i.e. the identification is consistent with GAPS's verified T_k^vec = T_k.
"""
import sys, math
from fractions import Fraction as Fr
sys.path.insert(0, '../rank_composite')
import mpmath as mp
mp.mp.dps = 30
import vvmf
from vvmf import rho_entry, principal_part, fr2mp
from rc import kterm

OUT = []
def log(s):
    print(s, flush=True); OUT.append(s)
def e(x): return mp.expj(2*mp.pi*x)

def rho_mat(u, X, idx, g):
    """monomial rho_u(g~) for the principal-branch lift: dict x -> (y, phase) with F_x(g tau) = phase*(c tau+d)^{1/2} F_y."""
    M = {}
    for x in X:
        y, t = rho_entry(x, g)
        M[x] = (y, e(fr2mp(t)))
    return M

def apply_inv(M, v):
    """(rho^{-1} v): rho_{x,y} = ph  =>  (rho^{-1})_{y,x} = conj(ph)."""
    w = {}
    for x, (y, ph) in M.items():
        w[y] = w.get(y, 0) + mp.conj(ph)*v.get(x, 0)
    return w

def inner(v, w):
    return mp.fsum(v.get(z, 0)*mp.conj(w.get(z, 0)) for z in set(v) | set(w))

def run(u, l, nlist, K):
    X = [tuple(x) for x in vvmf.points(u)]
    x0 = (Fr(0), Fr(l, u))
    PP = {y: principal_part(*y) for y in X}
    exps = sorted({m for y in X for (m, c) in PP[y] if m < 0})
    Qs = {m: {y: c for y in X for (mm, c) in PP[y] if mm == m} for m in exps}
    Zm = rho_mat(u, X, None, (-1, 0, 0, -1))   # lift (-I, i): (c tau + d)^{1/2} = i
    Tm = rho_mat(u, X, None, (1, 1, 0, 1))
    def act(M, v):  # rho v : (rho v)_x = sum_y rho_{x,y} v_y
        return {x: ph*v.get(y, 0) for x, (y, ph) in M.items()}
    devZ = devT = 0
    for m, Q in Qs.items():
        ZQ = act(Zm, Q); TQ = act(Tm, Q)
        devZ = max(devZ, max(abs(ZQ.get(x, 0) + 1j*Q.get(x, 0)) for x in X))
        devT = max(devT, max(abs(TQ.get(x, 0) - e(fr2mp(m))*Q.get(x, 0)) for x in X))
    log(f'u={u}, l={l}: {len(exps)} principal exponents; (a) max|rho(Z)Q + iQ| = {mp.nstr(devZ, 3)}, max|rho(T)Q - e(m)Q| = {mp.nstr(devT, 3)}')
    # P e_{x0}
    ex0 = {x0: mp.mpf(1)}
    Pex0 = {x: (ex0.get(x, 0) + 1j*act(Zm, ex0).get(x, 0))/2 for x in X}
    worst_b = worst_d = 0; worst_c = mp.inf
    s = mp.sin(mp.pi*l/u)
    for n in nlist:
        nu = mp.mpf(24*n - 1)/24
        for k in range(1, K+1):
            Tv = mp.mpc(0)
            for m, Q in Qs.items():
                mt = fr2mp(m)
                # GAPS k-sum
                G = mp.mpc(0)
                for h in range(k):
                    if math.gcd(h, k) != 1: continue
                    d0 = 0 if k == 1 else pow(h, -1, k)
                    beta = (h*d0 - 1)//k
                    g = (h, beta, k, d0)
                    y, t = rho_entry(x0, g)
                    G += e(fr2mp(t))*Q.get(y, 0)*e((-mt*d0 - nu*h)/k)
                G *= e(mp.mpf(1)/8)
                # S^{rho+}_{Q, P e_x0}(m, nu, c), c = +-k, literally from (0.1)
                Sc = {}
                for c in (k, -k):
                    S = mp.mpc(0); S2 = mp.mpc(0)
                    for d in range(abs(c)):
                        if math.gcd(d, c) != 1: continue
                        a = 1 if abs(c) == 1 else pow(d, -1, abs(c))
                        b = (a*d - 1)//c
                        assert a*d - b*c == 1
                        M = rho_mat(u, X, None, (a, b, c, d))
                        val = inner(apply_inv(M, Q), Pex0)
                        S += val*e((mt*a + nu*d)/c)
                    Sc[c] = S*e(-mp.sign(c)*mp.mpf(1)/8)
                worst_b = max(worst_b, abs(G - Sc[k]), abs(G - Sc[-k]))
                if abs(G) > 1e-10: worst_c = min(worst_c, abs(2*Sc[k] - G)/abs(G))
                X4 = 4*mp.pi*mp.sqrt(-mt*nu)/k
                Tv += Sc[k]*(-mt/nu)**0.25*mp.sqrt(2/(mp.pi*X4))*mp.sinh(X4)
            Tv *= 2j*s*2*mp.pi/k
            re, im = kterm(l, u, n, k, mp)
            worst_d = max(worst_d, abs(Tv - mp.mpc(re, im))/max(1, abs(mp.mpc(re, im))))
    log(f'    (b) max over n in {nlist}, k <= {K}, m~: |G_k - S_Q(k)|, |G_k - S_Q(-k)| <= {mp.nstr(worst_b, 3)}')
    log(f'    (c) the factor-2 version: min |2 S_Q(k) - G_k|/|G_k| = {mp.nstr(worst_c, 3)} (so G_k != 2 S_Q)')
    log(f'    (d) max |T_k^vec(from S_Q) - T_k(rc.kterm)|/max(1,|T_k|) = {mp.nstr(worst_d, 3)}')

if __name__ == '__main__':
    for (u, l) in [(8, 1), (8, 3), (9, 2), (12, 5), (5, 1)]:
        run(u, l, [1, 7], 24 if u != 12 else 16)
    open('rho_u_plus_sums_output.txt', 'w').write('\n'.join(OUT) + '\n')
