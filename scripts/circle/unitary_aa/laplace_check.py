"""Symbolic checks of the Maass-operator identities used in PROOF.md, section 2.

Delta_k  = y^2 (d_xx + d_yy) - i k y d_x                      (AA (5.1), spectral normalization)
K_k      = k/2 + y (i d_x + d_y)       (raising)
L_k      = k/2 + y (i d_x - d_y)       (lowering)
Claims:
 (a) -Delta_k = K_{k-2} L_k + (k/2)(1-k/2)   and   -Delta_k = L_{k+2} K_k - (k/2)(1+k/2)
 (b) L_k (y^{k/2} F) = y^{k/2+1} (i F_x - F_y) = -2 i y^{k/2+1} dF/dtaubar ; so L_k u = 0 <=> y^{-k/2}u holomorphic
 (c) Delta_k (y^{k/2} f) = -y^{k/2} ( Delta^HM_k f + (k/2)(1-k/2) f ),
     Delta^HM_k = -y^2(d_xx+d_yy) + i k y (d_x + i d_y)  (Bruinier / AA section 2.1)
 (d) Whittaker:  W_{k/2 sgn n, s-1/2}(4 pi |n| y) e(nx) solves (Delta_k + s(1-s)) u = 0  (checked numerically)
"""
import sympy as sp
x, y, k, s = sp.symbols('x y k s', real=True)
F = sp.Function('F')(x, y)
D = lambda u: y**2*(sp.diff(u, x, 2)+sp.diff(u, y, 2)) - sp.I*k*y*sp.diff(u, x)
K = lambda kk, u: kk/2*u + y*(sp.I*sp.diff(u, x) + sp.diff(u, y))
L = lambda kk, u: kk/2*u + y*(sp.I*sp.diff(u, x) - sp.diff(u, y))
a1 = sp.simplify(sp.expand(-D(F) - (K(k-2, L(k, F)) + k/2*(1-k/2)*F)))
a2 = sp.simplify(sp.expand(-D(F) - (L(k+2, K(k, F)) - k/2*(1+k/2)*F)))
print('(a) identity 1 residual:', a1)
print('(a) identity 2 residual:', a2)
b = sp.simplify(L(k, y**(k/2)*F) - y**(k/2+1)*(sp.I*sp.diff(F, x) - sp.diff(F, y)))
print('(b) residual:', b)
f = sp.Function('f')(x, y)
DHM = -y**2*(sp.diff(f, x, 2)+sp.diff(f, y, 2)) + sp.I*k*y*(sp.diff(f, x) + sp.I*sp.diff(f, y))
c = sp.simplify(sp.expand(D(y**(k/2)*f) + y**(k/2)*(DHM + k/2*(1-k/2)*f)))
print('(c) residual:', c)
# (d) numerically
import mpmath as mpm
mpm.mp.dps = 30
def u(xx, yy, kk, ss, n):
    return mpm.whitw(kk/2*mpm.sign(n), ss-mpm.mpf(1)/2, 4*mpm.pi*abs(n)*yy)*mpm.expjpi(2*n*xx)
for (kk, ss, n) in [(mpm.mpf(1)/2, mpm.mpf(3)/4, mpm.mpf(5)/3), (mpm.mpf(1)/2, mpm.mpf(3)/4, -mpm.mpf(5)/3),
                    (-mpm.mpf(1)/2, mpm.mpc(0.6, 2.0), mpm.mpf(7)/8), (mpm.mpf(1)/2, mpm.mpf(0.7), -mpm.mpf(1)/24)]:
    x0, y0 = mpm.mpf('0.31'), mpm.mpf('0.83')
    g = lambda X, Y: u(X, Y, kk, ss, n)
    lap = y0**2*(mpm.diff(g, (x0, y0), (2, 0)) + mpm.diff(g, (x0, y0), (0, 2))) - 1j*kk*y0*mpm.diff(g, (x0, y0), (1, 0))
    print('(d) k=%s s=%s n=%s: |(Delta_k+s(1-s))u| = %s' % (mpm.nstr(kk, 3), mpm.nstr(ss, 3), mpm.nstr(n, 4),
          mpm.nstr(abs(lap + ss*(1-ss)*g(x0, y0)), 3)))
# 3/16 eigenfunctions: y^{1/4} q^n  (k=1/2) is W_{1/4,1/4}(4 pi n y) e(nx) up to a constant
n0 = mpm.mpf(5)/3; y0 = mpm.mpf('0.83')
print('(e) W_{1/4,1/4}(4 pi n y) / ((4 pi n y)^{1/4} e^{-2 pi n y}) =',
      mpm.nstr(mpm.whitw(0.25, 0.25, 4*mpm.pi*n0*y0)/((4*mpm.pi*n0*y0)**0.25*mpm.exp(-2*mpm.pi*n0*y0)), 20))
