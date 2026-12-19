"""Symbolic certificates for the terminating identities used in the proofs of D1 and D2.

Four identities sum_j T(n,j) = h(n), each with a recurrence sum_i a_i(n) h(n+i) = 0 and a certificate
R(n,j) such that G = R*T satisfies
    sum_i a_i(n) T(n+i,j) = G(n,j+1) - G(n,j).                                   (*)
(*) divided by T(n,j) is an identity of rational functions in w=q^(1/2) (or q), x=q^n, y=q^j, z=q^r;
it is checked here with sympy.cancel(...) == 0 (SYMBOLIC). The certificates were found by a
linear-algebra ansatz (search code below) and are then re-verified.

  (LA)   sum_j (-q^(1/2);q)_j q^(j^2/2) / ((q)_{n-j}(q)_{j-r}(q)_{j+r}) = (-q^(1/2);q)_n q^(r^2/2)/((q)_{n-r}(q)_{n+r})
  (LA')  sum_j (-q;q)_j q^((j^2+j)/2) / ((q)_{n-j}(q)_{j-r}(q)_{j+r+1}) = (-q;q)_n q^((r^2+r)/2)/((q)_{n-r}(q)_{n+r+1})
  (G2)   S(n) := sum_j (q^-n,q^n;q)_j q^C(j+1,2) / ((q;q)_j (q;q^2)_j) = 0 (n odd), (-1)^m q^(-m^2) (n=2m)
         [Andrews' q-analogue of Gauss's second theorem, Gasper-Rahman (II.11), a=q^-n, b=q^n]
  (BS)   V(n) := sum_j (q^-n,q^(n+1);q)_j (-1)^j q^(C(j,2)+3j/2) / ((q,-q,-q^(3/2);q)_j)
              = q^(-m^2+m/2)(1+q^(1/2))/(1+q^(2m+1/2)) (n=2m),  q^(-m^2-m/2)(1+q^(1/2))/(1+q^(2m+3/2)) (n=2m+1)
         [Andrews' q-analogue of Bailey's 2F1(1/2) sum, Gasper-Rahman (II.10), b=q^-n, c=-q^(3/2)]

Then: (B1') and (B2') follow from (G2), (BS) by Bailey inversion; the alpha's are simplified
symbolically at the end. Finally the summed identities (*) are checked exactly, including boundary
terms, for small n (EXACT, n <= NMAX), which guards against pole/boundary mistakes.
"""
import sympy as sp, time

w, x, y, z, E, u = sp.symbols('w x y z E u')
out = []
def log(*a):
    s = " ".join(str(t) for t in a); print(s, flush=True); out.append(s)

def check(rn_list, rk, shift, A, R):
    """rn_list[i] = T(n+i,j)/T(n,j); verify sum_i A_i rn_i == R(y*shift)*rk - R."""
    lhs = sum(a * r for a, r in zip(A, rn_list))
    return sp.cancel(lhs - (R.subs(y, shift * y) * rk - R)) == 0

def search(rn_list, rk, shift, A, den, lo, hi):
    cs = sp.symbols(f'c0:{hi-lo+1}')
    R = sum(c * y**i for c, i in zip(cs, range(lo, hi + 1))) / den
    lhs = sum(a * r for a, r in zip(A, rn_list))
    num = sp.expand(sp.numer(sp.together(lhs - (R.subs(y, shift * y) * rk - R))) * y**(-lo + 8))
    sol = sp.solve(sp.Poly(num, y).coeffs(), cs, dict=True)
    return None if not sol else sp.factor(R.subs(sol[0]).subs({c: 0 for c in cs}))

t0 = time.time()
results = {}
# ---------------- (LA), a = 1 ----------------
q = w**2
rk = (1 + w*y)*w*y*(1 - x/y)/((1 - q*y/z)*(1 - q*y*z))
rn = [sp.Integer(1), 1/(1 - q*x/y)]
A = [-(1 + w*x), (1 - q*x/z)*(1 - q*x*z)]
R = search(rn, rk, q, A, 1 - q*x/y, -2, 4)
results['LA'] = check(rn, rk, q, A, R)
log("(LA)  recurrence (1-q^(n+1-r))(1-q^(n+1+r)) S(n+1) = (1+q^(n+1/2)) S(n);  certificate R =", R)
log("      symbolic check:", results['LA'])
# ---------------- (LA'), a = q ----------------
q = sp.Symbol('q')
rk = (1 + q*y)*q*y*(1 - x/y)/((1 - q*y/z)*(1 - q**2*y*z))
rn = [sp.Integer(1), 1/(1 - q*x/y)]
A = [-(1 + q*x), (1 - q*x/z)*(1 - q**2*x*z)]
R = search(rn, rk, q, A, 1 - q*x/y, -2, 4)
results["LA'"] = check(rn, rk, q, A, R)
log("(LA') recurrence (1-q^(n+1-r))(1-q^(n+2+r)) S(n+1) = (1+q^(n+1)) S(n);  certificate R =", R)
log("      symbolic check:", results["LA'"])
# ---------------- (G2) ----------------
rk = (1 - y/x)*(1 - x*y)*q*y/((1 - q*y)*(1 - q*y**2))
r1 = lambda X: (1 - 1/(q*X))*(1 - X*y)/((1 - y/(q*X))*(1 - X))
rn = [sp.Integer(1), r1(x), r1(x)*r1(q*x)]
A = [1/(q*x), sp.Integer(0), sp.Integer(1)]
R = search(rn, rk, q, A, (1 - y/(q*x))*(1 - y/(q**2*x)), 0, 3)
results['G2'] = check(rn, rk, q, A, R)
log("(G2)  recurrence S(n+2) + q^(-n-1) S(n) = 0 for n >= 1 (R has 1/(x-1)); initial values S(0)=1, S(1)=0, S(2)=-1/q checked directly below;  certificate R =", R)
log("      symbolic check:", results['G2'])
# ---------------- (BS) ----------------
q = w**2
rk = -(1 - y/x)*(1 - q*x*y)*w**3*y/((1 - q*y)*(1 + q*y)*(1 + w**3*y))
r1 = lambda X: (1 - 1/(q*X))*(1 - q*X*y)/((1 - y/(q*X))*(1 - q*X))
rn = [sp.Integer(1), r1(x), r1(x)*r1(q*x)]
A = [-(1 + w*x)/(w*x), sp.Integer(0), 1 + w**5*x]
R = search(rn, rk, q, A, (1 - y/(q*x))*(1 - y/(q**2*x)), -1, 4)
results['BS'] = check(rn, rk, q, A, R)
log("(BS)  recurrence (1+q^(n+5/2)) V(n+2) = q^(-n-1/2)(1+q^(n+1/2)) V(n) for n >= 0, V(0)=1, V(1)=(1+q^(1/2))/(1+q^(3/2));")
log("      (G2), (BS): G = R*T is supported on 1 <= j <= n+2 (poles of R at j=n+1,n+2 cancel zeros of T; G(n,0)=0)")
log("      certificate R =", R)
log("      symbolic check:", results['BS'])
# the closed forms satisfy those recurrences (symbolic in u=q^(m/2), with q^(m^2) = E factored out)
q = w**2
Sev = lambda m_shift: None
# G2: S(2m) = (-1)^m q^(-m^2): S(2m+2)/S(2m) = -q^(-2m-1) = -q^(-n-1) at n=2m  (trivial)
# BS: V(2m+2)/V(2m) and V(2m+3)/V(2m+1) vs q^(-n-1/2)(1+q^(n+1/2))/(1+q^(n+5/2))
Vev = lambda U, Ef: Ef**-1 * U * (1 + w)/(1 + U**4*w)                 # q^(-m^2+m/2)..., U=q^(m/2), Ef=q^(m^2)
Vod = lambda U, Ef: Ef**-1 * U**-1 * (1 + w)/(1 + U**4*w**3)
# m -> m+1: U -> U*w, Ef -> Ef*q^(2m+1) = Ef*U^4*w^2
ok1 = sp.cancel(Vev(u*w, E*u**4*w**2)/Vev(u, E) - w**(-1)*(u**4)**-1*(1 + u**4*w)/(1 + u**4*w**5)) == 0   # n=2m: q^n=u^4
ok2 = sp.cancel(Vod(u*w, E*u**4*w**2)/Vod(u, E) - (u**4*w**2)**-1*w**(-1)*(1 + u**4*w**3)/(1 + u**4*w**7)) == 0  # n=2m+1
results['BS closed form'] = ok1 and ok2
log("      closed forms of V(2m), V(2m+1) satisfy the recurrence (symbolic):", ok1 and ok2)

# ---------------- Bailey inversion -> alpha's of (B1') and (B2') ----------------
# a=1: alpha_n = (1+q^n)(-1)^n q^C(n,2) sum_j (q^-n,q^n)_j q^j beta_j, beta_j = q^C(j,2)/((q)_j(q;q^2)_j)
#      => inner sum = S(n): alpha_{2m} = (1+q^{2m}) q^{m(2m-1)} (-1)^m q^{-m^2}; target (-1)^m q^{m^2}(q^m+q^-m)
q = w**2
a_inv = (1 + u**4) * E**2 * u**-2 * E**-1          # q^{m(2m-1)} = E^2 u^-2 ; q^{-m^2} = E^-1 ; q^{2m} = u^4
target = E * (u**2 + u**-2)
results['alpha B1prime'] = sp.cancel(a_inv - target) == 0
log("(B1') Bailey inversion: alpha_{2m} = (-1)^m q^(m^2)(q^m+q^-m), alpha_odd = 0  (symbolic):", results['alpha B1prime'])
# a=q: alpha_n = (1-q^{2n+1})/(1-q) (-1)^n q^C(n,2) sum_j (q^-n,q^{n+1})_j q^j beta_j,
#      beta_j = (-1)^(j+1) q^((j^2-1)/2) (q^(1/2);q)_{j+1}/(q)_{2j+1} = -q^(-1/2)/(1+q^(1/2)) * (-1)^j q^(j^2/2)/((q,-q,-q^(3/2))_j)
#      => inner sum = -q^(-1/2)/(1+q^(1/2)) V(n).  Target: alpha_r = (c_r + c_{-1-r})/(1-q), c_rho = (-1)^rho q^((rho^2+3rho)/4).
def alpha_from_V(n_par, V):
    # n = 2m (n_par=0) or 2m+1 (n_par=1); q^n = u^4 w^(2 n_par); q^C(n,2):
    qn = u**4 * w**(2*n_par)
    qC = (E**2 * u**-2) if n_par == 0 else (E**2 * u**2)    # C(2m,2)=2m^2-m ; C(2m+1,2)=2m^2+m
    sgn = 1 if n_par == 0 else -1
    return (1 - qn**2 * q) / (1 - q) * sgn * qC * (-w**-1/(1 + w)) * V
def alpha_target(n_par):
    # c_r + c_{-1-r} with r = 2m or 2m+1:
    # (r^2+3r)/4 : r=2m -> m^2+3m/2 ; r=2m+1 -> m^2+5m/2+1
    # (r^2-r-2)/4: r=2m -> m^2-m/2-1/2 ; r=2m+1 -> m^2+m/2-1/2
    if n_par == 0:
        return (E*u**3 - E*u**-1*w**-1) / (1 - q)
    return -(E*u**5*w**2 - E*u*w**-1) / (1 - q)
okA = sp.cancel(alpha_from_V(0, Vev(u, E)) - alpha_target(0)) == 0
okB = sp.cancel(alpha_from_V(1, Vod(u, E)) - alpha_target(1)) == 0
results['alpha B2prime'] = okA and okB
log("(B2') Bailey inversion: alpha_r = (c_r + c_{-1-r})/(1-q) for r even and odd (symbolic):", okA, okB)

# ---------------- exact checks of the summed telescoping, incl. boundary terms ----------------
NMAX = 9
qs = sp.Symbol('q')
def qp(a, n, base):   # (a;base)_n
    return sp.Mul(*[(1 - a*base**i) for i in range(n)])
def qf(n, base): return qp(base, n, base) if n >= 0 else None
def inv_qf(n, base): return 0 if n < 0 else 1/qf(n, base)
okall = True
W = sp.Symbol('W')   # W = q^(1/2)
for n in range(0, NMAX):
    # (G2) and (BS): verify the closed forms directly by summation
    Sn = sum(qp(W**(-2*n), j, W**2)*qp(W**(2*n), j, W**2)*W**(j*(j+1))/(qf(j, W**2)*qp(W**2, j, W**4)) for j in range(0, n+1))
    m = n // 2
    Sc = 0 if n % 2 else (-1)**m * W**(-2*m*m)
    Vn = sum(qp(W**(-2*n), j, W**2)*qp(W**(2*n+2), j, W**2)*(-1)**j*W**(j*(j-1)+3*j)/(qf(j, W**2)*qp(-W**2, j, W**2)*qp(-W**3, j, W**2)) for j in range(0, n+1))
    Vc = W**(-2*m*m+m)*(1+W)/(1+W**(4*m+1)) if n % 2 == 0 else W**(-2*m*m-m)*(1+W)/(1+W**(4*m+3))
    okall &= sp.cancel(Sn - Sc) == 0 and sp.cancel(Vn - Vc) == 0
    # (LA): direct check for all r
    for r in range(-n, n+1):
        lhs = sum(qp(-W, j, W**2)*W**(j*j)*inv_qf(n-j, W**2)*inv_qf(j-r, W**2)*inv_qf(j+r, W**2) for j in range(0, n+1))
        rhs = qp(-W, n, W**2)*W**(r*r)*inv_qf(n-r, W**2)*inv_qf(n+r, W**2)
        okall &= sp.cancel(lhs - rhs) == 0
    for r in range(-n-1, n+1):
        lhs = sum(qp(-qs, j, qs)*qs**((j*j+j)//2)*inv_qf(n-j, qs)*inv_qf(j-r, qs)*inv_qf(j+r+1, qs) for j in range(0, n+1))
        rhs = qp(-qs, n, qs)*qs**((r*r+r)//2)*inv_qf(n-r, qs)*inv_qf(n+r+1, qs)
        okall &= sp.cancel(lhs - rhs) == 0
results['exact small n'] = okall
log(f"exact direct check of (LA), (LA'), (G2), (BS) for n < {NMAX} (all r):", okall)
log("ALL SYMBOLIC CHECKS PASSED" if all(results.values()) else "SOME CHECK FAILED", f"  time {time.time()-t0:.1f}s")
open("certs_output.txt", "w").write("\n".join(out) + "\n")
