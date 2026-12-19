# The tail of 8_5, part 2: non-modularity, the full real-ray expansion, and the pretzel family

Phi(q) = (q)_oo^2 sum_{a,b>=0} q^{a^2+a+b^2+b} (q)_{a+b} / ((q)_a^2 (q)_b^2),  q = e^{-h}.

Notation as in RESULTS.md: X = 0.5436890126920763615708559718... is the real root of x^3+x^2+x-1, F = Q(X)
(cubic, discriminant -44, one complex place), X2 = -0.7718445063... - 1.1151425080... i a complex root, D is the
Bloch-Wigner function, xi = [X^2] - 4[X] in B(F). Scripts are in `scripts/knot_tails/`; run them from the repo root.

## 0. Summary

| statement | status |
|---|---|
| **Theorem A** (8_5 and every pretzel tail P(2k+1,2u+1,2)): Phi(e^{-h}) = C h^{-1/2} e^{V/h} (1 + c_1 h + ... + c_M h^M + O(h^{M+1})) for every M, as h -> 0+ | **proved** (Sections 2-3). The constants are given by finite formulas; for 8_5, C, V1 and d_1..d_8 are enclosed by interval arithmetic |
| **Theorem B**: for no c in C, no real (or complex) weight k, no finite-index Gamma in SL2(Z) and no multiplier system is q^c Phi(q) a weakly holomorphic modular form | **proved**, given Theorem A and the certified value d_2 = 0.12018555... != 0 (Section 4). The method is that of Vlasenko-Zwegers (Lemma 3.1, Cor. 3.1 of their paper) |
| **Theorem B'**: q^c Phi is not a finite sum of weakly holomorphic quasimodular forms (unitary multipliers, any weights and depths) of "spread" at most 6 | **proved**, same inputs plus six certified resultants (Section 4.3) |
| xi = [X^2] - 4[X] is non-torsion in B(F): D(xi) in [3.17729327860032597635382762494, 3.17729327860032597635382762495] | **proved** (interval arithmetic, `certify_85.py`) |
| Route (a), Calegari-Garoufalidis-Zagier: does not apply as stated (Phi is not a Nahm sum f_{A,B,C}); an extension is plausible but not carried out, and is no longer needed | assessment, Section 5 |
| Route (b), complex rays: h log Phi -> V2 along arg h = 0.45 pi | still numerical; the reduction lemma (modular => same real limit on every ray) is proved in Section 6. This route would exclude more (mock, any depth, any spread) |
| Pretzel family: F strictly concave for all k, u >= 1, so a unique saddle; Theorem A holds for all k, u | **proved** (Section 3) |
| Pretzel family: d_2(k,u) != 0, hence non-modularity (Theorem C), for (k,u) = (1,1), (1,2), (2,2), (1,3), (2,3), (1,4), (3,3) | **proved** (interval-certified d_2); all k, u open. Bloch element non-torsion for (1,2), (2,2), (1,3): numerical; (2,3), (1,4), (3,3): field not identified |

## 1. Setting: generalized Nahm sums with positive summands

Fix N >= 1, a symmetric positive definite A in M_N(Q), B in Q^N with B >= 0 componentwise, an integer s,
nonzero vectors w_1, ..., w_J in Z_{>=0}^N and integers e_1, ..., e_J. Put

    Phi(q) = (q)_oo^s  sum_{n in Z_{>=0}^N}  T(n),   T(n) = q^{n.A.n/2 + B.n} prod_j (q)_{w_j.n}^{-e_j},

(so e_j > 0 is a Pochhammer in the denominator, e_j < 0 one in the numerator). For q = e^{-h}, h > 0, every
summand is positive. Set sigma = s - sum_j e_j and, on the closed orthant lam in [0, oo)^N,

    F(lam) = -lam.A.lam/2 - sum_j e_j Li2(e^{-w_j.lam}),    Phi_0(lam) = F(lam) - sigma pi^2/6.

**8_5** is N = 2, A = 2I, B = (1,1), s = 2, (w, e) = ((1,0), 2), ((0,1), 2), ((1,1), -1); sigma = -1, and
Phi_0 is the function F(alpha, beta) of RESULTS.md 1a.

**Hypothesis (H).** F is strictly concave on the open orthant, its maximum over the closed orthant is attained
at an interior point lam*, and Hess F(lam*) is negative definite.

Under (H), lam* is the unique critical point and the unique maximizer on the closed orthant: F is concave on the
closed orthant (by continuity), and for any other point lam0 the open segment from lam0 to lam* lies in the open
orthant, where F is strictly concave. (Nondegeneracy does not follow from strict concavity, which is why it is
part of (H). Section 3 shows Hess F <= -A everywhere for the pretzel family, which gives all of (H).)

Write g(v) = log(1 - e^{-v}) and

    l_h(u) = log(e^{-u} q; q)_oo = sum_{j>=1} g(u + j h)    (u > -h),

so that (q^{m+1}; q)_oo = exp(l_h(m h)) and (q)_m = (q)_oo exp(-l_h(m h)). Then, exactly,

    (q)_oo^s T(n) = (q)_oo^sigma exp(Psi_h(n h)),   Psi_h(lam) = -lam.A.lam/(2h) - B.lam + sum_j e_j l_h(w_j.lam).   (1.1)

## 2. Theorem A: the full asymptotic expansion on the real ray

**Theorem A.** Assume (H). Put V = Phi_0(lam*), kappa = -(sigma + N)/2, H' = -Hess F(lam*),

    C = (2 pi)^{(sigma+N)/2} det(H')^{-1/2} exp(G_0(lam*)),   G_0(lam) = -B.lam - (1/2) sum_j e_j g(w_j.lam).

Then there are real numbers c_1, c_2, ... such that for every M >= 0

    Phi(e^{-h}) = C h^kappa e^{V/h} (1 + c_1 h + ... + c_M h^M + O(h^{M+1}))    (h -> 0+).

The c_m are the coefficients of the formal Gaussian integral (2.6) below, a finite computation from Taylor
coefficients of F and of the functions G_i at lam*. Equivalently log Phi(e^{-h}) = V/h + kappa log h + log C +
d_1 h + ... + d_M h^M + O(h^{M+1}), where sum d_m h^m = log(1 + sum c_m h^m) as formal power series.

For 8_5: V = V1 = -1.35293685918705826124..., kappa = -1/2, C = 0.75782203466477312542..., and the d_m are those
of RESULTS.md 1c (d_1 = 0.6130718765829903214..., d_2 = 0.1201855535553159631...). Interval enclosures are in
Section 4.4.

The proof has five steps.

### 2.1 Uniform crude bounds (from RESULTS.md 1b)

For every h in (0, 1] and every m in {0, 1, 2, ..., oo},

    | log (q)_m - (Li2(e^{-m h}) - pi^2/6)/h | <= delta(h) := 2 (1 + log(1/h) + h/2).                 (2.1)

(This is (i) of the refereed proof in RESULTS.md 1b.) Since -s pi^2/6 + sum_j e_j pi^2/6 = -sigma pi^2/6,
(2.1) applied to the s + sum |e_j| Pochhammer symbols in (q)_oo^s T(n) gives, with c0 = |s| + sum_j |e_j|,

    log((q)_oo^s T(n)) <= Phi_0(n h)/h + c0 delta(h)       (using -h B.n <= 0).                       (2.2)

### 2.2 Localization

Let rho > 0 be so small that the closed ball K = B(lam*, 2 rho) lies in {lam : lam_i >= u0 for all i} for some
u0 > 0, and put K' = B(lam*, rho).

*Claim.* There is eta > 0 with Phi_0 <= V - eta on [0, oo)^N minus the interior of K'.

Proof: since 0 <= Li2(e^{-t}) <= pi^2/6 for t >= 0, Phi_0(lam) <= c1 - a |lam|^2 with a = (smallest eigenvalue
of A)/2 and c1 = (sum |e_j| + |sigma|) pi^2/6. So Phi_0 < V - 1 outside a large ball, and on the compact rest
of the closed set Phi_0 is continuous with maximum < V, because lam* is the unique maximizer. QED.

Hence, by (2.2), the lattice points n with n h outside K' contribute at most

    e^{c0 delta(h)} [ #{n : |n h| <= R} e^{(V - eta)/h} + sum_{|n h| > R} e^{Phi_0(n h)/h} ],

where R^2 = (c1 - V + 1)/a, so that Phi_0(lam) <= V - 1 - a(|lam|^2 - R^2) for |lam| >= R. The first term is
O(h^{-N}) e^{(V-eta)/h}. In the second, the O(h^{-N}) points with R < |n h| < sqrt(2) R contribute at most
e^{(V-1)/h} each, and the points with |n h| >= sqrt(2) R satisfy |nh|^2 - R^2 >= |nh|^2/2, so they contribute
at most e^{(V-1)/h} sum_n e^{-a h |n|^2/2} = O(h^{-N/2}) e^{(V-1)/h}. Since e^{c0 delta(h)} = O(h^{-2 c0}),
with eta' = min(eta, 1) the total is O(h^{-N-2c0}) e^{(V-eta')/h}, hence

    sum_{n h not in K'} (q)_oo^s T(n) = O(e^{(V - eta'/2)/h}).                                         (2.3)

The positivity of the summands is what makes this crude bound legitimate: there is no cancellation to control.

### 2.3 Euler-Maclaurin for l_h, uniformly with all derivatives

**Lemma EM.** For every u0 > 0, R >= 1 and m >= 0, uniformly for u >= u0 and 0 < h <= 1,

    d^m/du^m [ l_h(u) - ( -Li2(e^{-u})/h - g(u)/2 - sum_{r=1}^{R} B_{2r}/(2r)! h^{2r-1} g^{(2r-1)}(u) ) ] = O(h^{2R}).

*Proof.* On [u0, oo) every derivative of g is bounded by C_k(u0) e^{-v}: indeed g' = x/(1-x) with x = e^{-v},
and g^{(k)} = (-1)^{k+1} Li_{1-k}(e^{-v}) is a rational function of x vanishing at x = 0 with its only pole at
x = 1. The Euler-Maclaurin formula, for f in C^{2R+1}[0, oo) with f^{(i)} integrable and tending to 0, reads

    sum_{j>=0} f(j) = int_0^oo f + f(0)/2 - sum_{r=1}^R B_{2r}/(2r)! f^{(2r-1)}(0) + rho_R,
    |rho_R| <= c_R int_0^oo |f^{(2R+1)}(t)| dt

(c_R bounds the periodic Bernoulli function divided by (2R+1)!). Apply it to f(t) = g^{(m)}(u + t h), for which
int_0^oo f = h^{-1} int_u^oo g^{(m)}, f^{(i)}(0) = h^i g^{(m+i)}(u), and
int_0^oo |f^{(2R+1)}| = h^{2R} int_u^oo |g^{(m+2R+1)}| <= h^{2R} C e^{-u0}. Subtracting the j = 0 term and using
int_u^oo g = -Li2(e^{-u}) gives the claim, because d^m/du^m l_h(u) = sum_{j>=1} g^{(m)}(u + j h). QED.

Insert this into (1.1). On K every w_j.lam >= u0, so for every R and every multi-index gamma

    d^gamma [ Psi_h - ( F/h + G_0 + h G_1 + h^3 G_3 + ... + h^{2R-1} G_{2R-1} ) ] = O(h^{2R})   on K,      (2.4)

with G_{2r-1}(lam) = -B_{2r}/(2r)! sum_j e_j g^{(2r-1)}(w_j.lam). Also, by the Dedekind eta transformation,

    log (q)_oo = -pi^2/(6h) + (1/2) log(2 pi/h) + h/24 + O(e^{-4 pi^2/h}).                             (2.5)

(The term sigma h/24 from (2.5) is added to G_1 in the scripts; with sigma = -1 this is the -1/24 of
RESULTS.md 1c.)

### 2.4 From the lattice sum to an integral (Poisson summation)

Fix chi in C_c^oo(interior of K) with 0 <= chi <= 1 and chi = 1 on K'. By (2.3) it suffices to study

    S(h) = sum_{n in Z^N} chi(n h) e^{Psi_h(n h)}.

Put lam = lam* + sqrt(h) x and

    phi_h(x) = chi(lam* + sqrt(h) x) exp( Psi_h(lam* + sqrt(h) x) - Psi_h(lam*) ).

**Lemma P1 (uniform Gaussian bounds).** There are c > 0, h0 > 0 and constants C_gamma such that for 0 < h <= h0,
all x and all multi-indices gamma, |d_x^gamma phi_h(x)| <= C_gamma (1 + |x|)^{|gamma|} e^{-c|x|^2}.

*Proof.* Since Hess F(lam*) is negative definite (nondegeneracy in (H)), shrinking rho if necessary gives, by continuity, Hess F <= -2c' I on the convex set K for some c' > 0 (for the pretzel family this holds on the whole orthant by Proposition 3.1), so
F(lam) - F(lam*) <= -c' |lam - lam*|^2 there (Taylor, grad F(lam*) = 0). By (2.4) with gamma of order 1,
E_h := Psi_h - F/h has |grad E_h| <= L on K, uniformly in h. So on the support of phi_h

    Psi_h(lam) - Psi_h(lam*) <= -c' |x|^2 + L sqrt(h) |x| <= -(c'/2) |x|^2 + L^2 h/(2c').

For derivatives, d_x^beta [Psi_h(lam* + sqrt(h) x)] = h^{|beta|/2} (d^beta Psi_h)(lam). For |beta| = 1 this is
h^{-1/2} grad F(lam) + O(h^{1/2}) = O(|x|) + O(1), since |grad F(lam)| <= C|lam - lam*|. For |beta| = 2 it is
O(1), and for |beta| >= 3 it is O(h^{|beta|/2 - 1}) = O(1), using (2.4). Derivatives of the cutoff carry
factors h^{|beta|/2}. By the Faa di Bruno formula, d^gamma phi_h is e^{Psi_h - Psi_h*} times a polynomial in
these quantities of total degree <= |gamma| in the order-1 derivatives, which gives the bound with c = c'/2.
QED.

**Lemma P2.** S(h) = e^{Psi_h(lam*)} h^{-N/2} ( int_{R^N} phi_h(x) dx + O(h^K) ) for every K.

*Proof.* The points n h correspond to x in the shifted lattice sqrt(h) Z^N - lam*/sqrt(h). By the Poisson
summation formula (phi_h is smooth with compact support),

    sum_n phi_h(sqrt(h) n + a) = h^{-N/2} sum_{m in Z^N} hat phi_h(m / sqrt(h)) e^{2 pi i m.a / sqrt(h)}.

Integrating by parts L times in the coordinate where |xi_i| is largest, Lemma P1 gives
|hat phi_h(xi)| <= C_L |xi|^{-L} uniformly in h. So the terms m != 0 sum to O(h^{L/2}) (times h^{-N/2}, which is outside the bracket). QED.

### 2.5 Laplace's method for the integral

Taylor-expand at lam* (Taylor's theorem with remainder, constants uniform by (2.4)): for |x| <= 2 rho/sqrt(h),

    Psi_h(lam* + sqrt(h) x) - Psi_h(lam*) = -x.H'.x/2 + P_h(x) + r_h(x),
    P_h(x) = sum_{j=1}^{2M+1} h^{j/2} p_j(x),   |r_h(x)| <= C h^{M+1} (1 + |x|)^{2M+4}.

Here p_j is a polynomial of degree <= 3j collecting the Taylor terms h^{n/2-1} F_n(x) (n = j + 2) of F/h, the
terms h^{n/2} G_{0,n}(x), the terms h^{1 + n/2} G_{1,n}(x), and so on (F_n, G_{i,n} homogeneous of degree n).
Every monomial h^{j/2} x^gamma that occurs has |gamma| = j mod 2.

On |x| <= h^{-1/8} we have chi(lam* + sqrt(h) x) = 1 (since sqrt(h)|x| <= h^{3/8} < rho for small h), and |P_h(x)| <= C h^{1/2} (1 + |x|)^3 <= C h^{1/8} (this bound is needed, and valid, only for |x| <~ h^{-1/2}); the Euler-Maclaurin remainder in (2.4) contributes O(h^{2R}) to r_h, and we take 2R >= M + 1; and |r_h| = O(h^{1/2}), so

    e^{P_h + r_h} = sum_{i=0}^{2M+1} P_h^i / i! + O(h^{M+1} (1 + |x|)^{6M+6}).

Dropping from the finite sum the monomials of h-order > M + 1/2 costs another O(h^{M+1}(1+|x|)^{K0}). The
Gaussian integrals of the kept terms over |x| > h^{-1/8}, and the integral of phi_h itself over that region
(Lemma P1), are O(e^{-c h^{-1/4}}). Odd powers of h^{1/2} multiply odd polynomials and integrate to zero. Hence

    int phi_h = (2 pi)^{N/2} det(H')^{-1/2} ( 1 + sum_{m=1}^{M} gamma_m h^m + O(h^{M+1}) ),            (2.6)

where 1 + sum gamma_m h^m is the formal Gaussian expectation of exp(P_h) (Wick's theorem with covariance H'^{-1},
truncated). This is exactly what `laplace_generic.py` (floating point or interval) and, for 8_5,
`perturbative.py` (exact arithmetic in Q(X)) compute.

### 2.6 Assembling

Phi(e^{-h}) = (q)_oo^sigma S(h) + O(e^{(V-eta'/2)/h}) (the error in (2.3) already contains (q)_oo^s). Insert (2.5), Lemma P2, (2.6) and
Psi_h(lam*) = F(lam*)/h + G_0(lam*) + h G_1(lam*) + h^3 G_3(lam*) + ... (from (2.4) at gamma = 0). The factor
h^{-N/2} in Lemma P2 is the lattice spacing in the variable x (the sum over n is a Riemann sum with mesh sqrt(h)
in x), and (q)_oo^sigma contributes (2 pi/h)^{sigma/2}. Collecting:

    Phi(e^{-h}) = (2 pi/h)^{sigma/2} h^{-N/2} (2 pi)^{N/2} det(H')^{-1/2} e^{(F(lam*) - sigma pi^2/6)/h} e^{G_0(lam*)}
                  x exp(sigma h/24 + h G_1(lam*) + h^3 G_3(lam*) + ...) (1 + sum gamma_m h^m + O(h^{M+1})),

which is Theorem A with kappa = -(sigma+N)/2. For 8_5, sigma = -1 and N = 2 give kappa = -1/2, and
e^{G_0(lam*)} = X^2 sqrt(1 - X^2)/(1-X)^2 = X/(1-X), so C = sqrt(2 pi/det(H')) X/(1-X) as in RESULTS.md. QED.

(In the scripts the constant terms sigma/24 + G_1(lam*), G_3(lam*), ... are placed inside the Gaussian
expectation as monomials with gamma = 0; the result is the same series.)

*Remark (what is and is not computer-assisted).* The analysis above is complete. The identification of the
numbers c_m (or d_m) with explicit values is a finite symbolic computation; for 8_5 it was done twice
independently (exact arithmetic, `perturbative.py`, for m <= 4; interval arithmetic, `laplace_generic.py`, for
m <= 8), the two agree, and both agree with direct summation of Phi (Section 4.4).

## 3. Strict concavity: the pretzel family P(2k+1, 2u+1, 2), including 8_5

By Osburn-Storzer (5.4) (from Elhamdadi-Hajij), the tail of K = P(2k+1, 2u+1, 2), k, u >= 1, is

    Phi_K(q) = (q)_oo^2 sum_{l in Z_{>=0}^k, p in Z_{>=0}^u}
               q^{sum_j (L_j^2 + L_j) + sum_j (P_j^2 + P_j)} / (prod_j (q)_{l_j} prod_j (q)_{p_j}) * [l_k + p_u, p_u],

L_j = l_j + ... + l_k, P_j = p_j + ... + p_u. Writing the q-binomial out, this is a generalized Nahm sum in the
N = k + u variables (l, p): A = 2 M^T M (M the invertible matrix with (L, P) = M (l, p)), B = M^T (1,...,1) >= 0,
s = 2, denominators (q)_{l_j}, (q)_{p_j} with multiplicity 1 except (q)_{l_k}^2 and (q)_{p_u}^2, and the numerator
(q)_{l_k + p_u}. So sigma = 2 - (k + u + 2 - 1) = 1 - k - u and kappa = -(sigma + N)/2 = -1/2 for every k, u.
For k = u = 1 this is (5.5), the 8_5 tail.

**Proposition 3.1.** For every k, u >= 1, Hess F(lam) <= -A on the open orthant. Hence (H) holds: F has a unique
critical point lam*, it is interior, and it is the global maximum, with Hess F(lam*) negative definite.

*Proof.* Write x = e^{-l_k}, y = e^{-p_u} (in (0,1) on the open orthant). F is the sum of
- the quadratic form -(l,p).A.(l,p)/2, with Hessian -A (A positive definite since M is invertible);
- for each simple denominator (q)_{l_j} (j < k) or (q)_{p_j} (j < u), the function -Li2(e^{-t}) of one
  coordinate t, whose second derivative is -e^{-t}/(1 - e^{-t}) < 0;
- the function of (l_k, p_u) given by Q(l_k, p_u) = -2 Li2(x) - 2 Li2(y) + Li2(xy).

The Hessian of Q is [[-a + c, c], [c, -b + c]] with a = 2x/(1-x), b = 2y/(1-y), c = xy/(1-xy). It is negative
definite: -a + c < 0 because y(1-x) < 2(1-xy), i.e. y + xy < 2; and its determinant ab - c(a+b) is positive
because c(1/a + 1/b) = (x + y - 2xy)/(2 - 2xy) < 1, i.e. x + y < 2. So Hess F <= -A.

F extends continuously to the closed orthant and F <= c1 - a|lam|^2 (a = half the smallest eigenvalue of A), so it has a maximizer there. A boundary
point lam0 is not a maximizer: let Z be its set of zero coordinates and v the indicator vector of Z. Along
lam0 + t v the derivative of F is +infinity in the limit t -> 0+: each singular denominator term contributes
e_j (w_j.v) log(1/t) + O(1) with e_j (w_j.v) > 0, and the only possible negative contribution, from the numerator
when l_k = p_u = 0, is -2 log(1/t) + O(1), outweighed by the +2 log(1/t) + 2 log(1/t) from (q)_{l_k}^2 and
(q)_{p_u}^2. So F(lam0 + t v) > F(lam0) for small t > 0. QED.

For 8_5 this replaces the case analysis of RESULTS.md 1b(ii) by a one-line concavity statement:
Hess F <= -2I on (0,oo)^2.

**Corollary 3.2.** Theorem A holds for every pretzel tail Phi_{P(2k+1,2u+1,2)}, with kappa = -1/2; in particular
h log Phi_K(e^{-h}) = V(k,u) + O(h log(1/h)), V(k,u) = F(lam*) - (1 - k - u) pi^2/6.

The saddle equations (in x_i = e^{-lam_i}, exponentiating grad F = 0) are
prod_k x_k^{A_ik} = prod_j (1 - z_j)^{e_j (w_j)_i}, z_j = x^{w_j}. In the chain variables X_j = e^{-lam(L_j)}, where lam(L_j) is
the limit of L_j h (and Y_j likewise for P_j), they read X_1^2 = 1 - X_1/X_2, X_j^2 (1 - X_{j-1}/X_j) = 1 - X_j/X_{j+1} (1 < j < k),
X_k^2 (1 - X_{k-1}/X_k)(1 - X_k Y_u) = (1 - X_k)^2, and the same with X <-> Y, k <-> u (with the X_{k-1} factor
absent when k = 1). For k = u = 1: X^2(1 - XY) = (1-X)^2, Y^2(1 - XY) = (1-Y)^2, i.e. the cubic of RESULTS.md 1a.

## 4. Theorem B: non-modularity

### 4.1 The lemma on modular forms (Vlasenko-Zwegers, Lemma 3.1)

Let k in C, Gamma a finite-index subgroup of SL2(Z), v any multiplier system. A weakly holomorphic modular form
of weight k for (Gamma, v) is a holomorphic f on H with f|_k gamma = v(gamma) f for gamma in Gamma, where
(f|_k gamma)(tau) = (c tau + d)^{-k} f(gamma tau) for a fixed branch, such that for every delta in SL2(Z) the
function f|_k delta has an expansion sum_{n >= n0} b_n e^{2 pi i (n + kappa_delta) tau / w_delta} (finitely
many terms with negative exponent). Only delta = S = [[0,-1],[1,0]] is used.

**Lemma 4.1.** If f is such a form and f is not identically 0, there are A in C^x, lambda in C, w > 0 with

    f(i h/(2 pi)) = A h^{-k} e^{-lambda/h} (1 + O(e^{-4 pi^2/(w h)}))     (h -> 0+),

and the same holds for complex h -> 0 in any sector |arg h| <= pi/2 - eps, with error O(e^{-4 pi^2 sin(eps)/(w|h|)}).

*Proof.* Let g = f|_k S. Then f(-1/tau) = tau^k g(tau) up to a constant from the branch, so
f(tau) = const * (-1/tau)^k g(-1/tau). With tau = i h/(2 pi), -1/tau = 2 pi i/h and
g(2 pi i/h) = sum_{n >= n1} b_n e^{-4 pi^2 (n + kappa)/(w h)}, where n1 is the least n with b_n != 0 (g != 0).
The series converges absolutely, and for h <= h0 the terms n > n1 are bounded by e^{-4 pi^2/(w h)} times a
constant multiple of the first. Put lambda = 4 pi^2 (n1 + kappa)/w. The sector version is identical, since
Re(1/h) >= sin(eps)/|h|. QED.

### 4.2 The theorem

**Theorem B.** Let c in C. Then e^{2 pi i c tau} Phi(e^{2 pi i tau}) is not a weakly holomorphic modular form of
any weight k in C, for any finite-index subgroup of SL2(Z) and any multiplier system. The same holds for every
function satisfying the conclusion of Lemma 4.1, for example products of such forms with eta quotients. Finite sums of weakly holomorphic modular forms of one
common weight on possibly different groups are covered when the multipliers are unitary (this is the case p = 0
of Theorem B' below; with non-unitary multipliers two leading terms with equal Re lambda could oscillate against
each other, and Lemma 4.1 need not hold for the sum).

*Proof.* Suppose f(tau) = e^{2 pi i c tau} Phi(e^{2 pi i tau}) satisfies Lemma 4.1. At tau = i h/(2 pi),
f = e^{-c h} Phi(e^{-h}), so

    Phi(e^{-h}) = A h^{-k} e^{-lambda/h} e^{c h} (1 + O(e^{-c'/h})).

Phi(e^{-h}) > 0, so taking logarithms (with A, lambda, k possibly complex, log Phi = log A - k log h - lambda/h + c h + log(1 + O(e^{-c'/h})) + 2 pi i m(h) with m(h) integer-valued and continuous in h, hence constant)

    log Phi(e^{-h}) = -lambda/h - k log h + a + c h + O(h^K) for every K,

with a constant a. Theorem A for 8_5 with M = 2 gives

    log Phi(e^{-h}) = V1/h - (1/2) log h + log C + d_1 h + d_2 h^2 + O(h^3).

Subtract. Multiplying by h and letting h -> 0 gives lambda = -V1. Then (1/2 - k) log h + (a - log C) + O(h) = 0
forces k = 1/2 and a = log C. Dividing what is left by h gives c = d_1, and then d_2 h^2 = O(h^3), so d_2 = 0.
But d_2 = 6309/85184 + (2575/42592) X + (3819/85184) X^2 > 0, enclosed in
[0.12018555355531596312061342790757687003527, 0.12018555355531596312061342790757687003528] by two independent
interval computations (Section 4.4). Contradiction. QED.

*Remarks.*
1. Nothing about V1 (its transcendence, or whether it lies in pi^2 Q) is needed. The argument uses the second
   coefficient of the perturbative series, which is algebraic and visibly nonzero.
2. The proof shows more precisely what a modular q^c Phi would have to satisfy: weight 1/2, c = d_1, and
   d_m = 0 for all m >= 2. The first of these is consistent (kappa = -1/2 is proved), the failure is at d_2.
3. This is the method Vlasenko and Zwegers use to classify modular Nahm sums with 2 x 2 matrices (their
   Lemma 3.1 and Corollary 3.1(iii): a modular Nahm sum must have e^{-gamma eps}(1 + sum c_p eps^p) = 1). It
   needs only the real ray, where positivity makes the analysis elementary. It is weaker than routes (a) and (b)
   in one respect: it does not exclude mock modular forms, whose period integrals produce nonterminating power
   series in h; see Section 6.

### 4.3 Theorem B': quasimodular forms and mixed weights of bounded spread

Say a function f on H has property (P_p) if f(i h/(2 pi)) = sum_{i=1}^r h^{mu_i} G_i(2 pi i/h) for h > 0, with
real exponents mu_i in an interval of length <= p and G_i(tau) = sum_{n >= n0} b_{i,n} e^{2 pi i (n + kappa_i) tau/w}
(finitely many negative exponents, real kappa_i).
Finite sums of weakly holomorphic quasimodular forms with unitary multipliers have (P_p) with
p = max_j k_j - min_j (k_j - p_j) (weights k_j, depths p_j): write each as a polynomial in E_2 with weakly
holomorphic modular coefficients and use E_2(-1/tau) = tau^2 E_2(tau) + 6 tau/(pi i).

**Theorem B'.** For p <= 6 and every c in C, q^c Phi(q) does not have property (P_p). In particular it is not a
finite sum of weakly holomorphic quasimodular forms (unitary multipliers) of spread <= 6, e.g. not a sum of
modular forms of weights k, k+1, ..., k+6, nor a quasimodular form of depth <= 6 and pure weight.

*Proof.* Group the terms of (P_p) by the exponential rate lambda = 4 pi^2 (n + kappa_i)/w (real) and take the
smallest rate whose group sum P(h) = sum a_i h^{mu_i} is not identically zero (a finite sum of distinct powers
with a nonzero coefficient is not identically zero). Then e^{-c h} Phi(e^{-h}) = e^{-lambda/h}(P(h) + O(h^{-K0}
e^{-c''/h})). Comparing with Theorem A as before: lambda = -V1, and P(h) = C h^{-1/2} E(h) + O(h^oo) where
E(h) is the power series exp(t h + d_2 h^2 + d_3 h^3 + ...), t = d_1 - c. By uniqueness of asymptotic expansions
in the scale {h^mu}, all exponents mu_i with a_i != 0 lie in -1/2 + {0, 1, ..., p}, and E is a polynomial of
degree <= p. So the coefficients e_{p+1}(t), e_{p+2}(t) of h^{p+1}, h^{p+2} in E vanish. These are polynomials in
t of degrees p+1 and p+2 with leading coefficients 1/(p+1)!, 1/(p+2)!, so they have a common complex root only
if their resultant vanishes. `certify_85.py` encloses the resultants (from the interval enclosures of d_2..d_8):

| p | Res(e_{p+1}, e_{p+2}) |
|---|---|
| 0 | d_2 = 0.12018555... |
| 1 | 0.0019857136890713... |
| 2 | 6.0426417192212e-06 |
| 3 | 3.7858200227589e-09 |
| 4 | 5.1721606034181e-13 |
| 5 | 1.5926164422370e-17 |
| 6 | 1.1306105716475e-22 |

(each with a relative enclosure width below 1e-40). None vanishes. QED.

(Higher p only needs more d_m; the argument cannot reach "all p" this way, since that would require knowing
that the series exp(sum d_m h^m) is not a polynomial times e^{t h}, which is a statement about infinitely many
coefficients. Numerically the d_m grow factorially, d_8 = 12.37, so the series is surely divergent.)

### 4.4 Certified numerical inputs (`certify_85.py`, `laplace_generic.py`)

All by interval arithmetic (mpmath.iv, 60 digits):
- X: bisection with exact rational sign checks; the cubic has one real root since 3x^2 + 2x + 1 > 0.
- The saddle: Krawczyk test in the lam variables (unique zero of grad F in the box).
- V1 in [-1.35293685918705826124369040944646929490, -1.35293685918705826124369040944646929489].
- C in [0.757822034664773125424744004926732075255, 0.757822034664773125424744004926732075256], kappa = -1/2.
- d_1 .. d_8 = 0.61307187658299032145, 0.12018555355531596312, 0.11976048276760011722, 0.19006151890817589428,
  0.40380094010878113302, 1.0681987194165643934, 3.3732538884791996093, 12.371635020373640466
  (enclosure widths 1e-58 to 1e-49). The exact d_2 of `perturbative.py` evaluated on the interval for X lies in
  the same enclosure.
- Cross-check against direct summation (`check_dk_data.py`, using the 50-digit values of
  R(h) = log Phi - V1/h + (1/2) log h - log C at h = 1/40, ..., 1/240 from RESULTS.md): the scaled residuals
  (R - sum_{m<=M} d_m h^m)/h^{M+1} tend to d_3, d_5, d_7 for M = 2, 4, 6 (0.12056, 0.40831, 3.4257 at h = 1/240
  against 0.11976, 0.40380, 3.3733) and to about 52 for M = 8.
- D(xi) at the complex embedding X -> X2: D(X2) in [-0.61875215247113047868, ...], D(X2^2) in
  [0.70228466871580406164, ...], D(xi) = D(X2^2) - 4 D(X2) in [3.17729327860032597635, 3.17729327860032597636].
  Since D is a homomorphism B(C) -> R that vanishes on torsion, **xi is non-torsion in B(F)**. (The converse
  direction, torsion iff D vanishes at all complex places, is Borel-Suslin and is not needed.) Computed with the
  dilogarithm series at 1/z, |1/z| < 0.74, with an explicit tail bound.

## 5. Route (a): Calegari-Garoufalidis-Zagier

**What their theorem says.** CGZ Theorem 7.5 (= Theorem 1.8): let A in M_r(Q) be symmetric positive definite,
B in Q^r, C in Q, and f_{A,B,C}(q) = sum_{n in Z_{>=0}^r} q^{n.A.n/2 + B.n + C}/((q)_{n_1} ... (q)_{n_r}). If
f_{A,B,C}(e^{2 pi i tau}) is invariant under a finite-index subgroup of SL2(Z) (Remark 7.7: a nonzero weight is
excluded by the h^{-k} factor), then xi_A = sum_i [X_i] is torsion in B(F_A), where X in (0,1)^r is the
distinguished solution of 1 - X_i = prod_j X_j^{A_ij}.

**What the proof uses.**
1. The real-ray expansion f_{A,B,C}(e^{-eps}) = e^{L(xi_A)/eps}(K + O(eps)) with K algebraic (Zagier,
   "The dilogarithm function", p. 56), and its improvement to O(e^{-c/eps}) under modularity.
2. The asymptotics at every root of unity zeta of order n prime to a fixed M (Garoufalidis-Zagier 1812.07690,
   Theorem 3.1, quoted as CGZ Theorem 7.1), *including the arithmetic statement* (CGZ (44)):
   P_zeta(xi_A)^{1/n} D_zeta(1)^{r/n} Phi_zeta(h) in F_n[[h]], F_n = F(zeta_n). The proof of Theorem 3.1 in
   1812.07690 sketches the Poisson summation step ("Claims 1-4", referring to Zagier's earlier paper).
3. Modularity relates the expansion at q -> 1 to that at q -> zeta = e(b/d) for (a, b; c, d) in Gamma, giving
   Phi_zeta(0)^r in F_n^x for infinitely many n. With 2, the r-th power of the mod-n regulator R_zeta(xi_A) is
   trivial in F_n^x / F_n^{x n} for infinitely many n.
4. Theorem 1.2 (injectivity of R_zeta on B(F)/nB(F) for n prime to M_F, via K_3 and Chern classes) then gives
   that xi_A is torsion.

**Does it apply to Phi?** Not as stated. Phi/(q)_oo^2 has a numerator Pochhammer and squared denominators; the
triple-sum form of RESULTS.md 2a is a Nahm sum with multiplicities (1, 1, 2), i.e. with (q)_c^2. I did not find
a representation as a genuine f_{A,B,C} (multiplicities 1, no numerator), and there is no general mechanism that
removes a squared Pochhammer while keeping all coefficients positive (expanding 1/(q)_c via the q-binomial
theorem introduces signs, i.e. a twisted Nahm sum, for which the distinguished positive solution disappears).
Steps 1, 3 and 4 do not care about the shape of the summand. Step 2 does: it needs the root-of-unity asymptotics
of the generalized sum and the Kummer-theoretic statement for xi = [X^2] - 4[X]. The mechanism of
1812.07690 (split n into residue classes mod the order of zeta; the summand is quasi-periodic, and the Galois
action of Gal(F_n(X^{1/n})/F_n) shifts residues) should go through for any product of Pochhammers of
nonnegative linear forms, but I have not written or checked it, and the analytic part would need to be done
properly. Since Theorem B is proved by a much shorter route, route (a) was not pursued further. Its value would
be conceptual: it would tie non-modularity directly to D(xi) != 0 (Section 4.4), rather than to d_2 != 0.

## 6. Route (b): complex rays

**Lemma 6.1 (proved).** If f is a nonzero weakly holomorphic modular form (any weight, finite-index group,
multiplier), then h log f(e^{-h}) -> -lambda along every ray arg h = theta with |theta| < pi/2, with the same
lambda = 4 pi^2 (n1 + kappa)/w on every ray. *Proof:* Lemma 4.1 in the sector; h log(h^{-k}) -> 0. QED.
The same holds (with a real lambda) for finite sums of such forms of arbitrary weights (unitary multipliers),
and for quasimodular forms of any depth (extra factors polynomial in 1/h). For a mock modular form
f = (completion) - (period integral of the shadow), Lemma 4.1 applies to the completion and the period integral
is O(|h|^{-K}) in sectors, so h log|f| is again governed by real exponential rates independent of the ray; I
state this as the expected extension and have not written out the details.

So a proof that h log Phi(e^{-h}) -> V2 (Im V2 = D(xi) != 0) along arg h = 0.45 pi would exclude all of these
at once, which Theorems B and B' do not. Status: numerical only (RESULTS.md 1d). What a proof needs: Poisson
summation for the analytically continued summand, steepest descent through the (0,0) and (1,1) saddles, and
bounds, uniform on the deformed contours, for log(e^{-u} q; q)_oo with complex u and q. Not attempted in detail
here, because the real-ray route settles the question as posed.

## 7. The pretzel family

(See Section 3 for the setup and the concavity proof.) Values from `laplace_generic.py` (floating point,
30 digits; `pretzel_table.py` for the interval versions):

All rows: kappa = -1/2 (proved, Section 3), the saddle is certified by a Krawczyk test, and V, C, d_1, d_2 are
interval enclosures (40 digits; shown rounded). D(xi) lists the positive values of D(xi) over the complex
embeddings of the saddle field (numerical, 400 digits; their negatives occur at the conjugate embeddings).

| knot | (k,u) | N | V | V/pi^2 | C | d_1 | d_2 | [F:Q] | D(xi) at complex places |
|---|---|---|---|---|---|---|---|---|---|
| P(3,3,2) = 8_5 | (1,1) | 2 | -1.352936859187058 | -0.13708116 | 0.7578220346647731 | 0.6130718765829902 | 0.1201855535553160 | 3 | 3.1772932786003 |
| P(3,5,2) | (1,2) | 3 | -1.240100339928113 | -0.12564843 | 0.5368809849151926 | 0.9569114192342391 | 0.2551118457326081 | 5 | 2.2726318635866 |
| P(5,5,2) | (2,2) | 4 | -1.078454997306149 | -0.10927034 | 0.3894298614334286 | 1.331990106066516 | 0.5049128246384177 | 5 | 4.2172722565721, 1.6448578614386 |
| P(3,7,2) | (1,3) | 4 | -1.180376609116027 | -0.11959716 | 0.4146340886369007 | 1.307944760547036 | 0.4373964687251056 | 7 | 3.8213572698360, 1.7195046042928 |
| P(5,7,2) | (2,3) | 5 | -0.9916899871338699 | -0.10047920 | 0.3044906595128657 | 1.711917301941310 | 0.8375072288738706 | not found (deg > 13 or large height) | open |
| P(3,9,2) | (1,4) | 5 | -1.143433891212842 | -0.11585408 | 0.3374329658197087 | 1.662222294403156 | 0.6673826641080538 | not found | open |
| P(7,7,2) | (3,3) | 6 | -0.8896215179622722 | -0.09013751 | 0.2396888618223078 | 2.119566379825874 | 1.366206590070945 | not found | open |

(The family is symmetric under k <-> u, so k <= u suffices. The field is generated by x_0 = e^{-lam*_0}, the
coordinate of l_1, with minimal polynomial x^3+x^2+x-1 for (1,1); x^5-2x^3-3x^2+4x-1 for (1,2), signature (3,1);
4x^5-8x^4+12x^3-11x^2+5x-1 for (2,2), signature (1,2); x^7+2x^6-4x^4-2x^3+3x-1 for (1,3), signature (3,2).
At every complex embedding the saddle equations hold to 1e-398, confirming that the PSLQ expressions of the other
coordinates in terms of x_0 are right.)

**Theorem C (proved for the listed cases).** For (k,u) in {(1,1), (1,2), (2,2), (1,3), (2,3), (1,4), (3,3)}, no
q^c Phi_{P(2k+1,2u+1,2)}(q) is a weakly holomorphic modular form (any weight, finite-index group, multiplier).

*Proof.* Theorem A holds by Corollary 3.2, and d_2 != 0 by the certified enclosures above; the proof of Theorem B
applies verbatim (kappa = -1/2 is not even needed). QED.

Numerically d_2(k,u) > 0 and increasing in k and u; I have no proof that d_2 != 0 for all k, u, so the statement
for the whole family is open (but checkable case by case in seconds; `pretzel_table.py k u`).

**Bloch elements.** For (2,3), (1,4), (3,3), findpoly at 700 digits found no minimal polynomial of degree <= 13
for the candidate primitive elements, so the Galois conjugates of the saddle, and hence the torsion question, were
not determined (this does not affect Theorem C). In every case where the saddle field was identified, xi = -sum_j e_j [z_j] (z_j = x^{w_j}, the
Pochhammer arguments; for 8_5 this is [X^2] - 4[X]) has D(xi) != 0 at a complex place, so xi is non-torsion
(numerically; for 8_5 certified). This is what the CGZ route would use; the d_2 route does not need it.

**Direct summation check** (`pretzel_direct.py`, double precision): with R(h) = log Phi - V/h + (1/2) log h - log C,
the residual (R - d_1 h - d_2 h^2 - d_3 h^3)/h^4 is 1.065, 1.023, 0.997, 0.980, 0.967 at h = 1/20, ..., 1/40 for
P(3,5,2) (d_4 = 0.8896), and 8.66, 8.17, 7.14, 6.31 at h = 1/8, ..., 1/14 for P(5,5,2) (d_4 = 3.849, slower
convergence at these larger h). So the datum (5.4) as transcribed and the constants agree with the actual series.
The q-expansions: P(3,3,2): 1 - 2q + q^2 - 2q^4 + 3q^5 - 3q^8 + q^9 + 4q^10 - q^11 - 2q^12 (matches (5.5));
P(3,5,2): 1 - 2q + q^2 - q^4 + q^5 - q^6 + 3q^7 - q^8 - q^9 - 2q^10 + q^11 + 4q^12;
P(5,5,2): 1 - 2q + q^2 - 2q^6 + 2q^7 + 3q^9 - 2q^10 - 2q^11 - q^12.


## 8. Gaps and honest status

- Theorem A is proved in full for the whole family of Section 3 (and for any datum satisfying (H) with B >= 0).
  The specific values of C, V, d_m are finite computations, certified by interval arithmetic for 8_5.
- Theorem B is a complete proof for 8_5, relying on: Theorem A (proved here), the Dedekind eta transformation,
  the Euler-Maclaurin and Poisson summation formulas, and the interval value of d_2 (two independent
  implementations agreeing, plus agreement with direct summation).
- Theorem B does not exclude mock modular forms, or quasimodular/mixed-weight sums of spread > 6. Route (b)
  would; it remains numerical.
- Route (a) is not carried out; see Section 5.
- Independent review (2026-12-18, a separate agent reading Sections 1-4 and rerunning the scripts): Theorems A,
  B, B' and Proposition 3.1 judged correct. Its corrections are incorporated: nondegeneracy of Hess F(lam*) added
  to (H); Theorem B's remark on sums of forms restricted to unitary multipliers; exponent and error bookkeeping in
  2.4-2.6; one-line proof of uniqueness of the maximizer.

## 9. Scripts (in `scripts/knot_tails/`)

- `laplace_generic.py`: saddle, V, kappa, C, d_m for any generalized Nahm datum; floating point or interval
  (Krawczyk-certified saddle). Running it prints controls: Rogers-Ramanujan (d_1 = -1/60, 11/60) and
  Andrews-Gordon sums (d_1 = -1/42, 17/42, 11/36), all modular, for which d_2 = d_3 = 0 to 50 digits, as Lemma 4.1
  requires; then 8_5.
- `certify_85.py`: X, d_2 (exact and interval), V1, C, d_1..d_8, D(xi), and the resultants of Theorem B'.
- `check_dk_data.py`: d_m against direct summation of Phi.
- `pretzel_direct.py`: direct summation of pretzel tails against Theorem A's constants (needs numpy; run with a
  Python that has numpy and mpmath).
- `pretzel_table.py`: the pretzel table and Bloch elements.
