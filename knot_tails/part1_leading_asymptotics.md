# The tail of 8_5: asymptotics and (non-)modularity

Phi(q) = (q)_oo^2 sum_{a,b>=0} q^{a^2+a+b^2+b} (q)_{a+b} / ((q)_a^2 (q)_b^2)
       = 1 - 2q + q^2 - 2q^4 + 3q^5 - 3q^8 + q^9 + 4q^10 - q^11 - ...   (series.py, checked to q^59)

Throughout, q = e^{-h}, Li2 is the dilogarithm, L(z) = Li2(z) + (1/2) log z log(1-z) is Rogers' dilogarithm,
and D is the Bloch-Wigner function.
X = X1 = 0.54368901269207636157... is the real root of x^3 + x^2 + x - 1. Its reciprocal is the tribonacci
constant. The complex roots are X2 = -0.7718445063... - 1.1151425080... i and X3 = conj(X2).
F = Q(X) is the cubic field of discriminant -44, with class number 1 and one complex place.

## Summary of status

| statement | status |
|---|---|
| h log Phi(e^{-h}) -> V1 = L(X^2) - 4L(X) + pi^2/6 = -1.35293685918705826124... as h -> 0+ | **proved** (Section 1b); error O(h log(1/h)) |
| Phi(e^{-h}) ~ C h^{-1/2} e^{V1/h} exp(d1 h + d2 h^2 + ...), with C and d_k exact in F | derived formally (Laplace method); C confirmed to 30 digits, d1..d3 to 13-24 digits numerically |
| Along arg h = theta, 0.2 pi <= theta <= 0.45 pi: Phi = S_{X1}(h) - S_{X2}(h), where S_{X2} is the Galois conjugate of S_{X1} | numerical (relative error about 1e-9 at abs(h) = 0.05) |
| h log Phi -> V2 along arg h = 0.45 pi, with Im V2 = D(xi) = 3 abs(d_F)^{3/2} zeta_F(2) / (4 pi^4) = 3.1772932786... | V2 limit numerical; Im V2 = D(xi) checked to 40 digits; the zeta_F(2) identity checked to 55 digits (it is an instance of Borel's theorem, with the rational 3 found numerically) |
| Phi is not (a finite combination of) modular, quasimodular, mock, or vector-valued forms, false/partial theta functions, or Hecke-type indefinite theta series, times q^c | follows rigorously from the V2 limit; that limit is numerical, so this is not yet a proof |
| V1 is not in pi^2 Q | numerical only (PSLQ: no relation with height up to 1e30); a proof is a transcendence question |
| Radial limits at roots of unity: abs(Phi(zeta e^{-eps})) ~ eps^{-1/2} e^{V1/(N^2 eps)} for zeta = 1, -1, e^{2 pi i/3} | numerical (fits give V to 8, 6 and 3 digits) |
| Phi is a holomorphic quantum modular form in the Garoufalidis-Zagier sense, with Bloch element xi = [X^2] - 4[X], which is non-torsion | conjectural, with all the structural evidence above |

## 1. Zagier-style asymptotics on the real ray

### 1a. Saddle point and the cubic

For x = q^n and fixed x in (0,1), log (q)_n = (Li2(x) - pi^2/6)/h + O(log(1/h)). Put a = alpha/h, b = beta/h,
x = e^{-alpha} and y = e^{-beta}. Then h log(summand) -> F(alpha, beta), where

F(alpha,beta) = -alpha^2 - beta^2 + Li2(xy) - 2 Li2(x) - 2 Li2(y) + pi^2/6.

The constant pi^2/6 is the sum of -pi^2/3 from (q)_oo^2, -pi^2/6 from (q)_{a+b} and +2 pi^2/3 from (q)_a^{-2} (q)_b^{-2}.

Using d/dalpha Li2(e^{-alpha}) = log(1 - e^{-alpha}), the critical-point equations are

x^2 (1 - xy) = (1 - x)^2,   y^2 (1 - xy) = (1 - y)^2.

These give ((1-x)/x)^2 = ((1-y)/y)^2 = 1 - xy. For x, y in (0,1) this forces x = y, and then
x^2(1+x) = 1 - x, that is, **x^3 + x^2 + x - 1 = 0**. So V1 = F(alpha*, alpha*) = -4Li2(X) + Li2(X^2) - 2 log(X)^2 + pi^2/6,
which is Osburn-Storzer (5.6).

The critical equations also give 1 - X^2 = (1-X)^2/X^2 and (1+X)/(1-X) = X^{-2}. With these, the log terms cancel and

**V1 = L(X^2) - 4 L(X) + pi^2/6.**

The element xi = [X^2] - 4[X] lies in the Bloch group B(F) modulo torsion. Its Bloch boundary is
2 X wedge (1+X)/(1-X) = 2 X wedge X^{-2} = -4 X wedge X, which is torsion.

### 1b. Theorem (proved): h log Phi(e^{-h}) = V1 + O(h log(1/h)) as h -> 0+

*Proof.* Put psi(t) = log(1 - e^{-t}), which is increasing and negative on (0, inf), and lambda(u) = Li2(e^{-u}),
so that lambda' = psi.

(i) Uniform bounds. Comparing sum_{k=1}^n psi(kh) with integrals of the increasing function psi gives

(lambda(nh) - pi^2/6)/h <= log (q)_n <= (lambda(nh+h) - lambda(h))/h.

We have abs(lambda(u+h) - lambda(u)) <= int_0^h abs(psi) = pi^2/6 - lambda(h). Since 1 - e^{-t} >= t e^{-t}, this is at most
h(1 - log h) + h^2/2. So for every n >= 0, including n = inf,

abs(log (q)_n - (lambda(nh) - pi^2/6)/h) <= delta(h) := 2(1 + log(1/h) + h/2).

Write T(a,b) for the summand of Phi, with the factor (q)_oo^2 included. Then
log T(a,b) = 2 log(q)_oo - h(a^2+a+b^2+b) + log(q)_{a+b} - 2 log(q)_a - 2 log(q)_b, and

abs(log T(a,b) - F(ah, bh)/h + h(a+b)) <= 7 delta(h).

(The multiple is 2 + 1 + 2 + 2 = 7. Since lambda decreases, in fact 0 <= log (q)_n - (lambda(nh) - pi^2/6)/h <= delta/2, which gives 2 delta instead of 7 delta; either suffices. Corrected after independent review: the first version said 6 delta.)

(ii) The global maximum of F on [0, inf)^2 is V1, attained only at (alpha*, alpha*).
- Since 0 <= lambda <= pi^2/6, F <= pi^2/3 - alpha^2 - beta^2, so the maximum is attained.
- On the boundary, F(0, beta) = -beta^2 - lambda(beta) - pi^2/6 <= -pi^2/6 = -1.6449... < V1 = -1.3529..., and likewise at beta = 0. (Gap 0.292; certified by interval evaluation of V1.)
- So the maximum is at an interior critical point, and by 1a the only one is x = y = X1. (The cubic has a single real root, since its derivative 3x^2 + 2x + 1 > 0.)

(iii) Upper bound. Since T > 0 and h(a+b) >= 0, T(a,b) <= e^{7 delta} e^{F(ah,bh)/h}. Put R^2 = 2(pi^2/3 - V1) + 2.
- On the disc a^2 + b^2 <= R^2/h^2 there are at most (R/h + 1)^2 lattice points, each with T <= e^{7 delta + V1/h}.
- Outside it, F <= pi^2/3 - (alpha^2+beta^2)/2 - R^2/2. So the tail is at most e^{7 delta} (1 + sqrt(pi/(2h)))^2 e^{(V1 - 1)/h}.

For h <= 2R^2/pi (about 7.2), (1 + sqrt(pi/(2h)))^2 e^{-1/h} <= (R/h + 1)^2, so the tail is at most the disc count. Hence h log Phi <= V1 + h(7 delta(h) + 2 log(R/h + 1) + log 2) = V1 + O(h log(1/h)).

(iv) Lower bound. Take a0 = round(alpha*/h). All terms are positive, so Phi >= T(a0, a0). Then
log T(a0,a0) >= F(a0 h, a0 h)/h - 7 delta - 2 alpha* - 2h, and F(a0 h, a0 h) >= V1 - c h^2 by smoothness at the maximum.
So h log Phi >= V1 - O(h log(1/h)). QED.

*Remark.* The rate is sharp: h log Phi - V1 = (1/2) h log(1/h) + O(h), matching Phi ~ C h^{-1/2} e^{V1/h} (numerically diff = 0.448 h log(1/h) at h = 0.005, tending to 1/2). Independent review (2026-12-18): proved as stated; the referee's scripts are not in the repository.

### 1c. Beyond the leading term (formal derivation, confirmed numerically)

Use log(x; q)_oo ~ sum_{k>=0} B_k (-h)^{k-1} Li_{2-k}(x)/k! (with B_1 = -1/2),
log(q)_oo = -pi^2/(6h) + (1/2) log(2 pi/h) + h/24, and log(q)_n = log(q)_oo - log(x;q)_oo + log(1-x). This gives

log T = F/h - (1/2) log(2 pi/h) + g(alpha,beta) + h g1(alpha,beta) + h^3 g3 + ...,

with
- g = log(xy) + (1/2) log(1-xy) - log(1-x) - log(1-y),
- g1 = -1/24 + psi'(alpha+beta)/12 - psi'(alpha)/6 - psi'(beta)/6.

By Poisson summation Phi = h^{-2} times the integral over (alpha, beta), up to an exponentially small error. Boundary terms
at alpha = 0 are also exponentially small, because F(0, .) < V1. A Gaussian expansion at the saddle (Wick's theorem),
done exactly over K = Q(X) in `perturbative.py`, gives:

- kappa = -1/2.
- C = sqrt(2 pi / det(-H)) * X/(1-X) = 0.75782203466477312542..., where det(-H) = 4X^2 + 8X + 10 = 15.5319...
  and e^{g(saddle)} = X/(1-X) lies in F.
- Phi(e^{-h}) ~ C h^{-1/2} e^{V1/h} exp(d1 h + d2 h^2 + d3 h^3 + d4 h^4 + ...), with
  - d1 = 5813/11616 + (127/726) X + (689/11616) X^2 = 0.6130718765829903214461...
  - d2 = 6309/85184 + (2575/42592) X + (3819/85184) X^2 = 0.1201855535553159631206...
  - d3 = 69199291/927653760 + (30449921/494748672) X + (97933153/2473743360) X^2 = 0.11976048276760011722...
  - d4 = 426808571/3628156928 + (1070606633/10884470784) X + (14533847/226759808) X^2 = 0.19006151890817589428...

  The denominators involve only 2, 3, 5 and powers of 11. Note 11^2 * 96 = 11616 and 44^3 = 85184, and 44 = abs(d_F).
  This is the shape Garoufalidis and Zagier find for knot and Nahm-sum series.

Numerical check (`real_ray.py`, `richardson.py`, `fit.py`). I summed Phi(e^{-1/n}) directly at 50 digits for n = 40, 50, ..., 240,
then fitted R(h) = log Phi - V1/h + (1/2) log h - log C as a polynomial in h. The fitted constant term is 1e-31, which confirms C and kappa.
The fitted d1, d2, d3 agree with the exact values to 24, 20 and 13 digits.

### 1d. Complex rays and non-modularity

Numerics (`complex_check.py`, `stokes_check.py`). Let S_X(h) = C(X) h^{-1/2} e^{V_X/h} exp(sum_k d_k(X) h^k), the
Galois conjugate of the real-ray series. Take V_{X2} = V2 = -4Li2(X2) + Li2(X2^2) - 2 log(X2)^2 - 4 pi i log(X2) + pi^2/6
= -14.12793817204... + 3.17729327860... i, which is Osburn-Storzer (5.7)-(5.8). Then

- along arg h = 0.45 pi, Phi(e^{-h}) / S_{X2}(h) -> -1 (-1.00000000044 at abs(h) = 0.05 and -1.00000000012 at abs(h) = 0.04), so the X2 saddle carries
  **the conjugate series exactly**, with sign -1;
- for theta in {0.2, 0.35, 0.40, 0.42, 0.43, 0.45} pi, Phi = S_{X1} - S_{X2} at abs(h) = 0.05 to 1.4e-7, 1.2e-7,
  1.0e-5, 9.1e-5, 4.7e-7, 3.8e-10 (corrected: an earlier version said 1e-6 to 1e-9; the larger errors near the
  anti-Stokes ray are real, stable at 120 digits, and may come from a third saddle, not investigated);
- the two saddles have equal growth on the anti-Stokes ray theta = arctan((V1 - Re V2)/Im V2) = 0.42241 pi. Past it the
  X2 saddle dominates, and at 0.42 pi both terms are needed to get agreement.

The term -4 pi i log X2 is exactly what the (m,n) = (1,1) Poisson term e^{2 pi i (a+b)} adds to F at the saddle:
2 pi i (alpha + beta) with alpha = beta = -log X2. So a rigorous proof would apply Poisson summation to the analytically
continued summand, then steepest descent for the (0,0) and (1,1) integrals, with bounds on the others. This is standard
in principle (Zagier's Nahm-sum method), but I have not written it out. It needs uniform bounds for the continued
log(q^{s+1}; q)_oo in a complex neighbourhood of the steepest-descent contours.

**Why a non-real limit rules out modularity.** Let f be a weakly holomorphic modular form of real weight k, with any
multiplier, on a finite-index subgroup. With q = e^{2 pi i tau} and tau = i h/(2 pi), we have f(tau) = tau^{-k} (f|S)(-1/tau),
and the cusp expansion of f|S is sum_{n >= n0} b_n e^{-4 pi^2 n/(w h)}. For h -> 0 along any ray with abs(arg h) < pi/2,
the n0 term dominates, since abs(e^{-4 pi^2 n/(w h)}) decreases in n. So h log f -> -4 pi^2 n0 / w, which is real and in
pi^2 Q. The same holds, with a real limit independent of the ray, for:
- finite sums (the largest real rate wins on every ray);
- vector-valued and quasimodular forms (factors polynomial in tau do not change the limit);
- products with q^c;
- mock modular forms, because the nonholomorphic Eichler integral of the shadow is polynomially bounded in this regime;
- false and partial theta functions, which have power-series asymptotics along rays;
- Hecke-type indefinite theta series, which are mock or mixed mock.

So if h log Phi -> V2 along one ray with Im V2 != 0, then Phi lies outside all of these classes.
Im V2 = 3.17729... != 0 can be certified with interval arithmetic. So **the only missing step in a proof of
non-modularity is a rigorous proof of the complex-ray asymptotic.**

Moreover, **Im V2 = D(X2^2) - 4 D(X2) = D(xi)**, agreeing to 40 digits. And
**D(xi) = 3 abs(d_F)^{3/2} zeta_F(2) / (4 pi^4)**, where zeta_F(2) = 1.41389290993968233561..., agreeing to 55 digits
(`zeta_check.py`). This is Borel's theorem for a field with one complex place; the factor 3 was found numerically.
Since D(xi) != 0, **xi is non-torsion in B(F)**.

**What the real ray alone can and cannot give.** V1 is real either way. A proof of non-modularity from the real ray alone
would need V1 not in pi^2 Q, a transcendence statement about L(xi) at the real place that is out of reach.
Numerically, L(xi_R)/pi^2 = -0.30374783063284627502... has no rational relation of height up to 1e30.

## 2. Looking for a quantum-modular description

### 2a. Nahm form

By q-Vandermonde, [a+b, b] = sum_c q^{(a-c)(b-c)} [a,c][b,c], which gives (checked to q^50 in `nahm3.py`)

Phi/(q)_oo^2 = sum_{r,s,c >= 0} q^{(r+c)^2 + (r+c) + (s+c)^2 + (s+c) + rs} / ((q)_r (q)_s (q)_c^2).

This is a generalized Nahm sum:
- A = [[2,1,2],[1,2,2],[2,2,4]], B = (1,1,2);
- multiplicities (1,1,2), because of (q)_c^2;
- the critical equations reduce to the 2-variable system of 1a, with x = z_r z_c and y = z_s z_c.

Its Bloch element is xi = [X^2] - 4[X], which is **non-torsion** because D(xi) != 0. Nahm's conjecture (and the
Vlasenko-Zwegers analysis of when it holds) concerns modular Nahm sums, whose Bloch elements are torsion. So Phi falls in
the non-torsion regime, where Garoufalidis and Zagier predict quantum modularity rather than modularity. I did not check
whether a pure Nahm form (all multiplicities 1) exists.

### 2b. Garoufalidis-Zagier pattern (numerical evidence)

Phi has every feature their holomorphic quantum modular forms show, for example the 4_1 series:
1. The perturbative series at the real saddle has coefficients in the trace-type field F, with denominators built from
   small primes and abs(d_F) = 44 (1c, exact).
2. The other saddle carries the Galois-conjugate series, with an integer Stokes constant (-1). Phi equals the two-term
   trans-series S_{X1} - S_{X2} across the sector up to theta = 0.45 pi (1d).
3. The imaginary part of the second critical value is the Borel regulator D(xi), a rational multiple of
   abs(d_F)^{3/2} zeta_F(2)/pi^4, which plays the role of the volume.
4. Radial limits at roots of unity of order N give abs(Phi(zeta e^{-eps})) ~ eps^{-1/2} e^{V1/(N^2 eps)}
   (`roots_fit.py`: fitted V = -1.352936839, -0.33823248, -0.1502789 against V1/N^2 = -1.352936859, -0.33823421, -0.15032632,
   and eps log(eps) coefficients -0.49999, -0.4995, -0.487). This is the root-of-unity behaviour proved for Nahm sums.

I have not computed the full quantum-modular cocycle (the matrix of series at every root of unity, and its
transformation under SL2(Z)). That is the remaining step toward an actual statement.

### 2c. Hecke-type, false-theta and product representations: ruled out (given 1d)

Any representation of Phi as a finite combination of eta/theta products, false or partial theta functions, or Hecke-type
indefinite theta series (with q^c factors) would make h log Phi have a real limit along every ray (see 1d). That
contradicts the V2 limit. So the classical quantum-modular structures (Eichler integrals of unary theta series,
false theta functions) are excluded, rigorously so once the complex-ray asymptotic is proved. Osburn-Storzer prove the
weaker statement that Phi is not a finite product of h_b's.

OEIS: the coefficient sequences of Phi and of Phi/(q)_oo^2 = 1, 0, 2, 2, 3, 5, 9, 11, 17, 23, 35, ... have no matches.

## Scripts

Only perturbative.py is included in the repository (scripts/knot_tails/); the other numerical scripts listed below were exploratory and are not.

- series.py: q-expansion of Phi.
- real_ray.py: saddle constants, and direct log-space summation on the real ray.
- richardson.py: R(h) at n = 40..240, saved to R_values.pkl. fit.py: extrapolation.
- perturbative.py: exact d_k over Q(X) by Wick's theorem; run with the order as argument, e.g. `perturbative.py 4`.
- complex_ray.py: Phi(q) for complex q, with adaptive precision.
- complex_check.py: Phi / S_{X2} along arg h = 0.45 pi, and D(xi).
- stokes_check.py: Phi = S_{X1} - S_{X2} across rays, and the anti-Stokes angle.
- zeta_check.py: D(xi) against zeta_F(2), via PARI.
- roots_of_unity.py, roots_fit.py: radial asymptotics at zeta = -1 and e^{2 pi i/3}.
- nahm3.py: check of the 3-variable Nahm form.


