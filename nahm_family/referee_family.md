# Referee report: PROOF.md, items n = 2, n = 4, and non-modularity (Goal 2)

All code here is my own: none of the author's scripts are imported. The one exception is item 2, where I used
`cue_series.prove_gamma1_identity` as allowed, alongside a separate valence count of my own.
Run from the repo root with `.venv/bin/python (referee scripts, not in the repository) <script>`. The logs are `log_*.txt`.

| item | verdict |
|---|---|
| 1. n = 2 product identity | **correct** (one minor notational inconsistency, see 1c) |
| 2. n = 4 theta identity | **correct** |
| 3a. Reduction to Theorems A/B | **correct** |
| 3b. D_2 values | **correct**: reproduced to all 15 printed digits for all eight g, and confirmed by direct summation for 2, 2/7, 2/3, 3/7 |
| 3c. Sanity at g = 1/n | **correct** |

## 1. n = 2 (A = [[4,1],[1,1]]) — correct

**(a) The proof, step by step.** Summing over n2 is Euler's identity with z = q^{n1+b2+1/2}, since
n2^2/2 + (n1+b2) n2 = n2(n2-1)/2 + n2(n1+b2+1/2). This gives f_b = sum_i q^{2i^2+b1 i}(-q^{i+b2+1/2})_oo/(q)_i.
Splitting off (-q^{1/2})_oo is correct. The bracket equals [1 + q^{i+1/2} - q^{2i+1/2}]/(-q^{1/2})_{i+1}
= 1/(-q^{1/2})_i - q^{2i+1/2}/(-q^{1/2})_{i+1}, which gives T1 - T2 with the stated exponents 4i^2 and (2i+1)^2
in t. Under t -> -t, T1 keeps its sign and T2 changes sign, because (2i+1)^2 is odd. Also
(t^2;t^2)_i (t;t^2)_i = (t;t)_{2i} and (t^2;t^2)_i (t;t^2)_{i+1} = (t;t)_{2i+1}. So T1(-t) - T2(-t) =
sum_m t^{m^2}/(t;t)_m, which is G(t) by the first Rogers-Ramanujan identity. Substituting t -> -t is legitimate
because everything is a power series in t. The conversion of (-t;t^2)_oo G(-t) to the product
prod_{3,5,7 mod 10}(1+t^m)/prod_{4,6 mod 10}(1-t^m) is also correct: the odd residues 1 and 9 mod 10 cancel.

**(b) Numerics** (`check_n2_n4.py`, exact integers, through q^200): the following all hold coefficient by
coefficient:
- the double sum equals the product;
- the double sum equals (-t;t^2)_oo G(-t);
- T1 - T2 equals G(-t);
- the first Rogers-Ramanujan identity;
- F equals chi_{1,1} + chi_{3,1} of M(4,5) (Rocha-Caridi formula, each character normalized as q^h(1 + ...),
  h_{3,1} = 3/2).

**(c) Minor notational point.** Lines 24-25 say the chi^{(p,p')}_{r,s} are normalized as q^{h_{r,s}}(1 + ...).
With that normalization F = chi_{1,1} + chi_{3,1} exactly, with no prefactor. The summary table's
"q^{7/240}(chi_{1,1} + chi_{3,1})" (and likewise q^{1/48} for n = 1 and q^{1/28} for n = 3) is right only for the
standard normalization q^{h - c/24}(1 + ...). One of the two statements should be changed. This does not affect
any proof.

## 2. n = 4 (A = diag(2, 1/2)) — correct

- **Factorization.** f00 = G R0, f10 = H R0, f11 = H R1' with R1' = sum q^{n^2/4+n}/(q)_n. Then
  R0 - R1' = sum_{n>=1} q^{n^2/4}/(q)_{n-1} = q^{1/4} R1, so F = G R0 - q^{1/4} H R1. Correct.
- **Rogers' identities** (Slater (20) and (16)): R0(q^4) = G(q)/(-q^2;q^2)_oo and R1(q^4) = H(q)/(-q^2;q^2)_oo.
  Checked through q^400. The functional equation is also checked through q^400.
- **Reduction.** F(q^4) = [G(q)G(q^4) - q H(q)H(q^4)]/(-q^2;q^2)_oo. The target is
  phi(q^5)/(q^4;q^4)_oo, where phi(q^5) = (q^10)^5/((q^5)^2 (q^20)^2) and
  (-q^2;q^2)_oo = (q^4;q^4)_oo/(q^2;q^2)_oo. This gives exactly the stated eta-quotient identity. The q-power
  bookkeeping is right: I computed by hand that each of the three generalized eta quotients carries q^{-1/12}.
- **Re-proof of the final identity on Gamma_1(20)** (`prove_eta20.py`):
  1. `prove_gamma1_identity([(1, 1), (-1, T2/T1), (-1, T3/T1)])` holds, at level 20 with bound 4.
  2. My own valence count:
     - I enumerated the 20 cusps of Gamma_1(20); their widths sum to 144, the index of +-Gamma_1(20).
     - I took the orders from Robins' formula.
     - The resulting bound on the order at infinity is 4, matching the library.
     - The q-expansion of 1 - u2 - u3 vanishes through q^16.
     - Robins' modularity conditions hold for both quotients: weight 0, and both sums are 0 mod 2. The leftover
       quadratic character of the ordinary eta part is a character mod 20, which is trivial on Gamma_1(20).
  3. As a direct check, the whole n = 4 identity, double sum against sum_k q^{5k^2/4}/(q)_oo, holds through q^150.
- **Side remark.** Ramanujan's "+" companion G(q)G(q^4) + q H(q)H(q^4) = (-q;q^2)_oo^2 also checks, through q^300.

## 3. Non-modularity for g != 1/n

### (a) Reduction — correct

- **(H) holds.** Hess F = -A - diag(x_i/(1-x_i)) is negative definite everywhere on the open orthant, since
  d^2/dlam^2 [-Li2(e^{-lam})] = -x/(1-x).
  - F -> -oo at infinity, because the quadratic term dominates and Li2 is bounded.
  - On a face lam_i = 0 the one-sided partial derivative -(A lam)_i - log(1 - e^{-lam_i}) is +oo, so no boundary
    point is a maximum.
- **The other hypotheses of Theorem A hold.** A_g is positive definite for g > 1/8, and B = b >= 0. Theorem A
  uses B >= 0 only in (2.2); negative off-diagonal entries (g < 1/4) and non-integral exponents are harmless.
  sigma = s - sum e_j = -2 and N = 2, so kappa = 0.
- **The three sums share one saddle.** b enters only through G_0 = -b.lam - ..., so all three f_b have the same
  V and kappa, and C_b = C_0 e^{-b.lam*} = C_0 Q^b. Hence
  F_g = C_0 e^{V/h}[P(0) + sum_m (sum_b s_b Q^b c_m(b)) h^m + O(h^{M+1})].
  All three error terms are relative to the same e^{V/h}. Since P(0) = 1 - Q1 + Q1 Q2 > 0, dividing by P(0) gives
  an expansion C_0 P(0) e^{V/h}(1 + sum c~_m h^m + O(h^{M+1})). So log F_g has the full expansion and
  F_g(e^{-h}) > 0 for small h.
- **What "no cancellation at leading order" means.** It is exactly P(0) != 0: the e^{V/h} terms do not cancel,
  so V, kappa and the multiplicative structure survive.
- **A cleaner view (I used it in my code).** Since q^{b.n} = e^{-b.lam}, F_g is one Laplace integral with the
  amplitude P(lam) = 1 - e^{-lam1} + e^{-lam1-lam2}. This amplitude is positive on the whole orthant, being at
  least 1 - e^{-lam1}.
- **Theorem B goes through verbatim.** It needs only F > 0 for small h on the real ray and the expansion of log F.
  Matching forces k = kappa = 0, c = D_1 and D_m = 0 for m >= 2.

### (b) Independent recomputation of D_2 — correct

**Saddle-point expansion** (`saddle.py`). This is my own derivation, sketched in the module docstring:
- the Bernoulli expansion of log(xq;q)_oo;
- -2 log(q)_oo = pi^2/(3h) - log(2pi/h) - h/12;
- one Laplace integral with amplitude P;
- Wick moments with covariance (A + diag(x/(1-x)))^{-1};
- 50 digits.

For all eight g it reproduces the table's Q, c_eff and D_2 to all 15 printed digits. Odd orders integrate to
exactly 0. My values of D_1 and D_3 are below.

| g | D_1 | D_2 (mine) | D_3 |
|---|---|---|---|
| 2/3 | -0.025348570881773 | +3.74057592139895e-6 | +1.72e-6 |
| 3/4 | -0.023937552504819 | +6.06669004816235e-6 | +3.00e-6 |
| 3/2 | -0.017380634861070 | -1.98136207804795e-4 | -1.56e-4 |
| 2 | -0.015858202967241 | -8.59100758087104e-4 | -8.30e-4 |
| 2/5 | -0.032564839161256 | -2.34273413674778e-7 | -9.31e-8 |
| 3/5 | -0.026682617128733 | +1.83811945448652e-6 | +8.00e-7 |
| 2/7 | -0.038722625320159 | +2.94942914768979e-8 | +2.35e-8 |
| 3/7 | -0.031466469026912 | -2.95779894100198e-7 | -1.16e-7 |

**Direct summation with extrapolation** (`direct.py`). This check is independent of the formal expansion's D_m.
- **Method:**
  - F_g(e^{-h}) is summed in python-flint arb balls at 256 bits.
  - h runs over 1/40, 1/60, ..., 1/400.
  - I form R(h)/h = (log F - V/h - log C)/h. V and C only normalize; D_1 is not subtracted.
  - R(h)/h is interpolated by a degree-7 polynomial in h.
- **Results** (extrapolated value against the saddle value):

  | g | D_1 | D_2 |
  |---|---|---|
  | 2 | agree to 18 digits | -8.59100758087e-4, agree to 12 digits |
  | 2/7 | agree | 2.94942914769e-8, agree to 12 digits |
  | 2/3 | agree | 3.7405759214e-6, agree |
  | 3/7 | agree | -2.957798941e-7, agree |

- **D_3 also agrees**, to 8 digits.
- **Stability:** dropping the largest h changes nothing at the printed precision.

Signs and sizes are confirmed. g = 2/7 is the smallest of the eight, and even there the D_2 term is about 1e-10
of R(h)/h at h = 1/400. That is far above the about 1e-26 noise of the sums.

**Sweep over the 872 rationals** (`sweep.py`, 30-digit floating point; a sanity sweep, not a certification):
- The count of 872 is correct.
- The smallest |D_2| is 4.43e-9, at g = 6/23, as stated.
- No sign contradicts the sign pattern stated in Section 3.
- The equal values at 5/21 and 5/19 are consistent with the observed duality g' = g/(8g-1).

### (c) Sanity at g = 1/n — correct

- **Saddle expansion.** For n = 1..7, D_2 and D_3 come out at about 1e-50, and D_1 = -1/48, -7/240, -1/28,
  -1/24, -1/21, -13/240, -1/16 exactly, all as claimed.
- **Two exact checks:**
  - At g = 1/4, C = sqrt(2/5), which agrees with sum q^{5k^2/4}/(q)_oo.
  - At g = 1, C = 1/2, which agrees with [(-q^{1/2})_oo + (q^{1/2})_oo]/2.
- **Direct summation** at g = 1/2, 1/3 and 1/4 gives |D_2| < 1e-21, which is extrapolation noise, and D_1 to
  18 digits.

## What I did not check

- The interval-arithmetic certification itself (mpmath.iv, Krawczyk), i.e. that the reported enclosures are
  rigorous. My checks agree with its midpoints to 15 digits and, for four g, by an independent method.
- n = 1, 3, 5, 6, 7, the c_eff symmetry, and the perturbative duality.
