# The family A_g = [[8g, 4g-1], [4g-1, 2g]]: which members are modular, and why the others are not

Notation as in `../RESULTS.md`: f_b = f_{A_g, b}(q) = sum_{n >= 0} q^{n^T A_g n/2 + b.n}/((q)_{n1}(q)_{n2}), and

    F_g = f_(0,0) - f_(1,0) + f_(1,1),       det A_g = 8g - 1 (positive definite iff g > 1/8).

Status labels: **PROVED** (complete proof here, using only classical identities that are cited), **CITED**
(proved in the literature), **PENDING** (another agent's work), **NUMERICAL** (verified exactly through q^300,
not proved).

## Summary

| n | A_{1/n} | c (q^c F modular) | c_eff | F_{1/n} | status |
|---|---|---|---|---|---|
| 1 | [[8,3],[3,2]] | -1/48 | 1/2 | sum q^{2m^2}/(q)_{2m} = q^{1/48} chi^{(3,4)}_{1,1} (Ising vacuum) | CITED (Andrews-van Ekeren-Heluani) |
| 2 | [[4,1],[1,1]] | -7/240 | 7/10 | (-q^{1/2};q)_oo G(-q^{1/2}) = q^{7/240}(chi^{(4,5)}_{1,1} + chi^{(4,5)}_{3,1}) | **PROVED** (product form) |
| 3 | (1/3)[[8,1],[1,2]] | -1/28 | 6/7 | [B_10 - q B_4 + 2q^{4/3} B_3]/(q)_oo = q^{1/28}(chi_{1,1} + chi_{5,1} + 2chi_{3,1})^{(6,7)} | PENDING (`../proof/`) |
| 4 | diag(2, 1/2) | -1/24 | 1 | sum_{k in Z} q^{5k^2/4} / (q)_oo | **PROVED** |
| 5 | [[8/5,-1/5],[-1/5,2/5]] | -1/21 | 8/7 | q^{1/21} eta (c^0_0 + 2c^0_2 + 2c^0_4), su(2)_5 string functions (Z_5 parafermions) | NUMERICAL |
| 6 | [[4/3,-1/3],[-1/3,1/3]] | -13/240 | 13/10 | (-q^{1/2};q)_oo [A_7 - q A_2 + 2q^{2/3} A_3]/(q)_oo | NUMERICAL |
| 7 | [[8/7,-3/7],[-3/7,2/7]] | -1/16 | 3/2 | (1/(q)_oo) sum_{j >= 0, m in Z, m = j mod 2} q^{j^2/2 + m^2/14}/(q)_j | NUMERICAL |

Here A_a = (q^a, q^{15-a}, q^15; q^15)_oo, B_a = (q^a, q^{21-a}, q^21; q^21)_oo, G is the Rogers-Ramanujan
product 1/((x;x^5)(x^4;x^5)) evaluated at x = -q^{1/2}, and chi^{(p,p')}_{r,s} are Virasoro characters normalized as
q^{h_{r,s}}(1 + ...). Every right-hand side times q^c is a modular function (eta quotients, generalized eta
quotients, unary theta functions over eta, or string functions times eta), so each identity implies the modularity
of F_{1/n}. All seven right-hand sides are verified against the double sums exactly through q^300 (`verify.py`,
`verify5.py`); the Virasoro forms for n = 1, 2, 3 through q^150 (`vir.py`).

Further results:
- **Non-modularity (PROVED, certified).** For each of the eight g in {2/3, 3/4, 3/2, 2, 2/5, 3/5, 2/7, 3/7}, and in
  fact for **every rational g = a/b in (1/8, 5] with b <= 24 other than 1, 1/2, ..., 1/7 (872 values)**, no q^c F_g
  is a weakly holomorphic modular form (any weight, any finite-index subgroup, any multiplier).
- **c_eff symmetry (PROVED for all g > 1/8)**: c_eff(g) + c_eff(g/(8g-1)) = 2, with c_eff the asymptotic effective
  central charge. For g = 1/n it equals -24c, giving c_eff(n) + c_eff(8-n) = 2.
- **No uniform proof found.** The modular members have different shapes (Virasoro characters, a c = 1 theta function,
  parafermion string functions, fermion times M(2,15) characters, Ising times theta). Section 5 records what was
  tried.

## 1. Elementary structure

**Functional equations** (Storzer (3.9): f_b - f_{b+e_j} = q^{A_jj/2 + b_j} f_{b + A e_j}). They give two-term forms

    F_g = f_(0,0) - q^g f_(4g, 2g) = q^{4g} f_(8g, 4g-1) + f_(1,1).

**Diagonal form.** With k = 2n1 + n2 and j = 2n1 - n2,

    n^T A_g n / 2 = g k^2 - n1 n2 = ((8g-1) k^2 + j^2)/8,

so F_g = sum_k q^{g k^2} S(k) with S(k) = sum_{2n1+n2=k} q^{-n1 n2}(1 - q^{n1} + q^{n1+n2})/((q)_{n1}(q)_{n2})
**independent of g** (RESULTS.md, `sk.py`). Equivalently F_g = CT_z [theta_{(8g-1)/8}(1/z) Psi(z)] with
Psi(z) = sum_k q^{k^2/8} S(k) z^k, a degenerate (rank-one form) Nahm sum with fugacity.

**Inversion.** A_g^{-1} = P A_{g'} P with g' = g/(8g-1) and P the coordinate swap (check: A_g^{-1} =
(1/(8g-1))[[2g, 1-4g],[1-4g, 8g]]). So 1/n <-> 1/(8-n).

**Real Nahm solutions.** Q2(1-Q1) = X^{4g}, Q1(1-Q2) = X^{2g} with X = Q1^2 Q2. Hence every real solution lies on the
g-independent curve Q2(1-Q1) = Q1^2 (1-Q2)^2, i.e. Q2 = 2x^2/((2x^2+1-x) + sqrt((1-x)(4x^2-x+1))) for Q1 = x, and
g = log(x(1-y))/(2 log(x^2 y)). As x runs over (0,1), g runs over (1/8, oo) monotonically (by uniqueness of the
positive solution for positive definite A). `curve.py`.

## 2. The modular members

### n = 1 (CITED)

Andrews, van Ekeren, Heluani, *The singular support of the Ising model*, IMRN (arXiv:2005.10769), Theorem 1, eq.
(1.4.5), is literally F_1 = chi_{Vir_{3,4}}(q) = sum_k q^{2k^2}/(q)_{2k}. Their proof (Section 4) finitizes both sides
(S_n, T_n in (4.1.1)) and proves S_n = T_n by a common recurrence found with the qMultiSum package, so it is
computer-assisted but complete. (Also F_1 = (1/2)[(-q^{1/2};q)_oo + (q^{1/2};q)_oo], the Jackson-Slater identity, and
F_1 = eta c^0_0 for su(2)_2.)

### n = 2 (PROVED)

**Theorem.** For A = [[4,1],[1,1]],  F = (-q^{1/2}; q)_oo G(-q^{1/2}), i.e. with t = q^{1/2}

    F = prod_{m = 3,5,7 mod 10} (1 + t^m) / prod_{m = 4,6 mod 10} (1 - t^m).

*Proof.* Summing over n2 by Euler, sum_j q^{j(j-1)/2} z^j/(q)_j = (-z;q)_oo, gives
f_(b1,b2) = sum_i q^{2i^2 + b1 i}(-q^{i+b2+1/2};q)_oo/(q)_i. With (-q^{i+1/2})_oo = (-q^{1/2})_oo/(-q^{1/2})_i and
(-q^{i+3/2})_oo = (-q^{1/2})_oo/(-q^{1/2})_{i+1},

    F/(-q^{1/2};q)_oo = sum_i q^{2i^2}/(q)_i [ (1-q^i)/(-q^{1/2})_i + q^i/(-q^{1/2})_{i+1} ] = T1 - T2,
    T1 = sum_i t^{4i^2}/((t^2;t^2)_i (-t;t^2)_i),   T2 = sum_i t^{(2i+1)^2}/((t^2;t^2)_i (-t;t^2)_{i+1}),

since (1-q^i)(1+q^{i+1/2}) + q^i = 1 + q^{i+1/2} - q^{2i+1/2}. Replace t by -t: (t^2;t^2)_i(t;t^2)_i = (t;t)_{2i} and
(t^2;t^2)_i(t;t^2)_{i+1} = (t;t)_{2i+1}, so T1(-t) - T2(-t) = sum_m t^{m^2}/(t;t)_m = G(t) by the first
Rogers-Ramanujan identity. Hence T1 - T2 = G(-t). QED

`prove_n2.py` checks each step through q^150. The product is a generalized eta quotient in tau/2 (prefactor
q^{-7/240}), and numerically it is the N = 1 vacuum chi_{1,1} + chi_{3,1} of the tricritical Ising model (`vir.py`).

### n = 3 (PENDING)

RESULTS.md (I): F = [B_10 - q B_4 + 2q^{4/3} B_3]/(q)_oo (M(2,21) form). Being proved in `../proof/`; I did not
duplicate it. Re-verified here through q^300. New observation (q^150): the same series is the D-series combination
chi_{1,1} + chi_{5,1} + 2 chi_{3,1} of the **unitary** minimal model M(6,7) (c = 6/7), so n = 1, 2, 3 are all unitary
Virasoro characters, of M(3,4), M(4,5), M(6,7).

### n = 4 (PROVED)

**Theorem.** For A = diag(2, 1/2),  F = sum_{k in Z} q^{5k^2/4} / (q;q)_oo.

*Proof.* The sum factorizes. With G = sum q^{n^2}/(q)_n, H = sum q^{n^2+n}/(q)_n, R0 = sum q^{n^2/4}/(q)_n and
R1 = sum q^{n^2/4+n/2}/(q)_n, and the rank-one functional equation R0 - sum q^{n^2/4+n}/(q)_n = q^{1/4} R1,

    F = G R0 - H (R0 - sum q^{n^2/4+n}/(q)_n) = G R0 - q^{1/4} H R1.

Rogers' identities (the rank-one Zagier cases (1/2, 0) and (1/2, 1/2); Slater's list) give
R0(q^4) = G(q)/(-q^2;q^2)_oo and R1(q^4) = H(q)/(-q^2;q^2)_oo, where G(q) = 1/(q,q^4;q^5)_oo, H(q) = 1/(q^2,q^3;q^5)_oo.
So the claim F(q^4) = phi(q^5)/(q^4;q^4)_oo is equivalent to

    G(q)G(q^4) - q H(q)H(q^4) = (q^10;q^10)^5 / ((q^2;q^2)(q^5;q^5)^2(q^20;q^20)^2).

In generalized eta quotients this is 1/(eta_{5,1} eta_{20,4}) - 1/(eta_{5,2} eta_{20,8}) = eta_10^5/(eta_2 eta_5^2 eta_20^2).
Dividing by the first term gives modular functions on Gamma_1(20), and `cue_series.prove_gamma1_identity` proves it
by the valence formula (the bound is q^4). QED (`prove_n4.py`, which also re-checks the Rogers identities and the
functional equation numerically.)

This is a "minus" companion of Ramanujan's G(q)G(q^4) + qH(q)H(q^4) = chi(q)^2.

### n = 5 (NUMERICAL: identified)

    F_{1/5} = q^{1/21} eta(tau) [c^0_0 + 2 c^0_2 + 2 c^0_4](tau),

where c^l_m are the su(2)_5 string functions; eta c^l_m are Z_5 parafermion characters (c = 8/7). Equivalently, by the
Kac-Peterson form eta^3 c^l_m = sum sgn(x) q^{7x^2 - 5y^2} over (x, y) in ((l+1)/14, m/10) + Z^2 and
(3/7 - l/14, 1/2 + m/10) + Z^2 with -|x| < y <= |x| (the sign convention was calibrated on su(2)_1, `kp2.py`):

    (q;q)_oo^2 F_{1/5} = q^{-1/28} [H_{0,0} + 2H_{0,2} + 2H_{0,4}].

Found by an exact linear fit over all string functions of su(2)_5 (`pf5.py`; the 30 functions span a 9-dimensional
space and the fit is overdetermined) and verified through q^300 (`verify5.py`). Not proved. The string functions are
vector-valued modular forms of weight -1/2, so the identity implies modularity of q^{-1/21} F_{1/5}.

### n = 6 (NUMERICAL: identified)

    F_{1/6} = (-q^{1/2};q)_oo [A_7 - q A_2 + 2 q^{2/3} A_3] / (q;q)_oo,   A_a = (q^a, q^{15-a}, q^15; q^15)_oo,

a free fermion times M(2,15) characters (c_eff = 1/2 + 4/5 = 13/10). It parallels the n = 3 formula (M(2,21),
indices 10, 4, 3). Found by prodmake on the classes mod 1/2 and recognizing (q^{1/2};q)(q^2;q^2) times the integral
class as the theta series (q^7,q^8,q^15;q^15) - q(q^2,q^13,q^15;q^15). Verified through q^300. Not proved.

Literature: this matrix is the inverse of Zagier's Example 4 up to the swap; Cao-Rosengren-Wang (arXiv:2303.01333)
proved Zagier's Example 5 (this matrix), but for the vectors B = (-1/6, 2/3), (1/2, 0), which lie in a different
coset of b-space from (0,0), (1,0), (1,1) (the functional equations only move b by Z e_j and A e_j, keeping
b1 + b2 mod 1, and here b1 + b2 is an integer while there it is 1/2). Their transformation (Theorem 1.1) does apply
and pulls out the factor (-q^{1/2};q)_oo, consistent with the formula above, but the remaining sum
sum_s q^{s^2/6} U(s) has non-collapsing inner sums U(s) (`u6.py`), and their Lemma 3.1 needs xy = q^2, which fails
here.

### n = 7 (NUMERICAL: identified)

    F_{1/7} = (1/(q;q)_oo) sum_{j >= 0} q^{j^2/2}/(q)_j  sum_{m = j mod 2} q^{m^2/14}
            = [ (-q^{1/2};q)_oo phi(q^{1/14}) + (q^{1/2};q)_oo phi(-q^{1/14}) ] / (2 (q;q)_oo),

with phi(x) = sum_m x^{m^2}; that is, Ising characters coupled to a theta function. Compare n = 1:
F_1 = [(-q^{1/2};q)_oo + (q^{1/2};q)_oo]/2. Verified through q^300. Not proved.

## 3. Non-modularity for other g

**Theorem.** Let g be one of 2/3, 3/4, 3/2, 2, 2/5, 3/5, 2/7, 3/7, or more generally any rational a/b in (1/8, 5]
with b <= 24 and g not in {1, 1/2, ..., 1/7}. Then for no complex c is q^c F_g a weakly holomorphic modular form
of any weight on any finite-index subgroup of SL_2(Z), with any multiplier.

*Proof.* (i) Each f_b satisfies Theorem A of `knot_tails/part2_nonmodularity.md`: A_g is positive definite, B = b >= 0,
W = I, E = (1,1), s = 0. Hypothesis (H) holds: Hess F = -A - diag(x_i/(1-x_i)) is negative definite on the open
orthant. F -> -oo at infinity, and dF/d lambda_i = -(A lambda)_i - log(1 - e^{-lambda_i}) -> +oo as lambda_i -> 0+, so
the maximum is interior. The saddle is the same for the three b, so

    f_b(e^{-h}) = C_0 Q^b e^{V/h} exp(d_1(b) h + ... + d_M(b) h^M) (1 + O(h^{M+1}))   (kappa = 0 here),

with Q the real Nahm solution. (ii) Hence F_g(e^{-h}) = C_0 e^{V/h} [P(h) + O(h^{M+1})] with
P(0) = 1 - Q1 + Q1 Q2 > 1 - Q1 > 0, and log F_g(e^{-h}) = V/h + log(C_0 P(0)) + sum_m D_m h^m, where the D_m come
from the three d-series (`nonmod.py`). (iii) The proof of Theorem B of KNOT_TAILS.md then applies verbatim (it only
uses positivity on the real ray and the expansion): a modular q^c F_g forces c = D_1 and D_m = 0 for m >= 2.
(iv) D_2 is enclosed by interval arithmetic (mpmath.iv, 40 digits, Krawczyk-certified saddle) and excludes 0:

| g | Q = (Q1, Q2) | c_eff | D_2 (radius < 1e-33) |
|---|---|---|---|
| 2/3 | (0.83264, 0.61477) | 0.60866 | +3.74057592139895e-6 |
| 3/4 | (0.84896, 0.63516) | 0.57492 | +6.06669004816235e-6 |
| 3/2 | (0.92016, 0.73648) | 0.40967 | -1.98136207804795e-4 |
| 2 | (0.93991, 0.77100) | 0.35470 | -8.59100758087104e-4 |
| 2/5 | (0.74234, 0.51113) | 0.78152 | -2.34273413674778e-7 |
| 3/5 | (0.81677, 0.59556) | 0.64054 | +1.83811945448652e-6 |
| 2/7 | (0.65902, 0.42342) | 0.92936 | +2.94942914768979e-8 |
| 3/7 | (0.75671, 0.52687) | 0.75515 | -2.95779894100198e-7 |

For the 872 rationals (b <= 24) D_2 is certified nonzero in every case (`nonmod_list.py`, logs
`nonmod_list_12_5.txt`, `nonmod_list_24_5.txt`); the smallest |D_2| is 4.4e-9 (g = 6/23). QED

*Calibration.* For g = 1/n, n = 1..7, the same code gives D_2, D_3, D_4 = 0 to about 1e-35 and
D_1 = -1/48, -7/240, -1/28, -1/24, -1/21, -13/240, -1/16, the q-exponents above. (For n = 1, 2, 4 this vanishing is
a theorem, since F_{1/n} is proved modular.)

**Observed (numerical, 20+ digits at 10 points): a perturbative duality.** With g' = g/(8g-1),

    D_m(g') = (-1)^m D_m(g)  (m >= 2),        D_1(g) + D_1(g') = -1/12        (`sym.py`).

(Corrected: an earlier version had D_m(g') = D_m(g); the article's recomputation shows
D_3(g') = -D_3(g), so the sign alternates. Checked for m = 2, 3.) So the normalized real-ray
series of F_g and F_{g'} agree up to h -> -h. This explains the sign pattern of D_2, seen on a coarse scan of
the curve (`curve.py`) and confirmed by the signs of all 872 certified values above: D_2 < 0 on (1/8, 1/7) and on (1, oo); > 0 on (1/7, 1/6) and (1/2, 1); < 0 on
(1/6, 1/5) and (1/3, 1/2); > 0 on (1/5, 1/4) and (1/4, 1/3); with simple zeros at 1/7, 1/6, 1/5, 1/3, 1/2, 1 and a
double zero at the fixed point 1/4 (where d g'/dg = -1, so the symmetry forces D_2'(1/4) = 0). D_3 has a simple
zero at 1/4. Near g -> 1/8 and g -> oo, |D_2| grows (about -0.0065/Q1^2 as Q1 -> 0).

**Gap: all real g.** D_2 is an explicit rational function of (Q1, Q2, g) along the curve of Section 1, so "D_2 != 0
for all g in a compact range except the 1/n" is a finite interval computation in principle. I implemented it with
interval dual numbers (`dual.py`, `dcurve.py`, `scratch/cover.py`), but the naive enclosure of D_2' blows up like
4e4 x (width) (D_2 is a cancellation of terms 1e5 times larger), so pieces of width about 1e-6 would be needed
over (0,1): days of computation. Taylor-model arithmetic (or the exact symbolic D_2, which sympy could not produce
in reasonable time) would make it feasible; a complete statement also needs separate asymptotic arguments at
g -> 1/8 and g -> oo. Not done.

## 4. The c_eff symmetry (PROVED)

Let c_eff(g) be defined by log F_g(e^{-h}) ~ (pi^2/6) c_eff(g)/h. By (ii) above, c_eff(F_g) = 6V/pi^2 for the
positive definite A_g, since the leading coefficient 1 - Q1 + Q1 Q2 is positive (no cancellation).

**Proposition.** For every positive definite symmetric A of rank r, c_eff(A) + c_eff(A^{-1}) = r. In particular
c_eff(g) + c_eff(g/(8g-1)) = 2 for all g > 1/8.

*Proof.* At the saddle, lambda = -log Q with 1 - Q_i = prod_j Q_j^{A_ij}, i.e. A lambda = -log(1-Q). Then
lambda.A.lambda = sum_i log Q_i log(1-Q_i), and V = F(lambda) + r pi^2/6 = sum_i [pi^2/6 - Li_2(Q_i) -
(1/2) log Q_i log(1-Q_i)] = sum_i L(1-Q_i), where L is the Rogers dilogarithm, L(x) + L(1-x) = pi^2/6. So
c_eff(A) = sum_i L(1-Q_i)/L(1). Put Q' = 1 - Q in (0,1)^r: log Q = A^{-1} log(1-Q) says
1 - Q'_i = prod_j Q'_j^{(A^{-1})_ij}, so Q' is the real solution for A^{-1} (unique, A^{-1} being positive
definite), and c_eff(A^{-1}) = sum_i L(Q_i)/L(1) = r - c_eff(A). Finally A_g^{-1} = P A_{g'} P, and permuting
coordinates does not change c_eff. QED

For g = 1/n the q-exponent c (q^c F modular) is D_1 (Theorem B argument), and -24 D_1(1/n) = 6V/pi^2 for each n
(1/2, 7/10, 6/7, 1, 8/7, 13/10, 3/2, matching to 30 digits; for the identified modular forms this is also visible
from the S-transform). So the RESULTS.md statement c_eff(n) + c_eff(8-n) = 2 holds with either meaning. The finer
identity c(n) + c(8-n) = -1/12 is the case g = 1/n of the observed D_1(g) + D_1(g') = -1/12 (numerical).

## 5. Toward a uniform proof (negative results)

- S(k) is not a Bailey pair relative to a = 1 with simple alpha (`bailey.py`: alpha_1 = -(1+q^3),
  alpha_2 = (1+q^2)(q^5+q^4-2q^2+1), ..., dense Laurent polynomials).
- (q)_oo S(k) and q^{k^2/8} S(k) have no product or sparse form (`scratch/uk.py`, `scratch/spk.py`), as RESULTS.md
  already noted.
- The modular members are of genuinely different types: unitary Virasoro characters (n = 1, 2, 3), a rank-one
  theta function over eta (n = 4), Z_5 parafermion string functions (n = 5), a free fermion times M(2,15)
  characters (n = 6), and Ising characters coupled to a theta function (n = 7). Inverse pairs share structure
  (n = 3 and 6 both use 1, -q, 2q^e times three Andrews-Gordon products; n = 1 and 7 are the same pair of products
  (+-q^{1/2};q)_oo, with and without theta functions), but I found no transformation taking one member to another.
- The proofs that work are special: Euler summation needs A_22/2 = 1/2 (only n = 2); factorization needs A diagonal
  (only n = 4). For n = 5, 6, 7 no diagonal entry is in {0, 1/2} even after the two-term reductions, so a
  constant-term proof (Rosengren; Cao-Rosengren-Wang) needs two constant terms and leads to Appell-Lerch sums whose
  mock parts must cancel. That is the most promising route, but I did not complete it. The CT representation
  F_g = CT_{z,y}[theta_{(8g-1)/8}(1/z) theta_{1/8}(1/y) (1 - zy + z^3/y)/((z^2/y^2;q)_oo (zy;q)_oo)] is uniform in g
  and is a natural starting point.

## Files

- `fser.py`, `ser.py`: exact q-expansions of F_g on the grid q^{1/N} (via `../qser.py`); truncated series helpers.
- `verify.py` (n = 1, 2, 3, 4, 6, 7, through q^T), `verify5.py` (n = 5), `vir.py` (Virasoro forms).
- `prove_n2.py`, `prove_n4.py`: the two proofs (n = 4 calls `cue_series.prove_gamma1_identity`).
- `kp2.py`, `pf5.py`: Kac-Peterson string functions and the fit that found n = 5.
- `nonmod.py` (D_m for F_g, interval-certified), `nonmod_list.py` + logs, `sym.py` (duality), `curve.py`,
  `dcurve.py`, `dual.py` (the real-solution curve; interval dual numbers).
- `bailey.py`, `u6.py`: uniform-proof attempts. `scratch/`: exploratory searches (product/theta fits).
- Literature used (in `papers/nahm/`): AvEH (Ising), Wang (Zagier rank two), Cao-Rosengren-Wang (Example 5).


## Note added after review

The summary table's prefactors (q^{1/48} for n = 1, q^{7/240} for n = 2, q^{1/28} for n = 3) use the standard character normalization chi = q^{h - c/24}(1 + ...). With the normalization q^h(1 + ...) stated earlier in this document, F_{1/n} equals the character combination exactly, with no prefactor. No proof is affected (nahm_family/referee_family.md).
