# Referee report: `scripts/nahm_family/n3/PROOF.md`

The claims under review are the two modular combinations of rank-2 Nahm sums for `A = (1/3)[[8,1],[1,2]]`:

    (1) f_(0,0) - f_(1,0) + f_(1,1)            = [J_{10,21} - q J_{4,21} + 2 q^{4/3} J_{3,21}]/J_1,
    (2) f_(-1/3,1/3) + f_(1/3,-1/3) - f_(2/3,1/3) = [2 J_{9,21} + q^{2/3} J_{5,21} + q^{5/3} J_{2,21}]/J_1.

**Verdict: (1) and (2) are proved.** I re-derived every algebraic step by hand and checked each one with my own code. I
did not use the author's scripts; the only library calls are cross-checks of the cusp data in step 6. I found no
mathematical gap in the chain of the proof. There are two expository points (one range of summation should be stated,
and the reflection needs absolute convergence of each separate sum). There is one wrong statement, in a remark the proof
does not use (Remark 8.3: the condition should be gamma > 1/6, not gamma > 1/8). One citation could not be checked
against Slater's original, because page 160 is missing from both scans.

All scripts are in this folder. Run them from the repository root with `.venv/bin/python`. The logs are `ref*.log`.

| script | what it checks |
|---|---|
| `ref1_identities.py [NQ]` | (1) and (2) directly, exactly, through `q^1000`, plus a negative control |
| `ref2_lemma1_steps.py [NQ]` | Lemma 1 for all six `b`, with `c_L, c_r` recomputed from the formula. Also every intermediate form of Sections 6 and 7, and Lemma 4. Exact, in `y = q^{1/48}`, through `q^48` |
| `ref3_finite.py` | (B1)-(B6) as Laurent-polynomial identities for `n <= 30`, and the parity claims behind `Q -> -Q`. Every step of the Bailey-inversion proofs (instances of GR (II.10)/(II.11), the reversal `q -> 1/q`, the closed forms of `alpha_n`, and the forward Bailey relation) by exact rational evaluation, `n <= 15`. The general GR (II.10), (II.11) as stated, at random complex parameters (mpmath) |
| `ref4_slater.py [N]` | (S81), (S82), (S118), (S119): sum side against the product of PROOF.md and against Sills' printed product, and the Section 4 product forms of `P(-Q)`, `P2(-Q)`, through `q^300` |
| `ref5_theta.py [--exact]` | both final theta identities, built mechanically from the Slater products. Includes the eta-quotient conversion, Robins' criterion, my own enumeration of the cusps of `Gamma_1(252)` with orders and valence bound, and my own series check to the bound. `--exact` adds the library's exact generator test `is_modular(252)`, which is slow |
| `src/` | page images of Sills' annotated list (A.81, A.82, A.118, A.119) and of Slater 1952 pp. 159, 161, 165 |

---

## 1. Identities (1) and (2) recomputed: **correct**

`ref1_identities.py` computes the double sums in `x = q^{1/3}`. It multiplies by `J_1`, computed from the pentagonal
number theorem, and compares with `j(q^a;q^21)`, computed as bilateral triple-product sums. It shares no code with the
author's helpers. Both identities hold exactly through `q^1000`. Changing the coefficient 2 to 1 makes (1) fail, which
confirms that the check can detect an error.

## 2. Lemma 1: **correct**

- **Absolute convergence and interchange.** Euler's formula `(z;q)_oo = sum_j (-1)^j q^{C(j,2)} z^j/(q)_j` holds for
  all `z`. At `z = q^{n+1}` it gives `(q^{n+1};q)_oo`. This equals `(q)_oo/(q)_n` for `n >= 0` and is exactly 0 for
  `n <= -1`, because of the factor `1 - q^0`. So summing `n1` over all of `Z` adds only zero terms, and the identity holds
  termwise for each fixed `(n,k)`. The quadratic part of `E(n,j,k)` has Hessian `M = [[8/3,1,1/3],[1,1,0],[1/3,0,2/3]]`.
  I recomputed its leading minors: `8/3`, `5/3` and `det M = 1`, so `M` is positive definite. With
  `1/|(q)_j| <= 1/(|q|;|q|)_oo`, the triple series over `Z x Z_{>=0}^2` is dominated by a positive-definite theta
  series, so it converges absolutely. This justifies both the interchange and the regrouping by `(mu, L, r)`.
- **Diagonalization.** I redid it by hand:
  - `mu^2/48 = 4n^2/3 + n(3j+k)/3 + (3j+k)^2/48`;
  - `j^2/2 + k^2/3 - (3j+k)^2/48 = (15j^2 - 6jk + 15k^2)/48`, which is `L^2/2 + 3r^2/4` at `j = L+r`, `k = L-r`;
  - the linear part is `j/2 + b2 k - b1(3j+k)/8 = c_L L + c_r r` with `c_L = 1/2 - b1/2 + b2` and
    `c_r = 1/2 - b1/4 - b2`;
  - completing the square gives `-3b1^2/16` and the index shift `+3b1`;
  - the map `(n,j,k) -> (mu,j,k)` is a bijection onto `mu = 3j+k = 4L+2r (mod 8)`.

  The six table rows agree with these formulas. `ref2` checks Lemma 1 for all six `b`, with `c_L, c_r` computed from the
  formula rather than copied from the table.

## 3. Shift and reflection: **correct** (one expository point)

I checked every change of variables by hand and numerically (`ref2`, each intermediate form through `q^48`).

- **Section 6, Step 2.** `(q^{L-r} - 1)/(q)_{L-r} = -1/(q)_{L-r-1}`. The substitution `(L,r) -> (L'+1/2, r'-1/2)` maps
  `{L-r >= 1, L+r >= 0}` bijectively onto `Lambda`, and it swaps `Lambda_0` and `Lambda_1`. The constants cancel, giving
  the exponent `L'^2/2 + 3r'^2/4 + (L'-r')/2`, and the index becomes `4L'+2r'+4`.
- **Section 6, Step 3.** `K(L,-r) = (-1)^{2r} K(L,r)`. Then
  `T_{4L-2r+4} = T_{-(4L-2r+4)} = T_{4L+2r+4-8L} (mod 8)`, and `8L = 0` or `4 (mod 8)` on `Lambda_0` or `Lambda_1`. On
  `Lambda_1` the sign `(-1)^{2r} = -1` turns `-T` into `+T`, which is where the **coefficient 2** comes from. On
  `Lambda_0` the result is `T_{4L+2r} - T_{4L+2r+4}`.
- **Section 6, Steps 4-5.**
  - For odd `r`, `T_2 = T_6` kills the terms.
  - For `r = 2s`, the bracket is `(-1)^{L+s}(T_0-T_4)` and the total sign is `(-1)^s`.
  - On `Lambda_1`, `L = l+1/2` and `r = rho+1/2` give the exponent `l^2/2 + l + rho(3rho+5)/4 + 13/16`, the sign
    `(-1)^{l+rho+1}` and the index `4l+2rho+3`. The class is `T_3` when `l + floor(rho/2)` is even and `T_1` when it is
    odd.
  - With (B2) and (B3), the prefactor is `q^{13/16} Q^{-1} = q^{5/16}`. The `q^{1/3}` (i.e. `t^2`) classes come from
    `q^{5/16} q^{1/48} = q^{1/3}`, using Lemma 4's `T_1 +- T_3 = q^{1/48}(...)`.
- **Section 7, Step 2.**
  - The `B`-shift gives exponent `L^2/2+3r^2/4+L/2-1/12` and index `4L+2r+2`.
  - `1/(q)_{m+1} - 1/(q)_m = q^{m+1}/(q)_{m+1}` holds also at `m = -1`.
  - The back-shift gives `K q^{L-r/4-1/48} T_{4L+2r+1}`; the constants sum to `-1/48`.
- **Section 7, Steps 3-5.**
  - `T_{4L+2r+1}` is `T_1` or `T_3` according to the parity of `L + ceil(r/2)`.
  - On `Lambda_1`, the bracket `T_{4l-2rho-4} - T_{4l-2rho}` vanishes for odd `rho`. For `rho = 2 sigma` it equals
    `(-1)^{l-sigma+1}(T_0-T_4)`, the total sign is `(-1)^sigma` and the exponent is `l^2/2 + 3l/2 + 3sigma^2 + sigma + 2/3`.
  - Lemma 4 is also correct: `T_0-T_4 = phi(-q^{1/3})`, `T_1+T_3 = q^{1/48} psi(q^{1/6})` and
    `T_1-T_3 = q^{1/48}(t;t^2)(t^4;t^4)`.

**Expository point (minor).** In Section 7, Step 2.1, the shifted `B`-sum runs over `{L-r >= -1, L+r >= 0}`, not over
`Lambda`. On the extra boundary line `L - r = -1` the kernel is `1/((q)_0 (q)_{L+r})`, which is not zero. The proof is
right under the convention of Section 1, where `1/(q)_n = 0` for `n < 0` and sums run over all half-integer pairs.
Step 2.2 handles `m = -1` correctly. But the phrase "the same exponent and index as `C`" invites the reader to take the
sum over `Lambda`. `ref2` confirms that dropping the boundary line breaks the identity. *Fix:* state the range
explicitly.

**Expository point (trivial).** The reflections are applied to one sum at a time, so each sum must converge absolutely
on its own. It does, since `L^2/2 + 3r^2/4` is positive definite on `Lambda` and `T_m` is bounded, but this is not said.

## 4. The six finite identities (Lemma 2): **correct**

- **Statements.** (B1)-(B6) hold exactly for `n <= 30` (`ref3`).
- **Bailey inversion.** The inverse matrix is the standard one. I checked the hand reduction to
  `(q^{-n}, q^n)_j q^j` for `a = 1` and to `(q^{-n}, q^{n+1})_j q^j` for `a = q`: the power of `q` collapses to
  `C(n,2) + j` and the sign to `(-1)^n`. `ref3` checks the forward relation `beta = M alpha` with the computed `alpha`.
- **Reversal `q -> 1/q`.** I verified both reversed-sum identities termwise, using
  `(x;q^{-1})_j = (-x)^j q^{-C(j,2)} (1/x;q)_j`; the net power is `q^j` in both cases. They are also checked exactly.
- **GR identities.** As written in PROOF.md, (II.11) is the `q`-Gauss second theorem
  `2phi2(a,b; sqrt(abq), -sqrt(abq); q, -q)` and (II.10) is the `q`-Bailey sum `2phi2(b, q/b; c, -q; q, -c)`. Both are
  stated correctly (mpmath check at random complex parameters). The numbering agrees with McLaughlin-Sills-Zimmer's
  survey (`papers/nahm/from_dropbox/mss.txt`, Identities 10-11). I could not open Gasper-Rahman itself.
- **(B1).** I recomputed the terminating evaluations by hand: `0` for odd `n` and `(-1)^m q^{-m^2}` for `n = 2m`. That
  gives `alpha_{2m} = (-1)^m q^{3m^2}(q^m + q^{-m})`, and (B1) follows.
- **(B2).** By hand, (II.10) evaluates to `q^{-m^2+m/2}(1+Q)/(1+q^{2m+1/2})` for `n = 2m` and to
  `q^{-m^2-m/2}(1+Q)/(1+q^{2m+3/2})` for `n = 2m+1`. After reversal, the closed forms of `alpha` equal
  `(c_rho + c_{-1-rho})/(1-q)`; for example `c_{2m} + c_{-1-2m} = q^{3m^2+m/2-1/2}(1 - q^{2m+1/2})`. `ref3` checks this
  exactly as well.
- **(B3), (B5) by `Q -> -Q`.** Both sides are Laurent polynomials in `Q`, and the parity identities hold. They depend
  only on the residue mod 4, and I checked them for `|rho| < 200`.
- **(B4) from (B2) and (B6) from (B1).** The `q`-Pascal steps are right. The fixed-point-free involution `rho -> -1-rho`
  (respectively `s -> -1-s`) preserves the Gaussian polynomial and the exponent and flips the sign. The base case
  `S(0) = 1` is right.

## 5. Slater's identities: **correct** (citation caveat)

- **Sills' list.** I read Sills' annotated list (a scanned PDF, copied from the Dropbox collection; page images are in
  `src/`).
  - A.81 is `sum q^{n(n+1)/2}/((q;q^2)_n (q)_n) = prod (7n-1, 7n-6, 7n; 14n-5, 14n-9)(1+q^n)/(1-q^n)` (Rogers 1917).
  - A.82 is `sum q^{n(n+3)/2}/((q;q^2)_{n+1} (q)_n) = prod (7n-3, 7n-4, 7n; 14n-1, 14n-13)(1+q^n)/(1-q^n)`.
  - A.118 and A.119 are as stated in PROOF.md.
- **Equivalence with PROOF.md's forms.** The sums agree, since `(-q)_n/(q)_{2n} = 1/((q)_n(q;q^2)_n)` and
  `(-q)_n/(q)_{2n+1} = 1/((q)_n(q;q^2)_{n+1})`. The products agree by rearranging factors. For (S81), for example,
  `J_{1,7}J_{5,14}J_{2,14}J_{3,14}J_{4,14} = J_1 J_14^4`, since `J_{1,7} = J_{1,14}J_{6,14}(q^7;q^14)/J_14`.
  `ref4` checks sum = PROOF.md product = Sills product for all four, through `q^300`.
- **Slater's original.** (118) and (119) agree with Slater's original page 165 (from Bailey pairs A(3), A(4)), which
  matches the author's labels. Page 160 of Slater 1952, which carries (76)-(83), is **missing** from both scans
  (`papers/nahm/from_dropbox/slater52.pdf` and the Dropbox copy). So (81) and (82) could only be checked against Sills'
  list. These are classical theorems (Rogers 1917), and the statements used are correct. *Suggestion:* also cite Rogers
  (1917) or Sills' list, and check against a complete scan.
- **Substitutions `q -> +-Q`.** In Section 6 Step 5 and Section 7 Step 4, `(q)_{2l+1} = (Q^2;Q^2)_{2l+1}` and
  `q^{l^2/2+l} = Q^{l^2+2l}`. At `x = -Q` the sign `(-1)^{l^2+2l} = (-1)^l` combines with `(-x;x^2)` becoming
  `(Q;Q^2)`, which gives exactly the `(-1)^l (Q;q)_{l+1}` term. Correct. The Section 4 product forms of `P(-Q)` and
  `P2(-Q)` are also checked (`ref4`). The theta-identity proof in `ref5` does not use them: there `x = -t^3` is
  substituted mechanically into the Slater products.

## 6. Final theta identities: **correct**

`ref5_theta.py` rebuilds all twelve terms from the Slater products and the Lemma 4 thetas. It does not reuse the
author's hand-derived `Pm`.

- Every term is `c t^e prod_k (1-t^k)^{E(k mod 252)}` with `E` even, so it is a generalized eta quotient in
  `eta_{252,g}`, `eta(126 tau)` and `eta(252 tau)`, of weight 1/2. The leftover power of `t` is the same for all six terms
  of each identity: `t^{-1/28}` for (1) and `t^{-9/28}` for (2). So each identity is a genuine linear relation among
  eta quotients.
- After dividing by the first term, every quotient has weight 0 and satisfies Robins' criterion on `Gamma_1(252)`. I
  computed the criterion myself; it is a sufficient condition.
- Cusps: I enumerated the cusps of `Gamma_1(252)` myself. There are 480 = `(1/2) sum_{d|N} phi(d)phi(N/d)`, with widths
  `N/gcd(c,N)` summing to `20736 = [PSL_2(Z) : +-Gamma_1(252)]`. I computed the orders with the formula
  `ord_{a/c} eta_{delta,g} = gcd(c,delta)^2/(2 delta) P2(ag/gcd(c,delta))`. Bound
  `-sum_{c != inf} min_i ord_c = 1008` for both identities, as claimed. My first version of this script wrongly dropped
  the 35 cusps `a/252` with `a != +-1 (mod 252)`, which are not `Gamma_1`-equivalent to infinity, and got 948 and 984.
  After the fix my per-cusp orders agree with `cue_series` at all 479 finite cusps.
- My own series computation shows both six-term sums vanish through `t^1009`. That is more than the bound, so both
  identities hold. A perturbed coefficient gives a nonzero series (negative control).
- `ref5_theta.py --exact` also runs the library's exact generator test `GeneralizedEtaQuotient.is_modular(252)` on every
  quotient. It is slow (minutes per quotient). It returns True for all quotients of both identities
  (`ref5_exact.log`).

## 7. Other remarks on the text

- **Remark 8.3: minor error, not used in the proof.** "Lemma 1 holds for every gamma > 1/8" is wrong. For
  `A_gamma = [[8g, 4g-1],[4g-1, 2g]]`, the Hessian of the `(n1, j, n2)` exponent is `[[8g,1,4g-1],[1,1,0],[4g-1,0,2g]]`,
  with leading minors `8g`, `8g-1` and `6g-1`. It is positive definite iff **gamma > 1/6**. For `gamma = 1/7`, and
  already at `gamma = 1/6`, the triple series in Lemma 1 does not converge absolutely. This matches the remark's own
  `r`-coefficient `(6 gamma-1)/(4 gamma)`, which is `<= 0` for `n = 6, 7`. *Fix:* replace `1/8` by `1/6`; so `n = 6, 7`
  are not covered.
- **Section 0.** The `chi_a` normalizations check out: the exponents are `-1/28, 27/28, 109/84` and `1/84, 57/84, 141/84`.
- The other side claims in Section 8 (the two-term form, the constant-term form, the split mod 3) are not used. I did
  not check them.

## Summary table

| step | verdict |
|---|---|
| 1. Identities recomputed (through `q^1000`) | correct |
| 2. Lemma 1: convergence and interchange; diagonalization | correct |
| 3. Shift and reflection, parity, coefficient 2, `q^{1/3}` classes | correct; minor expository point (state the range `L-r >= -1` in Sec. 7 Step 2.1) |
| 4. (B1)-(B6), Bailey inversion, reversal, GR (II.10)/(II.11), involutions | correct |
| 5. Slater (81), (82), (118), (119); `q -> +-Q` | correct; (81)/(82) checked against Sills only (page 160 missing from the scans) |
| 6. Theta identities on `Gamma_1(252)`, bound 1008 | correct (re-proved independently) |
| Remark 8.3 (not used) | minor error: gamma > 1/6, not 1/8 |

**Overall: (1) and (2) are proved.**


## Note added after the second review

The 'error outside the proof' above (that Lemma 1 needs g > 1/6) is withdrawn. The referee of the N = 5, 6 proofs showed (nahm_family/referee_n56.md) that the series only needs the form to be positive on the summation cone n1 in Z, j, k >= 0; completing the square in n1 shows this holds for every g > 1/8, and at g = 1/6 the kernel of the form points out of the cone. So Remark 8.3 of the N = 3 proof is correct as written.
