# Referee report 2: RESULTS2.md, Theorems A and B for the 8_5 tail (2026-12-18)

Scripts are in this directory. Run them from the repo root with `.venv/bin/python`. None of them imports or
copies `perturbative.py`, `laplace_generic.py` or any other script of the original write-up (now in `scripts/knot_tails/`).

(Of the scripts below, only `exact_d2.py` is in the repository, as `scripts/knot_tails/exact_d2_independent.py`.)

- `exact_d2.py`: my own Wick and Euler-Maclaurin expansion in exact arithmetic over Q(X). Gives C, V1, d1, d2, d3. Runs in about 1 s.
- `generic_pert.py`: the same expansion for any generalized Nahm datum, in mpmath at 40 digits. Covers 8_5 and P(3,5,2).
- `direct_sum.py`: direct summation of log Phi(e^{-h}) at 55 digits for h = 1/n, n = 40..800 (25 values). Output is in `direct_values.txt`.
- `extrapolate.py`: polynomial (Richardson/Neville) extrapolation of the direct sums. Output is in `extrapolate.log`.
- `spot_checks.py`: D(xi), the q-expansion of P(3,5,2), and direct summation plus extrapolation of P(3,5,2). Output is in `spot_checks.log`.

## Verdict

- **Theorem A is proved.** I found no gaps. There are four minor errors, all with one-line fixes, listed below. None affects the result.
- **Theorem B is proved, given Theorem A (with M = 2) and d2 != 0.** The lemma and the logic are correct, including the multiplier and branch issues. There is one wording point on the logarithm.
- **My d2 agrees with the claimed value.** My computation over Q(X) gives exactly
  d2 = 6309/85184 + (2575/42592) X + (3819/85184) X^2 = 0.120185553555315963120613427908...
  It also reproduces d1 and d3 exactly. Direct summation plus extrapolation agrees to 34 digits.
- **d2 != 0 needs no interval arithmetic.** All three rational coefficients are positive and X > 0, so d2 > 0. The only real input is that the exact formula is correct, and that is now confirmed by an independent derivation and by numerics.

## (1) Theorem A, step by step

| step | verdict |
|---|---|
| (1.1) exact rewriting, sigma = s - sum e_j | correct |
| (H); uniqueness of the maximizer and of the critical point (Section 1) | correct |
| (2.1) crude bound | correct. In fact 0 <= log(q)_m - (Li2(e^{-mh}) - pi^2/6)/h <= delta/2, because lambda decreases |
| (2.2) | correct (uses B >= 0 and the two-sided (2.1)) |
| 2.2 localization claim, and (2.3) | correct. Point counts O(h^{-N}) and O(h^{-N/2}), e^{c0 delta} = O(h^{-2c0}), R^2 = (c1 - V + 1)/a all check out |
| Lemma EM (2.3) | correct. Bounds are uniform for u >= u0 and 0 < h <= 1, for every derivative. The remainder is in fact O(h^{2R+1}); the stated O(h^{2R}) is weaker but enough |
| (2.4), (2.5) | correct. Every w_j.lam >= u0 on K because w_j is nonzero in Z_{>=0}^N |
| Lemma P1 | **minor error.** "By (H) and compactness, Hess F <= -2c'I on K" does not follow from (H) for an arbitrary rho: strict concavity only gives Hess F <= 0 away from lam*. Fix: also shrink rho so that Hess F is negative definite on K, which is possible by continuity at lam*. Alternatively, use only the quadratic-growth bound F - F* <= -c'\|lam - lam*\|^2 on K, which follows from nondegeneracy plus uniqueness of the maximizer. For the pretzel family the point is moot, since Hess F <= -A. The derivative and Faa di Bruno bounds are correct |
| Lemma P2 (Poisson summation) | correct. The scaling h^{-N/2} phi_hat(m/sqrt h) e^{2 pi i m.a/sqrt h} is right; the decay \|phi_hat(xi)\| <= C_L \|xi\|^{-L} is uniform in h by P1; the sum over m != 0 converges for L > N |
| 2.5 Laplace's method | correct. One wording slip: "\|P_h(x)\| <= C h^{1/2}(1+\|x\|)^3" is true only for \|x\| <~ h^{-1/2}, but it is used only on \|x\| <= h^{-1/8}, where it holds. Also not written out but harmless: the Euler-Maclaurin remainder E_R contributes O(h^{2R+1/2}\|x\|) to r_h; take 2R >= M+1. The parity argument and the cutoff error O(e^{-c h^{-1/4}}) are correct |
| 2.6 assembly | correct, with **one minor omission**: chi must satisfy 0 <= chi <= 1, or at least be bounded, so that sum (1 - chi(nh)) (q)_oo^s T(n) is bounded by (2.3). Wording: the c_m are the coefficients of exp(sigma h/24 + h G1* + h^3 G3* + ...) times (1 + sum gamma_m h^m), not of (2.6) alone. The final remark of 2.6 says this. kappa = -(sigma+N)/2 and C = (2 pi)^{(sigma+N)/2} det(H')^{-1/2} e^{G0*} are correct |
| (H) for 8_5 (Proposition 3.1 with k = u = 1) | correct. I rechecked Hess Q, the conditions -a + c < 0 (y + xy < 2) and ab > c(a+b) (x + y < 2), and the boundary argument (derivative -> +infinity along the indicator vector of the zero coordinates, with net coefficient +2 log(1/t) when l_k = p_u = 0). Hess F < -2I, so the maximizer is nondegenerate |
| uniformity in the summation variables | correct. Inside K, Lemma EM is uniform in u >= u0. Outside K', only (2.1) is used, and it is uniform in m, including m = oo |

## (2) Theorem B

- **Lemma 4.1: correct.**
  - With g = f\|_k S, a fixed branch gives exactly f(ih/2pi) = (2 pi i/h)^k g(2 pi i/h), so A = (2 pi)^k e^{i pi k/2} b_{n1}.
  - lambda = 4 pi^2 (n1 + kappa)/w is allowed to be complex (non-unitary v), and so is k. The proof never uses reality.
  - An irregular cusp (only -T^w in the stabilizer) only changes the constant in g(tau + w) = const g(tau), so the expansion is still of the stated form.
  - The tail bound uses absolute convergence at tau = 2 pi i/h0. In the sector version, Re(1/h) >= sin(eps)/\|h\| and 2 pi i/h stays in H.
  - Finite index is used only to get a finite width w.
- **Logic: correct.**
  - Wording point: rather than "the right side is positive", say that log Phi(e^{-h}) = log A - k log h - lambda/h + ch + log(1 + O(e^{-c'/h})) + 2 pi i m(h), where m(h) is an integer-valued continuous function of h and hence constant.
  - Then subtract Theorem A's real expansion. Multiplying by h gives lambda = -V1. The log h term gives k = 1/2. Next come a = log C and c = d1, then d2 h^2 = O(h^3). All steps are valid with complex lambda, k, a, c.
  - Only M = 2 of Theorem A is used.
- Remarks 1 to 3 and the scope statement are accurate: Theorem B does not exclude mock modular forms, and sums of forms are restricted to unitary multipliers. I did not referee Theorem B'.

## (3) d2, C, d1: independent computation

- **Method** (`exact_d2.py`):
  - log[(q)_oo^2 T(a,b)] = -log(q)_oo - h(a^2+a+b^2+b) + 2 l_h(ah) + 2 l_h(bh) - l_h((a+b)h).
  - Euler-Maclaurin gives l_h ~ -Li2/h - g/2 - (h/12) g' + (h^3/720) g'''.
  - The Dedekind expansion contributes -h/24 for sigma = -1.
  - Lattice sum to h^{-2} times the integral; then the scaling lam = lam* + sqrt(h) x.
  - I took Taylor coefficients of F (to order 8), G0 (to order 6) and G1 (to order 4) at lam* = (-log X, -log X). All derivatives of g are rational in x = e^{-u}, evaluated at X and X^2 in Q(X).
  - Gaussian moments with covariance H'^{-1} come from the recursion E[x_i m] = sum_j Sigma_ij E[d_j m].
  - I truncated exp(P) at t^6 (t = sqrt h). The odd orders vanish exactly.
- **Result:**
  - det H' = 10 + 8X + 4X^2.
  - C = sqrt(2 pi/det H') X/(1-X) = 0.757822034664773125424744004927.
  - V1 = -1.352936859187058261243690409446, the same in the F(lam*) + pi^2/6 form and the Rogers-L form.
  - d1 = 5813/11616 + (127/726)X + (689/11616)X^2 = 0.613071876582990321446099000273.
  - d2 = 6309/85184 + (2575/42592)X + (3819/85184)X^2 = 0.120185553555315963120613427908.
  - d3 = 69199291/927653760 + ... = 0.119760482767600117217138712120.
  - All three are **identical in Q(X)** to RESULTS.md 1c and RESULTS2.md.
- **Numerical cross-check** (`direct_sum.py`, `extrapolate.py`):
  - Setup: direct sums at 55 digits, h = 1/40 to 1/800. The edge terms are below 1e-110 relative to the sum.
  - Fit with an unknown constant (interpolate R0 = log Phi - V1/h + (1/2) log h through 23 points):
    - c0 - log C = 7.5e-40
    - c1 - d1 = -5.5e-36
    - c2 - d2 = 1.9e-32
  - With C and d1 fixed, Neville extrapolation of (R0 - log C - d1 h)/h^2 gives d2 to 3e-34. The raw value at h = 1/800 is 0.120336.
  - This confirms kappa = -1/2, C, d1 and d2. It also confirms that the identification in Theorem A is right, not just the formal algebra.

## (4) Spot checks (`spot_checks.py`)

- **D(xi).** At X2 = -0.771844... - 1.115142...i:
  - D(X2) = -0.618752152471130478678317789928
  - D(X2^2) = 0.702284668715804061640556465237
  - D(xi) = 3.17729327860032597635382762495, inside the claimed enclosure.
  - Two routes agree: mpmath's Li2, and my own power series for Li2(1/z) combined with D(z) = -D(1/z).
  - This is high-precision floating point, not interval arithmetic. It is not needed for Theorem B.
- **P(3,5,2), (k,u) = (1,2).**
  - My transcription of Osburn-Storzer (5.4): variables (l1, p1, p2), A = 2[[1,0,0],[0,1,1],[0,1,2]], B = (1,1,2), s = 2. The denominators are (q)_{l1}^2, (q)_{p1} and (q)_{p2}^2, and the numerator is (q)_{l1+p2}. This gives sigma = -2 and kappa = -1/2.
  - Its exact q-expansion 1 - 2q + q^2 - q^4 + q^5 - q^6 + 3q^7 - q^8 - q^9 - 2q^10 + q^11 + 4q^12 matches RESULTS2.md.
  - My expansion gives:
    - V = -1.2401003399281135117
    - C = 0.5368809849151926588
    - d1 = 0.9569114192342391383
    - d2 = 0.2551118457326081262
  - These match the table.
  - Direct summation (45 to 50 digits, h = 1/40 to 1/320) with extrapolation gives d2 to 9e-22. The fit with an unknown constant gives c0 = 5e-24.
  - So d2(1,2) = 0.25511... != 0. This is not an interval certificate, but the margin is enormous.

## Summary of requested fixes (all minor)

1. Lemma P1: choose rho small enough that Hess F <= -2c'I on K, or use quadratic growth from uniqueness and nondegeneracy.
2. Section 2.4: require 0 <= chi <= 1.
3. Section 2.5: restrict the bound on \|P_h\| to \|x\| <= h^{-1/8}, and mention the E_R contribution to r_h.
4. Theorem B proof: phrase the logarithm step as a constant integer multiple of 2 pi i, by continuity.
5. Optional: note that d2 > 0 follows from the exact formula, since its coefficients are positive and X > 0, so no interval enclosure is needed once the exact formula is accepted.
