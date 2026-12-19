# Referee report: `scripts/nahm_family/n567/PROOF.md`, cases N = 5 and N = 6

The claims under review, with `A_g = [[8g, 4g-1],[4g-1, 2g]]`, `g = 1/N`, `F_N = f_00 - f_10 + f_11`, `Q = q^{1/2}`:

    (N=5)  (q)_oo F_5 = phi(-q^{1/5}) J_{6,14}/J_1 + q^{1/5} psi(q^{1/10}) S31(Q) + q^{1/5} (q^{1/10};q^{1/5})_oo (q^{2/5};q^{2/5})_oo S31(-Q),
           S31(x) = (x, x^6, x^7; x^7)_oo/(x^2;x^2)_oo;
    (N=6)  (q)_oo F_6 = phi(-q^{1/6})/((-Q;q)_oo (q^2,q^8;q^10)_oo) + 2 q^{1/6} psi(q^{1/3})/((-Q;q)_oo (q,q^{3/2};q^{5/2})_oo)
                      = (-Q;q)_oo [J_{7,15} - q J_{2,15} + 2 q^{2/3} J_{3,15}].

I checked the definitions of the symbols in PROOF.md. They are used consistently: `phi(-x) = (x;x)^2/(x^2;x^2)`,
`psi(x) = (x^2;x^2)/(x;x^2)` and `J_{a,m} = (q^a, q^{m-a}, q^m; q^m)`.

**Verdict.**
- **N = 5: proved.**
- **N = 6: proved.**

There is no gap in either case. Lemma 1 holds at `g = 1/6` (and at `g = 1/7`): the triple series converges absolutely.
On the key issue the author is right and the N = 3 referee is wrong (Section 0). I found two minor expository points and
one over-restrictive hypothesis, listed below. None of them affects the result.

I re-derived each step by hand and checked it with my own code. I did not run or import the author's scripts. The only
library use is a cross-check of my cusp orders against `cue_series.generalized_eta`, at the end of step 5. Run the
scripts from the repository root with `.venv/bin/python`. The logs are `ref*.log`.

| script | what it checks | time |
|---|---|---|
| `rlib.py` | my exact truncated power-series helpers (python-flint `fmpz_poly`) | |
| `ref1_convergence.py` | **key issue:** the quadratic form of Lemma 1 on the summation cone, exact (sympy) and numerical. Also partial sums of the absolute triple series at `g = 1/6, 1/7`, and the triple series against `(q)_oo f_b` at `q = 0.3` | 4 s |
| `ref2_identities.py [QMAX]` | both identities straight from the double sums, exactly, through `q^1000`. Includes negative controls and a brute-force cross-check of the double-sum code | 7 s |
| `ref3_lemma1_steps.py [QMAX]` | Lemma 1_N for all three `b`, with `c_L, c_r` computed from the formulas. Also every intermediate form of the Proposition and of Sections 3 and 4, and the unary thetas. Exact in `y = q^{1/(16N)}` through `q^60` | 2 s |
| `ref4_finite.py [NMAX]` | (B1)-(B3), (B1')-(B3'), the `q -> 1/q` derivations themselves, the parity facts, Rogers-Szego (`H_n(-Q)`, `V_L`, `W_l`) and the general `N <-> 8-N` duality. Exact Laurent polynomials, `n <= 30` | 7 s |
| `ref5_slater.py [XMAX]` | Slater (31), (61), (79)=(98), (94): sum against Sills' printed product, against Slater's printed product and against PROOF.md's forms. Also the substitutions `x -> +-Q`, through `x^600` | <1 s |
| `ref6_theta6.py` | **independent proof of the N = 6 theta identity**. Covers the eta-quotient form, Robins' criterion, my own enumeration of the cusps of `Gamma_1(180)`, the order formula with numerical spot-checks, the valence bound, and a series check past the bound | 90 s |
| `ref6b_extra.py` | numerical order checks at the cusps `a/180` that are not infinity; my per-cusp orders against the library's | 2 min |
| `ref6c_invariance.py` | direct numerical check that the four weight-0 quotients are invariant under elements of `Gamma_1(180)`, with controls | 4 s |
| `ref7_n5_modularity.py` | side remark: the three N = 5 terms are weight-1/2 theta quotients with a common leftover power | 1 s |
| `src/` | page images: Sills A.31, A.61, A.79, A.94; Slater 1952 pp. 155 (31), 158 (61), 162 (94), (98); MSZ pp. 22-23 ((2.20.2) = S79, (2.20.5) = S94) | |

---

## 0. Key issue: does Lemma 1 hold at g = 1/6? **Yes. The author is right and the N = 3 referee is wrong.**

The triple series is

    sum_{n1 in Z} sum_{j >= 0} sum_{k >= 0} (-1)^j q^{E(n1,j,k)} / ((q)_j (q)_k),
    E = C(j+1,2) + j n1 + 4g n1^2 + (4g-1) n1 k + g k^2 + b1 n1 + b2 k.

The quadratic part is `v^T M v / 2`, with `v = (n1, j, k)` and `M = [[8g,1,4g-1],[1,1,0],[4g-1,0,2g]]`. The leading minors
are `8g`, `8g-1` and `6g-1`, so `M` is positive definite on **R^3** iff `g > 1/6`. That much of the N = 3 referee's
statement is true. But the series does not run over `Z^3`: `j` and `k` run over `Z_{>=0}`. Absolute convergence
needs only a bound `v^T M v >= c|v|^2` on the closed cone `C = R x R_{>=0}^2`. Since `1/|(q)_j| <= 1/(|q|;|q|)_oo`,
such a bound dominates the series by a convergent Gaussian sum. I proved this exactly (`ref1`):

- Completing the square in `n1` gives `v^T M v = 8g (n1 - n1*)^2 + a(j^2 + k^2) + b jk`, with
  `n1* = -(j + (4g-1)k)/(8g)`, `a = (8g-1)/(8g)` and `b = (1-4g)/(4g)`. This is twice the author's binary form, which
  is written for `E`, so it agrees with PROOF.md.
- On the quadrant `j, k >= 0`, the form `a(j^2+k^2) + b jk` is positive away from 0 iff `a > 0` and `b > -2a`. Here
  `a > 0` iff `g > 1/8`, and `b + 2a = 1 > 0` for all `g > 0`. On the axis `j = k = 0` the form is `8g n1^2 > 0`. So
  `v^T M v > 0` on `C \ {0}` for **every `g > 1/8`**. Compactness of `S^2 ∩ C` then gives `c > 0`.
  - At `g = 1/6` the minimum of `v^T M v` on `S^2 ∩ C` is 0.1529, at `g = 1/7` it is 0.0689 and at `g = 1/5` it is
    0.2560. In each case it is the least eigenvalue of `[[8g,1],[1,1]]`, attained on the face `k = 0`.
  - At `g = 1/6` the kernel of `M` is spanned by `(1,-1,1)`. Along it `E` is linear (`-t/2` for `b = 0`), which is the
    degeneracy the N = 3 referee had in mind. But `(1,-1,1)` and `-(1,-1,1)` both have a negative `j` or `k`, so this
    ray never enters the summation range.
  - At `g = 1/7` the negative eigendirection of `M` also lies outside `C`.
- **Numerical confirmation** (`ref1`). At `g = 1/6` and `q = 0.6`, the partial sums of the *absolute* series over
  boxes `R = 10, 20, 30, 40` are `173.0288, 173.0487, 173.0487, 173.0487`. They stabilize, and the same holds at
  `g = 1/7`. The signed triple series reproduces `(q)_oo f_b` at `q = 0.3` to about 1e-15, for all three `b` and for
  both `N = 6` and `N = 7`.

So the interchange of summations, summing `n1` over all of `Z`, and the regrouping by `(mu, L, r)` are all justified
by absolute convergence for `N = 5` and also for `N = 6`. No alternative justification is needed: neither conditional
convergence, nor another order of summation, nor analytic continuation.

Consequences:
- **The N = 3 referee's "minor error" for Remark 8.3 of `../proof/PROOF.md` is itself wrong.** That remark says
  Lemma 1 holds for every `g > 1/8`, and this is correct. The referee's supporting argument is also wrong: the
  `r`-coefficient `(6g-1)/(4g)` of the `(L,r)` form being `<= 0` does not matter, because `|r| <= L` on `Lambda`.
  *Recommendation:* withdraw that item of `../proof/referee/REPORT.md`.
- PROOF.md restricts the claim to "`1/8 < g < 1/4`". That is correct, but the proof needs only `g > 1/8`. For
  `g >= 1/4` the cross coefficient is `<= 0`, yet `b + 2a = 1` still holds. *Cosmetic.*
- **Expository point (minor).** The Proposition splits sums over `Lambda`, shifts them and reflects one of them, so
  each sum must converge absolutely on its own. For `N = 6, 7` the `(L,r)` form `L^2/2 + (6-N)r^2/4` is not positive
  definite on `R^2`, but it is on `Lambda`, since `|r| <= L` gives at least `L^2/4` for `N <= 7`. `T_m` is bounded,
  so each sum converges absolutely. PROOF.md does not say this; it refers to [P3], where the form is definite. *Fix:*
  add one sentence.

## 1. Both identities recomputed: **correct**

`ref2_identities.py` computes `f_00 - f_10 + f_11` from the double sums in `x = q^{1/(2N)}`. The exponent is
`8n1^2 + 2(4-N)n1 n2 + 2n2^2 + 2N b.n`. The script then multiplies by `(q)_oo` and builds each right side from its
factors (triple products as bilateral sums, `phi` and `psi` as theta sums, `S31(+-Q)` factor by factor). The results:

- N = 5 holds exactly through `q^1000`.
- N = 6, first line, holds exactly through `q^1000`.
- N = 6, first line = second line (the family agent's form), holds exactly through `q^1000`.
- Negative controls (a doubled `phi` term, a flipped sign, the coefficient 2 changed to 1) all fail, as they should.
- A brute-force pure-Python evaluation of the double sums agrees with the fast code through `q^12`.

## 2. Lemma 1_N and the shift/reflection (Proposition): **correct**

I checked the algebra by hand and then checked each intermediate form exactly (`ref3`, through `q^60`, `N = 5` and `6`).

- **Lemma 1_N.**
  - **Diagonalization.** With `mu = 8n1 + Nj + (4-N)k` I get `4g n1^2 + n1((4g-1)k + j) = mu^2/(16N) - (Nj+(4-N)k)^2/(16N)`.
    The remaining form is `j^2/2 + gk^2 - (Nj+(4-N)k)^2/(16N) = L^2/2 + (6-N)r^2/4`, and `Nj + (4-N)k = 4L + (2N-4)r`.
  - **Linear part and constants.** The linear part gives `c_L = 1/2 - b1/2 + b2` and `c_r = 1/2 - b2 - (N-2)b1/4`.
    Completing the square gives `q^{-N b1^2/16}` and the index shift `+N b1`.
  - **Table.** All three rows of the table are right: `c_r(1,0) = (4-N)/4` and `c_r(1,1) = -N/4`.
  - **Check.** Lemma 1 holds exactly for all three `b` and both `N`, with `c_L, c_r` computed from the formulas.
- **Step 1.**
  - Combining the `b = (1,0)` and `(1,1)` sums gives `K q^{(4-N)r/4 - N/16}(q^{L-r} - 1)T_{c+N}`.
  - Then `(1-q^{L-r})/(q)_{L-r} = 1/(q)_{L-r-1}`. It is valid at `L = r` with the convention `1/(q)_{-1} = 0`.
  - Both forms are checked exactly.
- **Step 2 (shift).**
  - `L -> L+1/2`, `r -> r-1/2` maps `{L - r >= 1, L + r >= 0}` onto `Lambda` and fixes `L + r`.
  - I verified symbolically in `N` that the exponent becomes `L^2/2 + (6-N)r^2/4 + (L-r)/2`: the constant is
    `1/8 + (6-N)/16 - (4-N)/8 - N/16 = 0`. The index `c + N` becomes `c + 4`.
  - Checked exactly.
- **Step 3 (reflection).**
  - `K_N(L,-r) = (-1)^{2r} K_N(L,r)`, and `-(4L - (2N-4)r + 4) = c + 4 - 8L - 8`, so the reflected index is `c+4-8L` (mod 8).
  - On `Lambda_0` this gives `T_c - T_{c+4}`. On `Lambda_1` it gives `T_c - (-1)T_c = 2T_c`.
  - Checked exactly, including the coefficient 2.
- **N = 5, integer part.**
  - **Odd `r`.** `c = 4L + 6r` is `2` or `6` mod 8, and `T_2 = T_6`, so these terms vanish.
  - **`r = 2s`.** `c = 4L + 4s` (mod 8), so the bracket is `(-1)^{L+s}(T_0-T_4)`. The total sign is `(-1)^s` and the
    exponent is `C(L+1,2) + s^2 + s`.
  - Checked exactly, both before and after (B1').
- **N = 5, half part.**
  - **Variables.** `L = l + 1/2` and `r = rho + 1/2` give the exponent `l^2/2 + l + (rho^2+3rho)/4 + 11/16`.
  - **Class.** The index is `4(l + floor(rho/2)) + 6tau + 5` (mod 8), with `rho = 2 sigma + tau`. That is `T_3` when
    `l + floor(rho/2)` is even and `T_1` when it is odd, as PROOF.md says.
  - **Sum.** With (B2') and (B3') the prefactor is `q^{11/16} Q^{-1} = q^{3/16}`. The factor 2 cancels the 1/2 from the
    class split, and the sign `(-1)^l` cancels against `(-1)^n` in (B2').
  - Each stage is checked exactly.
- **N = 6.**
  - **Integer part.** `c = 4L + 8r = 4L` (mod 8), so `T_c - T_{c+4} = (-1)^L(T_0-T_4)` for every `r`, and
    `V_L = sum (-1)^r Q^r [2L;L+r]`.
  - **Half part.** On `Lambda_1` the index is `2` or `6` mod 8, so it is always `T_2`. Checked: the classes are {2, 6}.
  - Both reductions to single sums are checked exactly.
- **Unary thetas.**
  - `T_0 - T_4 = phi(-q^{1/N})`.
  - For N = 5: `T_1+T_3 = q^{1/80} psi(q^{1/10})` and `T_1-T_3 = q^{1/80}(q^{1/10};q^{1/5})(q^{2/5};q^{2/5})`, so
    `q^{3/16}q^{1/80} = q^{1/5}`.
  - For N = 6: `T_2 = q^{1/24} psi(q^{1/3})`, so `2q^{1/8}T_2 = 2q^{1/6}psi(q^{1/3})`.
  - All exact.

## 3. Finite identities: **correct** (one expository point)

`ref4_finite.py`, exact Laurent polynomials in `q^{1/4}`, `n <= 30`.

- **N = 5.**
  - **Statements.** (B1'), (B2') and (B3') hold as stated. As a control, (B1)-(B3) of [P3] were recomputed too.
  - **Derivations.** I redid the derivations by hand and checked them as polynomial identities.
    - (B1) at `q -> 1/q` gives `[2n;n+2s] -> q^{-n^2+4s^2}[..]` and `(-q^{-1};q^{-1})_n = q^{-C(n+1,2)}(-q)_n`.
      This yields `sum (-1)^s q^{s^2-s}[2n;n+2s] = q^{C(n,2)}(-q)_n`, and `s -> -s` gives (B1').
    - (B2) at `Q -> 1/Q`, multiplied by `Q^{2n^2+2n}`, gives `sum (-1)^{rho+1}Q^{rho(rho-1)/2}[..] = (-1)^{n+1}Q^{n^2}(Q;Q^2)_{n+1}`.
      Then `rho -> -1-rho` and multiplying by `-Q^{-1}` give (B2').
    - (B3') is (B2') at `Q -> -Q`. This uses `rho(rho+3)/2 = floor(rho/2)` (mod 2), checked for `|rho| < 400`, and
      `(-1)^{n+n^2-1} = -1`.
  - **Legitimacy.** Both sides are Laurent polynomials, so `q -> 1/q` and `Q -> -Q` are legitimate. (B1)-(B3) were
    proved in [P3], which was refereed.
- **N = 6 (Rogers-Szego).** The generating function `sum H_n(x)z^n/(q)_n = 1/((z;q)(xz;q))` is classical. At
  `x = -Q` it is `1/(z;-Q)_oo`, so `H_n(-Q) = (q;q)_n/(-Q;-Q)_n`. Checked for `n <= 61`, together with:
  - `H_{2L}(-Q) = (Q;q)_L(-q;q)_L`;
  - `H_{2L+1}(-Q) = (Q;q)_{L+1}(-q;q)_L`;
  - `V_L = (-1)^L Q^{-L} H_{2L}(-Q)`.
- **Expository point (minor).** For the half part, PROOF.md says only "in the same way". The identity it needs is
  `W_l := sum_rho (-1)^{rho+1} Q^rho [2l+1; l-rho] = (-1)^l Q^{-l-1} H_{2l+1}(-Q)`. It follows from
  `H_n(x) = x^n H_n(1/x)`, and the exponent then collapses to `q^{1/8} q^{C(l+1,2)}`. I checked it exactly (`l <= 30`),
  and the resulting half-part sum is checked in `ref3`. *Fix:* state `W_l` and the reciprocity step.

## 4. Cited identities: **correct** (all four checked against Sills' printed list and three of them against Slater 1952)

Sills' annotated list is a scanned PDF; I used the repository copy `papers/nahm/from_dropbox/` (identical in title to
the Dropbox one, which I did not touch). Page images are in `src/`.

| PROOF.md | Sills (page) | Slater 1952 | check (`ref5`, through `x^600`) |
|---|---|---|---|
| Rogers mod 14, Slater (61): `sum q^{n^2}/((q)_n(q;q^2)_n) = J_{6,14}/J_1` | A.61 (p. 108), Rogers 1894 | p. 158, (61), C(1) | sum = Sills product. PROOF's form `sum q^{L^2}(-q)_L/(q)_{2L}` is the same sum |
| Rogers-Selberg, Slater (31): `sum q^{2n(n+1)}(q;q^2)_{n+1}/(q^2;q^2)_{2n+1} = (q,q^6,q^7;q^7)/(q^2;q^2)` | A.31 (p. 104), "Third Rogers-Selberg", Rogers 1917 | p. 155, (31), G(2) | Sills writes the sum as `q^{2n(n+1)}/((q^2;q^2)_n(-q;q)_{2n+1})`, which is the same sum. Product agrees |
| Rogers mod 20, Slater (79): `R_a(x) = sum x^{n^2}/(x;x)_{2n} = 1/((x;x^2)(x^4,x^16;x^20))` | A.79 (p. 110), Rogers 1894 ("same as (98)") | p. 160 missing from the scan; (98) on p. 162 | sum = Sills product `(x^8,x^12,x^20;x^20)(-x;x^2)/(x^2;x^2)` = Slater (98) product = PROOF's product |
| Rogers mod 20, Slater (94): `R_c(x) = sum x^{n^2+n}/(x;x)_{2n+1} = 1/((x;x^2)(x^2,-x^3;-x^5))` | A.94 (p. 112), Rogers 1894 | p. 162, (94), A(2) | sum = Sills/Slater product `(x^3,x^7,x^10;x^10)(x^4,x^16;x^20)/(x)` = PROOF's unusual base-`(-x^5)` product |

- **MSZ.** MSZ (2.20.2) is S79 and (2.20.5) is S94, as cited (page images in `src/`).
- **Substitutions.** Each one below is checked as a series in `q^{1/2}`.
  - `x = +-Q` in (31): `x^{2l(l+1)} = q^{l^2+l}`, `(x;x^2)_{l+1} = (+-Q;q)_{l+1}` and `(x^2;x^2)_{2l+1} = (q)_{2l+1}`.
    The N = 5 half-part sums are therefore exactly `S31(+-Q)`.
  - `x = -Q` in (79) and (94): `(-Q;-Q)_{2n} = (q)_n(-Q;q)_n`, `(-Q;-Q)_{2n+1} = (q)_n(-Q;q)_{n+1}`,
    `x^{n^2} = (-1)^n q^{n^2/2}` and `x^{n^2+n} = q^{C(n+1,2)}`.
  - The products become `x^4 = q^2`, `x^16 = q^8` and `x^20 = q^10`, and `(x^2, -x^3; -x^5) = (q, q^{3/2}; q^{5/2})`.

## 5. N = 6 theta identity on Gamma_1(180): **correct (re-proved independently, bound 624 confirmed)**

`ref6_theta6.py`, in `t = q^{1/6}`. The terms are `T1 + ... + T5 = 0`, where `T1, T2` are the two terms of the first
line and `T3, T4, T5` are minus the three terms of the second line.

1. **Normalization.**
   - Each term is `c t^e prod_k (1-t^k)^{E(k mod 180)}` with `E` even. For example,
     `(-t^3;t^6) = (t^6;t^12)/(t^3;t^6)`, `phi(-t) = (t;t)^2/(t^2;t^2)` and `psi(t^2) = (t^4;t^4)/(t^2;t^4)`.
   - So each term is `c t^kappa prod_g eta_{180,g}^{r_g}`, with `r_0 = E(0)/2` and `r_90 = E(90)/2`.
   - All five terms have weight 1/2 and the **same** `kappa = 3/40`. So `t^{-3/40}` times the identity, that is
     `q^{-1/80}(q)_oo F_6`, is a linear relation among weight-1/2 generalized eta quotients.
2. **Modularity.**
   - After dividing by `G_1`, every `G_i/G_1` has weight 0 and satisfies Robins' criterion on `Gamma_1(180)`:
     `sum delta P2(g/delta) r = 0, 2, 0, 12, 8` and `sum (N/delta) P2(0) r = 0, -24, -24, -24, -24`, all `= 0 (mod 2)`.
   - Independently of Robins, `ref6c` evaluates the four quotients with mpmath and finds
     `|R_i(gamma tau)/R_i(tau) - 1| < 2e-25` for three elements of `Gamma_1(180)`. The controls give values of order 1
     for an element of `Gamma_0(180)` with `d = 7 (mod 180)`, and for a generic element of `SL_2(Z)`.
3. **Cusps.**
   - I enumerated the cusps of `Gamma_1(180)` myself, as classes of `+-(a + jc, c) mod 180`. There are **320** of them,
     which matches `(1/2) sum_{d|N} phi(d)phi(N/d)`. Their widths `N/gcd(c,N)` sum to **10368** `= [PSL_2(Z) : +-Gamma_1(180)]`.
   - Only `1/180` is the cusp at infinity. The other 23 cusps `a/180` with `a != +-1` are counted separately; dropping
     them was the pitfall in the N = 3 referee's first draft.
4. **Orders.**
   - I used `ord_{a/c} eta_{delta,g} = gcd(c,delta)^2/(2delta) P2(a g/gcd(c,delta))` and multiplied by the width.
   - I checked this formula **numerically**: from the decay of `|R_i(gamma(iy))|` as `y` grows, at 12 cusps of widths
     180 down to 2, and at the cusps `7/180` and `49/180` (`ref6`, `ref6b`). Every estimate agrees with the formula to
     about 1e-6.
   - As a cross-check, the library's `order_at_cusp` agrees with my orders at all 320 cusps for all four quotients.
5. **Valence bound.**
   - `B = -sum_{s != oo} width(s) min_i ord_s(G_i/G_1) = 624`, the same as the author's value.
   - The sum is a weight-0 modular function on `Gamma_1(180)` that is holomorphic on `H`. If it were nonzero, its order
     at infinity (in `t`, width 1) would be at most 624.
   - My series of `T1 + ... + T5` vanishes through `t^625`, so the identity holds. Changing the coefficient 2 in `T5`
     gives a nonzero series from `t^4` on. The identity also holds through `q^1000 = t^6000` (`ref2`).

## 6. Duality `q -> 1/q`, N <-> 8-N: **correct; not used in the proofs**

Put `A_N(L) = sum_r (-1)^r q^{(6-N)r^2/4 + r/2}[2L;L+r]` (the integer part) and
`B_N(l) = sum_rho (-1)^{rho+1} q^{((6-N)rho^2+(8-N)rho)/4}[2l+1;l-rho]` (the half part). By hand:

- `A_N(L)(1/q) = q^{-L^2} A_{8-N}(L)`, using `r -> -r`.
- `B_N(l)(1/q) = -q^{1/2-l^2-l} B_{8-N}(l)`, using `rho -> -1-rho`.

Both are checked exactly for `N = 1, ..., 7` and `L <= 12` (`ref4`). In the N = 5 proof the duality is not invoked
abstractly. The specific images (B1')-(B3') are derived and checked directly (Section 3), and the N = 6 proof does not
use the duality at all. The remark that the N = 2 sums are "finite Jacobi-triple-product sums" is loose wording, but
the `A_2(L)` I computed do factor into cyclotomic products. It plays no role.

## 7. Side remark (N = 5 modularity): **correct**

`ref7` checks PROOF.md's remark that `F_5` is, after eta-normalization, a sum of three weight-0 theta quotients. In
`x = q^{1/10}`, the three terms of `(q)_oo F_5` are theta quotients of level 140 and weight 1/2 with a common
`kappa = 5/84`. For example, `S31(-Q)(q;q) = prod_{k = 0,30,40 (70)}(1-x^k) prod_{k = 5,35,65 (70)}(1+x^k)`. The
identity itself does not need this.

## Summary

| step | verdict |
|---|---|
| 0. Lemma 1 convergence (key issue) | **correct for N = 5 and N = 6** (and N = 7). The bound holds on the summation cone for every `g > 1/8`, so the N = 3 referee's objection is wrong. Cosmetic: "1/8 < g < 1/4" can be "g > 1/8" |
| 1. Identities recomputed (through `q^1000`) | correct |
| 2. Lemma 1_N table; shift and reflection; parity and class rules; unary thetas | correct. Minor expository point: say why each separate `Lambda`-sum converges absolutely for N = 6, 7 (`|r| <= L`) |
| 3. Finite identities (B1')-(B3'), Rogers-Szego | correct. Minor expository point: state the half-part evaluation `W_l` explicitly |
| 4. Slater (61), (31), (79), (94) and the substitutions `+-Q`, `-Q` | correct (Sills A.31/61/79/94; Slater pp. 155, 158, 162; MSZ 2.20.2, 2.20.5) |
| 5. Theta identity on `Gamma_1(180)` | correct. Re-proved independently: 320 cusps, bound 624, vanishing through `t^625` |
| 6. Duality N <-> 8-N | correct; not used |

**Verdict: N = 5 is proved. N = 6 is proved.**

The N = 7 reduction was not in scope. Its Lemma 1 and Proposition steps are also justified, by the same cone argument
at `g = 1/7`.
