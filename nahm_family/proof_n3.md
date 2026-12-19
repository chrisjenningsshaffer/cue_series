# Proof of the two modular combinations of Nahm sums for A = (1/3)[[8,1],[1,2]]

## 0. Statement and status

Throughout, `q = e^{2 pi i tau}` with `Im tau > 0` and `q^alpha = e^{2 pi i alpha tau}`. For `b in (1/3)Z^2` let

    f_b(q) = f_{A,b}(q) = sum_{n1,n2 >= 0} q^{Q(n1,n2) + b1 n1 + b2 n2} / ((q;q)_{n1} (q;q)_{n2}),
    Q(n1,n2) = n^T A n / 2 = (4 n1^2 + n1 n2 + n2^2)/3.

Write `J_{a,m} = (q^a, q^{m-a}, q^m; q^m)_oo = j(q^a; q^m)` and `J_m = (q^m;q^m)_oo`.

**Theorem.**

    (1)  F := f_{(0,0)} - f_{(1,0)} + f_{(1,1)} = [ J_{10,21} - q J_{4,21} + 2 q^{4/3} J_{3,21} ] / J_1,
    (2)  G := f_{(-1/3,1/3)} + f_{(1/3,-1/3)} - f_{(2/3,1/3)} = [ 2 J_{9,21} + q^{2/3} J_{5,21} + q^{5/3} J_{2,21} ] / J_1.

With `chi_a = q^{(21-2a)^2/168 - 1/24} J_{a,21}/J_1`, (1) is `q^{-1/28} F = chi_10 - chi_4 + 2 chi_3` and (2) is
`q^{1/84}(f_{(2/3,1/3)} - f_{(-1/3,1/3)} - f_{(1/3,-1/3)}) = -(chi_2 + chi_5 + 2 chi_9)`. These are the
normalizations of RESULTS.md. Both forms were re-verified independently with exact integer arithmetic through `q^300`
(`verify12.py`).

**Status.** The proof below is complete. It uses the following inputs, which are cited, not re-derived:

- Jacobi's triple product, Euler's two `q`-exponential identities and the `q`-Pascal rule.
- Bailey inversion (the inverse of the Bailey matrix).
- Two classical terminating summations from Gasper-Rahman, *Basic Hypergeometric Series* (2nd ed.), Appendix II:
  - (II.10), Andrews' `q`-analogue of Bailey's 2F1(1/2) sum;
  - (II.11), Andrews' `q`-analogue of Gauss's second theorem.
- Four of Slater's identities, (81), (82), (118) and (119) of L. J. Slater, *Further identities of the
  Rogers-Ramanujan type*, Proc. LMS (2) 54 (1952).
- The valence formula on `Gamma_1(N)`. It is applied to two explicit theta-function identities by the repository's
  prover `cue_series.mock.prove_theta_identity` (Robins' criterion plus valence formula, see MOCK_THETA.md). Both run
  on `Gamma_1(252)`, with Sturm-type bound 1008 in `t = q^{1/6}`.

Every intermediate identity is also checked numerically (Section 9).

**Idea.** Expand `1/(q;q)_{n1}` by Euler's formula and sum `n1` over all of `Z` (Lemma 1). The quadratic form then
becomes *diagonal*, `mu^2/48 + L^2/2 + 3 r^2/4`, in new variables `(mu, L, r)`. Here `mu` runs over a residue class
mod 8 that depends on `(L, r)`, and `(L, r)` enter only through the Bailey kernel `1/((q)_{L-r} (q)_{L+r})`. For the
two combinations, a shift in `(L, r)` followed by the reflection `r -> -r` collapses everything. Each identity becomes
a sum of three products: a unary theta in `mu` times a single Slater-type sum. These single sums come from Bailey
pairs (Lemma 2) and are evaluated by Slater's identities. A final theta-function identity is proved by the valence
formula.

## 1. Notation

- `(a;q)_n`, `(a;q)_oo` as usual, `(q)_n = (q;q)_n`. We set `1/(q)_n = 0` for `n < 0`. This convention is used
  throughout, and it is consistent with `1/(q)_{n-1} = (1 - q^n)/(q)_n` also at `n = 0`.
- `[N; K] = (q)_N / ((q)_K (q)_{N-K})` is the Gaussian polynomial in base `q` (0 unless `0 <= K <= N`). It satisfies
  `[N;K] = [N;N-K]`, and the `q`-Pascal rules `[N+1;K] = [N;K-1] + q^K [N;K] = q^{N+1-K}[N;K-1] + [N;K]`.
- `Q := q^{1/2}`. Gaussian polynomials and Pochhammer symbols written without a base are in base `q = Q^2`.
- For `m in Z`: `T_m := sum_{mu in Z, mu = m (mod 8)} q^{mu^2/48}`. Then `T_{m+8} = T_m` and `T_{-m} = T_m`.
- `Lambda := {(L, r) in ((1/2)Z)^2 : L - r in Z_{>=0}, L + r in Z_{>=0}}`. It splits into
  `Lambda_0 = Lambda cap Z^2` and `Lambda_1 = Lambda cap (Z + 1/2)^2`. On `Lambda`, put

      K(L, r) := (-1)^{L+r} q^{L^2/2 + 3 r^2/4} / ((q)_{L-r} (q)_{L+r}).

  Note `K(L,-r) = (-1)^{2r} K(L,r)`, since `(-1)^{L-r} = (-1)^{L+r} (-1)^{2r}`.

## 2. Lemma 1 (theta expansion)

**Lemma 1.** Let `b = (b1, b2)` with `3 b1 in Z`, and put `c_L = 1/2 - b1/2 + b2` and `c_r = 1/2 - b1/4 - b2`. Then

    (q)_oo f_b(q) = q^{-3 b1^2/16} sum_{(L,r) in Lambda} K(L,r) q^{c_L L + c_r r} T_{4L + 2r + 3 b1},

and the right side converges absolutely.

*Proof.*

1. **Expand `1/(q)_{n1}`.** For every `n in Z`,

       (q^{n+1}; q)_oo = sum_{j >= 0} (-1)^j q^{C(j+1,2) + j n} / (q)_j        (Euler),

   and `(q^{n+1};q)_oo/(q)_oo` equals `1/(q)_n` for `n >= 0` and `0` for `n < 0`. Hence, with `n = n1` and `k = n2`,

       (q)_oo f_b = sum_{n in Z} sum_{j,k >= 0} (-1)^j q^{E(n,j,k)} / ((q)_j (q)_k),
       E = C(j+1,2) + j n + (4 n^2 + n k + k^2)/3 + b1 n + b2 k.

2. **Absolute convergence.** The quadratic part of `E` is `v^T M v / 2`, with `v = (n,j,k)` and
   `M = [[8/3, 1, 1/3], [1, 1, 0], [1/3, 0, 2/3]]`. The leading minors of `M` are `8/3, 5/3, 1`, so `M` is positive
   definite. Since `1/|(q)_j| <= 1/(|q|;|q|)_oo`, the triple series converges absolutely, and the interchange of
   summations is justified.

3. **Complete the square in `n`.** Put `mu = 8n + 3j + k`. Then `(n, j, k) -> (mu, j, k)` is a bijection onto
   `{mu = 3j + k (mod 8)}`, and
   - `(4/3) n^2 + n(j + k/3) = mu^2/48 - (3j+k)^2/48`;
   - `b1 n = b1 mu/8 - b1(3j+k)/8`;
   - `mu^2/48 + b1 mu/8 = (mu + 3 b1)^2/48 - 3 b1^2/16`.

4. **Change to `(L, r)`.** With `L = (j+k)/2` and `r = (j-k)/2`, so that `(L,r) in Lambda` and `3j + k = 4L + 2r`,
   - `j^2/2 + k^2/3 - (3j+k)^2/48 = (15 j^2 - 6 j k + 15 k^2)/48 = L^2/2 + 3 r^2/4`;
   - `j/2 + b2 k - b1(3j+k)/8 = c_L L + c_r r`;
   - `(-1)^j = (-1)^{L+r}`.

5. **Sum over `mu`.** Summing `mu` over its residue class gives `q^{-3 b1^2/16} T_{4L+2r+3b1}`. []

The six instances that we need are below. Each line gives the term `(q)_oo f_b = sum_Lambda K * (term)`.

| b | `c_L` | `c_r` | term |
|---|---|---|---|
| (0,0) | 1/2 | 1/2 | `q^{(L+r)/2} T_{4L+2r}` |
| (1,0) | 0 | 1/4 | `q^{r/4 - 3/16} T_{4L+2r+3}` |
| (1,1) | 1 | -3/4 | `q^{L - 3r/4 - 3/16} T_{4L+2r+3}` |
| (-1/3,1/3) | 1 | 1/4 | `q^{L + r/4 - 1/48} T_{4L+2r-1}` |
| (1/3,-1/3) | 0 | 3/4 | `q^{3r/4 - 1/48} T_{4L+2r+1}` |
| (2/3,1/3) | 1/2 | 0 | `q^{L/2 - 1/12} T_{4L+2r+2}` |

## 3. Lemma 2 (six finite identities, i.e. Bailey pairs)

**Lemma 2.** For all integers `n >= 0`:

| | identity |
|---|---|
| (B1) | `sum_s (-1)^s q^{3s^2+s} [2n; n+2s] = (-q;q)_n` |
| (B2) | `sum_rho (-1)^{rho+1} Q^{rho(3 rho+5)/2} [2n+1; n-rho] = Q^{-1} (Q;Q^2)_{n+1}` |
| (B3) | `sum_rho (-1)^{rho+1+floor(rho/2)} Q^{rho(3 rho+5)/2} [2n+1; n-rho] = -Q^{-1} (-Q;Q^2)_{n+1}` |
| (B4) | `sum_r (-1)^r Q^{r(3r-1)/2} [2n; n+r] = (Q;Q^2)_n` |
| (B5) | `sum_r (-1)^{r+ceil(r/2)} Q^{r(3r-1)/2} [2n; n+r] = (-Q;Q^2)_n` |
| (B6) | `sum_s (-1)^s q^{3s^2+s} [2n+1; n-2s] = (-q;q)_n` |

All sums run over `Z`. Recall `Q = q^{1/2}` and `[ ; ]` is in base `q`.

These are, up to normalization, Slater's Bailey pairs behind her identities (59)-(61) and (117)-(119). In the labels
of McLaughlin-Sills-Zimmer, *Rogers-Ramanujan-Slater type identities*, EJC DS15, Table 5, they are pairs C1, C3, A3
and A4. A self-contained proof follows.

*Bailey inversion.* Let `a in {1, q}`. For given `beta`, define

    alpha_n = (1 - a q^{2n}) sum_{j=0}^n (aq;q)_{n+j-1} (-1)^{n-j} q^{C(n-j,2)} beta_j / (q)_{n-j}    (n >= 1),
    alpha_0 = beta_0.

Then `beta_n = sum_{r=0}^n alpha_r / ((q)_{n-r} (aq)_{n+r})` for all `n` (Bailey's inversion: the matrix
`(1/((q)_{n-r}(aq)_{n+r}))` is lower triangular with this inverse; see e.g. Andrews, *Multiple series
Rogers-Ramanujan type identities*, Pacific J. Math. 114 (1984)). Write
`(q)_{n+j-1} = (q)_{n-1} (q^n)_j` and `1/(q)_{n-j} = (q^{-n})_j (-1)^j q^{nj - C(j,2)}/(q)_n`. Then, for `a = 1`,

    alpha_n = (1+q^n) (-1)^n q^{C(n,2)} sum_j (q^{-n}, q^n; q)_j q^j beta_j,

and for `a = q`,

    alpha_n = (1 - q^{2n+1}) ((q^2;q)_{n-1}/(q)_n) (-1)^n q^{C(n,2)} sum_j (q^{-n}, q^{n+1}; q)_j q^j beta_j.

*Reversal `q -> 1/q`.* For a terminating sum, use `(x;q^{-1})_j = (-x)^j q^{-C(j,2)} (1/x;q)_j`. Termwise this gives,
as identities of rational functions of `q`,

    sum_j (q^{-n},q^{n};q)_j q^j / ((q)_j (q;q^2)_j)        = [ sum_j (q^{-n},q^n;q)_j q^{C(j+1,2)} / ((q)_j (q;q^2)_j) ]_{q -> 1/q},
    sum_j (q^{-n},q^{n+1};q)_j q^j / ((q,-q,-q^{3/2};q)_j)  = [ 2phi2(q^{-n}, q^{n+1}; -q, -q^{3/2}; q, q^{3/2}) ]_{q -> 1/q}.

**Proof of (B1).**

1. Take `a = 1` and `beta_j = 1/((q)_j (q;q^2)_j) = (-q;q)_j/(q)_{2j}`, and write `(q;q^2)_j = (q^{1/2}, -q^{1/2}; q)_j`.
2. The inner sum is the first reversed sum above. The sum inside the brackets is Andrews' `q`-Gauss second theorem
   (II.11), `2phi2(a, b; (abq)^{1/2}, -(abq)^{1/2}; q, -q) = (aq, bq; q^2)_oo/(q, abq; q^2)_oo`, at
   `a = q^{-n}, b = q^n`. It equals `0` for odd `n`, because of the factor `(q^{1-n};q^2)_oo`. For `n = 2m` it equals
   `(q^{1-2m};q^2)_m/(q;q^2)_m = (-1)^m q^{-m^2}`.
3. Reversing gives `(-1)^m q^{m^2}`. So `alpha_{2m+1} = 0` and `alpha_{2m} = (-1)^m q^{3m^2}(q^m + q^{-m})` for
   `m >= 1`, with `alpha_0 = 1`.
4. Inserting this in `beta_n = sum alpha_r/((q)_{n-r}(q)_{n+r})`, writing it bilaterally in `s` (`r = 2|s|`) and
   multiplying by `(q)_{2n}` gives (B1).

**Proof of (B2).**

1. Let `c_rho = (-1)^{rho+1} Q^{rho(3rho+5)/2}`. The involution `rho -> -1-rho` maps `[-n-1, -1]` onto `[0, n]` and
   fixes the kernel `1/((q)_{n-rho}(q)_{n+rho+1})`. Hence (B2) divided by `(q)_{2n+1}` says that
   `alpha_rho = (c_rho + c_{-1-rho})/(1-q)` and

       beta_n = Q^{-1} (Q;q)_{n+1}/(q)_{2n+1} = Q^{-1}(1-Q) / ((1-q) (q;q)_n (-q;q)_n (-q^{3/2};q)_n)

   form a Bailey pair relative to `a = q`.
2. Compute `alpha` by inversion. The inner sum is the second reversed sum. The `2phi2` inside the brackets is
   Andrews' `q`-Bailey sum (II.10), `2phi2(b, q/b; c, -q; q, -c) = (cq/b, bc; q^2)_oo/(c;q)_oo`, with `b = q^{-n}`
   and `c = -q^{3/2}`. After cancelling the infinite parts it equals
   - `q^{-m^2+m/2}(1+Q)/(1+q^{2m+1/2})` for `n = 2m`;
   - `q^{-m^2-m/2}(1+Q)/(1+q^{2m+3/2})` for `n = 2m+1`.
3. Reversing and simplifying gives:
   - `alpha_{2m} = q^{3m^2 + m/2 - 1/2}(1 - q^{2m+1/2})/(1-q)`;
   - `alpha_{2m+1} = -q^{3m^2 + 7m/2 + 1/2}(1 - q^{2m+3/2})/(1-q)`.

   These are exactly `(c_rho + c_{-1-rho})/(1-q)`.

**(B3), (B5).** (B2) and (B4) are identities between Laurent polynomials in `Q`, because the Gaussian polynomials
are polynomials in `Q^2`. Replacing `Q` by `-Q` gives (B3) and (B5). For this, check that `rho(3rho+5)/2` has the
parity of `floor(rho/2)` and that `r(3r-1)/2` has the parity of `ceil(r/2)`. Both depend only on the residue mod 4.

**(B4) from (B2).** Let `S(n)` be the left side of (B4), so `S(0) = 1`, and let `f(r) = (-1)^r Q^{r(3r-1)/2}`.
Apply `[2n+2; n+1+r] = [2n+1; n+r] + q^{n+1+r}[2n+1; n+1+r]` and write both Gaussians as `[2n+1; n-rho]`, with
`rho = r-1` and `rho = r` respectively. This gives

    S(n+1) = sum_rho [2n+1; n-rho] ( f(rho+1) + q^{n+1+rho} f(rho) ),

with `f(rho+1) = Q c_rho` and `q^{n+1+rho} f(rho) = Q^{2n+2} (-1)^rho Q^{3rho(rho+1)/2}`. The second part sums to 0:
the involution `rho -> -1-rho` (no fixed points) preserves `[2n+1;n-rho]` and `Q^{3rho(rho+1)/2}` and flips the sign.
So `S(n+1) = Q * (left side of (B2)) = (Q;Q^2)_{n+1}`.

**(B6) from (B1).** Use `[2n+1; n-2s] = [2n; n-2s] + q^{n+2s+1}[2n; n-2s-1]`. The first part is (B1), using
`[2n;n-2s] = [2n;n+2s]`. The second part is `q^{n+1} sum_s (-1)^s q^{3s^2+3s} [2n; n-2s-1]`, and it vanishes by the
involution `s -> -1-s`. []

(`verify_finite.py` checks (B1)-(B6) exactly for `n <= 30`. `verify_bailey.py` checks the instances of (II.10) and
(II.11), the reversal step and the two inversions.)

## 4. Lemma 3 (Slater's identities)

In the form used here (Slater 1952; cf. Wang, arXiv:2210.10748, eqs. (2.15), (2.16), (2.19), (2.20), and the mod 14
and mod 28 sections of MSZ):

    (S81)   sum_{n>=0} q^{n(n+1)/2} (-q;q)_n/(q;q)_{2n}   = J_2 J_14^3 / (J_1 J_{2,14} J_{3,14} J_{4,14}),
    (S82)   sum_{n>=0} q^{n(n+3)/2} (-q;q)_n/(q;q)_{2n+1} = J_2 J_14^3 / (J_1 J_{2,14} J_{5,14} J_{6,14}),
    (S118)  sum_{n>=0} q^{n^2+2n} (-q;q^2)_n/(q^2;q^2)_{2n}     = J_2 J_{1,14} J_{12,28} / (J_1 J_4 J_28) =: P2(q),
    (S119)  sum_{n>=0} q^{n^2+2n} (-q;q^2)_{n+1}/(q^2;q^2)_{2n+1} = J_2 J_{4,28} J_{5,14} / (J_1 J_4 J_28) =: P(q).

Note `(-q;q)_n/(q)_{2n} = 1/((q)_n (q;q^2)_n)`. These were checked numerically to `q^80` (`verify_T_decomp*.py`). We
use (S118) and (S119) at `q -> +-Q`, after which they are series in `Q = q^{1/2}`. Since `J_m(-Q) = J_m(Q)` for even
`m`, `(-Q;-Q)_oo = (Q^2;Q^2)_oo(-Q;Q^2)_oo`, and similarly for the odd factors, we get

    P(-Q)  = (Q^4, Q^24; Q^28)_oo (-Q^5, -Q^9, Q^14; Q^14)_oo / ((-Q;Q^2)_oo (Q^4;Q^4)_oo),
    P2(-Q) = (-Q, -Q^13, Q^14; Q^14)_oo (Q^12, Q^16; Q^28)_oo / ((-Q;Q^2)_oo (Q^4;Q^4)_oo).

## 5. Lemma 4 (the unary thetas)

By Jacobi's triple product and `phi(-x) = (x;x)_oo^2/(x^2;x^2)_oo`, `psi(x) = sum_{n>=0} x^{n(n+1)/2} = (x^2;x^2)_oo/(x;x^2)_oo`:

- `T_0 - T_4 = sum_k (-1)^k q^{k^2/3} = (q^{1/3};q^{1/3})_oo^2/(q^{2/3};q^{2/3})_oo`, taking `mu = 4k`.
- `T_1 + T_3 = (1/2) sum_{mu odd} q^{mu^2/48} = q^{1/48} psi(q^{1/6}) = q^{1/48}(q^{1/3};q^{1/3})_oo/(q^{1/6};q^{1/3})_oo`.
  This uses `mu -> -mu`, which maps the classes 1, 3 onto 7, 5.
- `T_1 - T_3 = sum_k (-1)^k q^{(4k+1)^2/48} = q^{1/48} (q^{1/6};q^{1/3})_oo (q^{2/3};q^{2/3})_oo`. Here even `k` gives
  the class 1, and odd `k` gives the class 5 = -3.

## 6. Proof of (1)

**Step 1 (Lemma 1).** By the first three rows of the table,

    (q)_oo F = sum_Lambda K(L,r) [ q^{(L+r)/2} T_{4L+2r} + q^{r/4 - 3/16} (q^{L-r} - 1) T_{4L+2r+3} ].

**Step 2 (shift).** Since `(1 - q^{L-r})/(q)_{L-r} = 1/(q)_{L-r-1}`, the second part equals

    - sum (-1)^{L+r} q^{L^2/2 + 3r^2/4 + r/4 - 3/16} T_{4L+2r+3} / ((q)_{L-r-1} (q)_{L+r}).

Substitute `L = L' + 1/2` and `r = r' - 1/2`. This is a bijection of the summation range onto `Lambda`, and it fixes
`L + r`. One checks:

- the exponent becomes `L'^2/2 + 3r'^2/4 + (L'-r')/2`, since the constants cancel;
- `4L + 2r + 3 = 4L' + 2r' + 4`.

Hence

    (q)_oo F = sum_Lambda K(L,r) [ q^{(L+r)/2} T_{4L+2r} - q^{(L-r)/2} T_{4L+2r+4} ].

**Step 3 (reflection `r -> -r` in the second sum).** This turns the second sum into
`sum K(L,r) (-1)^{2r} q^{(L+r)/2} T_{4L-2r+4}`. Now `T_{4L-2r+4} = T_{-(4L-2r+4)} = T_{4L+2r+4-8L}`, and
`8L = 0 (mod 8)` on `Lambda_0` while `8L = 4 (mod 8)` on `Lambda_1`. So

    (q)_oo F = sum_{Lambda_0} K q^{(L+r)/2} (T_{4L+2r} - T_{4L+2r+4})  +  2 sum_{Lambda_1} K q^{(L+r)/2} T_{4L+2r}.

**Step 4 (the integer part).**

1. If `r` is odd, the indices `4L+2r` and `4L+2r+4` are `2` and `6` mod 8 in some order, and `T_2 = T_6`. So these
   terms vanish.
2. If `r = 2s`, the bracket equals `(-1)^{L+s}(T_0 - T_4)`, and the term becomes
   `(-1)^s q^{C(L+1,2) + 3s^2 + s} (T_0 - T_4)/((q)_{L-2s}(q)_{L+2s})`.
3. By (B1), with `1/((q)_{L-2s}(q)_{L+2s}) = [2L;L+2s]/(q)_{2L}`, and by (S81),

       integer part = (T_0 - T_4) sum_L q^{C(L+1,2)} (-q;q)_L/(q)_{2L} = (T_0 - T_4) J_2 J_14^3/(J_1 J_{2,14} J_{3,14} J_{4,14}).

**Step 5 (the half-integer part).**

1. Put `L = l + 1/2` and `r = rho + 1/2`, with `l in Z_{>=0}` and `-l-1 <= rho <= l`. Then

       K q^{(L+r)/2} = (-1)^{l+rho+1} q^{l^2/2 + l + rho(3rho+5)/4 + 13/16} [2l+1; l-rho]/(q)_{2l+1},
       T_{4L+2r} = T_{4l+2rho+3}.

2. Writing `rho = 2 sigma + tau` with `tau in {0,1}`, the class of `4l+2rho+3 = 4(l+sigma) + 2tau + 3` gives
   `T_{4l+2rho+3} = [(T_3+T_1) + (-1)^{l+floor(rho/2)}(T_3-T_1)]/2`.
3. By (B2) and (B3),

       half part = q^{13/16} sum_l q^{l^2/2 + l}/(q)_{2l+1} [ (-1)^l (T_3+T_1) Q^{-1}(Q;q)_{l+1} - (T_3-T_1) Q^{-1}(-Q;q)_{l+1} ].

4. In base `Q`, the two sums are (S119) at `q -> -Q` and `q -> Q`, so `half part = q^{5/16}[(T_3+T_1) P(-Q) - (T_3-T_1) P(Q)]`.

**Step 6 (assemble).** With Lemma 4, writing everything in `t = q^{1/6}` (so `Q = t^3`):

    J_1 F = (t^2;t^2)^2/(t^4;t^4) * Y0(t^6) + t^2 (t^2;t^2)/(t;t^2) * P(-t^3) + t^2 (t;t^2)(t^4;t^4) * P(t^3),
    Y0 = J_2 J_14^3/(J_1 J_{2,14} J_{3,14} J_{4,14}).

**Step 7 (theta-function identity).** It remains to prove

    (t^2;t^2)^2/(t^4;t^4) Y0(t^6) + t^2 (t^2;t^2)/(t;t^2) P(-t^3) + t^2 (t;t^2)(t^4;t^4) P(t^3)
        = j(t^60;t^126) - t^6 j(t^24;t^126) + 2 t^8 j(t^18;t^126).

All six terms are theta products `c t^e prod_k (1-t^k)^{E(k mod 252)}`. `theta_identity1.py` gives them to
`prove_theta_identity`. Dividing by one term makes every term a weight-0 generalized eta quotient on `Gamma_1(252)`
(Robins). The orders at the cusps other than infinity bound the order of a nonzero sum at infinity by 1008. The
expansion vanishes through `t^1009`, so the identity holds. This proves (1). []

## 7. Proof of (2)

**Step 1 (Lemma 1).** By the last three rows of the table, `(q)_oo G = sum_Lambda K(L,r) [A + B - C]` with

- `A = q^{L + r/4 - 1/48} T_{4L+2r-1}`;
- `B = q^{3r/4 - 1/48} T_{4L+2r+1}`;
- `C = q^{L/2 - 1/12} T_{4L+2r+2}`.

**Step 2 (shifts).**

1. In the `B`-sum, substitute `L = L'+1/2` and `r = r'-1/2`. This turns it into
   `sum (-1)^{L+r} q^{L^2/2+3r^2/4+L/2-1/12} T_{4L+2r+2}/((q)_{L-r+1}(q)_{L+r})`, which has the same exponent and
   index as `C`.
2. Since `1/(q)_{m+1} - 1/(q)_m = q^{m+1}/(q)_{m+1}`, also for `m = -1`,

       B - C = sum (-1)^{L+r} q^{L^2/2+3r^2/4+L/2-1/12 + L-r+1} T_{4L+2r+2} / ((q)_{L-r+1}(q)_{L+r}).

3. Substitute `L = L''-1/2` and `r = r''+1/2`. This gives `B - C = sum_Lambda K(L,r) q^{L - r/4 - 1/48} T_{4L+2r+1}`.

**Step 3 (reflection).** Reflecting `r -> -r` in the `A`-sum gives `sum_Lambda K (-1)^{2r} q^{L - r/4 - 1/48} T_{4L-2r-1}`,
with `T_{4L+2r+1} = T_{4L-2r-1-8L}`. Hence

    (q)_oo G = 2 sum_{Lambda_0} K q^{L-r/4-1/48} T_{4L+2r+1}  +  sum_{Lambda_1} K q^{L-r/4-1/48} (T_{4L-2r-5} - T_{4L-2r-1}).

**Step 4 (the integer part).**

1. From `4L+2r+1 = 4(L+sigma) + 2tau + 1`, with `r = 2sigma + tau`, we get
   `T_{4L+2r+1} = [(T_1+T_3) + (-1)^{L+ceil(r/2)}(T_1-T_3)]/2`.
2. By (B4) and (B5), the integer part is

       q^{-1/48} sum_L q^{L^2/2+L}/(q)_{2L} [ (-1)^L (T_1+T_3)(Q;q)_L + (T_1-T_3)(-Q;q)_L ]
           = q^{-1/48} [ (T_1+T_3) P2(-Q) + (T_1-T_3) P2(Q) ],

   by (S118) at `q -> -+Q`.

**Step 5 (the half-integer part).**

1. Put `L = l + 1/2` and `r = rho + 1/2`. The bracket is `T_{4l-2rho-4} - T_{4l-2rho}`. It vanishes for odd `rho`. For
   `rho = 2 sigma` it equals `(-1)^{l-sigma+1}(T_0 - T_4)`.
2. The exponent is `l^2/2 + 3l/2 + 3sigma^2 + sigma + 2/3`, and the total sign is `(-1)^sigma`.
3. By (B6) and (S82),

       half part = q^{2/3}(T_0 - T_4) sum_l q^{l(l+3)/2} (-q;q)_l/(q)_{2l+1} = q^{2/3}(T_0-T_4) J_2 J_14^3/(J_1 J_{2,14} J_{5,14} J_{6,14}).

**Step 6 (assemble and the theta-function identity).** By Lemma 4, in `t = q^{1/6}`,

    (t^2;t^2)/(t;t^2) P2(-t^3) + (t;t^2)(t^4;t^4) P2(t^3) + t^4 (t^2;t^2)^2/(t^4;t^4) C3(t^6)
        = 2 j(t^54;t^126) + t^4 j(t^30;t^126) + t^10 j(t^12;t^126),
    C3 = J_2 J_14^3/(J_1 J_{2,14} J_{5,14} J_{6,14}).

`theta_identity2.py` proves this identity on `Gamma_1(252)` with bound 1008, exactly as in Step 7 of Section 6. This
proves (2). []

## 8. Remarks

1. **Other reductions found on the way.** None of them is needed above. Each was checked numerically.
   - Nahm's functional equation gives `F = f_{(0,1)} + q^2 f_{(3,1)}`, a two-term form with positive coefficients.
   - The constant-term form is `F = CT_z[ Theta_3(z) W(z)/(z;q)_oo ]`, with `Theta_3(z) = sum q^{m^2/3} z^m` and the
     very-well-poised `W(z) = sum_n (z;q)_n (1 - z q^{2n}) q^{n^2} z^{-n}/(q)_n`. It comes from
     `A = C_{A_2}^{-1} + 2E_{11}`, which gives `Q = n1^2 + n1 n2 + (n1-n2)^2/3`.
   - Split by `n1 - n2 (mod 3)`. Then (1) becomes three identities. The classes 1 and 2 are *equal*, each to
     `q^{4/3} J_{3,21}/J_1`.
2. **Representation-theoretic reading.** The family agent reports that RHS(1) is
   `chi_{1,1} + chi_{5,1} + 2 chi_{3,1}` of the unitary model M(6,7). In the proof above, `(q)_oo F` decomposes into
   unary thetas `T_m` (a rank-one lattice of norm 48, c = 1) times Slater mod-14 and mod-28 products. This looks like
   a coset or branching decomposition. Note also that `(q)_oo RHS(1) = P(-q^{-4/3}) - q P(-q^{-10/3})` and
   `(q)_oo RHS(2) = P(-q^{-5/3}) + P(-q^{-2/3})`. Here `P(x) = j(x;q^7) (q^7 x^2, q^7/x^2; q^14)_oo` is the quintuple
   product in base `q^7`.
3. **What carries over to `A_gamma = [[8g, 4g-1],[4g-1, 2g]]`.** Lemma 1 holds for every `gamma > 1/8`, which is what
   expanding `1/(q)_{n1}` needs. The same computation gives:
   - the form becomes diagonal, `4 gamma nu^2 + L^2/2 + ((6 gamma - 1)/(4 gamma)) r^2`, with
     `nu = n1 + L/2 + (1-2gamma) r/(4 gamma)`;
   - the dual matrix `[[1-1/(8g), (1-4g)/(8g)], [(1-4g)/(8g), 1-1/(8g)]]` always has equal diagonal entries, which is
     what makes the `(L, r)` form diagonal;
   - the `L`-part is always `q^{L^2/2}` with the Bailey kernel;
   - the `r`-coefficient `(6 gamma-1)/(4 gamma)` is 5/4, 1, 3/4, 1/2, 1/4, 0, -1/4 for `n = 1, ..., 7`.

   The shift and reflection of Steps 2-3 used only the linear terms of `f_{00}, f_{10}, f_{11}`. They should go through
   for each `gamma = 1/n`, leading to Bailey pairs with `alpha_r ~ q^{(6gamma-1) r^2/(4gamma)}` and to a final theta
   identity. I did not carry this out for `gamma != 1/3`.
4. **Approaches that did not work, recorded for reuse.**
   - There is no single-constant-term (Rosengren) representation of `f_b` with one theta and Euler factors: the
     quadratic-form decomposition has no solution for `gamma = 1/3`, only for `gamma = 1/6`.
   - Two-variable constant terms are not amenable to Gasper-Rahman (4.10.6): there are more numerator than
     denominator factors.
   - The `K = 2n1 + n2` projection `F = sum_K q^{gamma K^2} S(K)` has an `S(K)` with no closed form.

## 9. Scripts (all in this folder; run with `../../../.venv/bin/python`)

| script | checks |
|---|---|
| `verify12.py` | identities (1) and (2) exactly through `q^300` |
| `verify_step1.py` | Lemma 1 for all six `b` (to `q^30`) |
| `verify_T_decomp.py` | Steps 1-5 of Section 6: the final decomposition of `(q)_oo F`, (S81), (S119) at `+-Q` (to `q^80`) |
| `verify_T_decomp2.py` | the same for Section 7: decomposition of `(q)_oo G`, (S82), (S118) at `+-Q` (to `q^80`) |
| `verify_finite.py` | (B1)-(B6) exactly for `n <= 30` |
| `verify_bailey.py` | instances of (II.10) and (II.11), the reversal step, the Bailey inversions for (B1) and (B2) |
| `theta_identity1.py`, `theta_identity2.py` | the final theta identities: series check plus valence-formula proof on `Gamma_1(252)` |

Helpers: `ps.py` (series in `q^{1/3}`), `xser.py` (series in `q^{1/48}`), `prodmake.py`. The exploration scripts
(dead ends included) are in `explore/`.
