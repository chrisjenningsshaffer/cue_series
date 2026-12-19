# The combination F = f_00 - f_10 + f_11 for A_gamma, gamma = 1/5, 1/6, 1/7

`A_gamma = [[8g, 4g-1], [4g-1, 2g]]`, `f_b = sum_{n >= 0} q^{n^T A n/2 + b.n}/((q)_{n1} (q)_{n2})`,
`F_N := f_{(0,0)} - f_{(1,0)} + f_{(1,1)}` for `gamma = 1/N`. Notation and conventions are those of
`../proof/PROOF.md` (the `gamma = 1/3` proof), cited below as [P3]: `J_{a,m} = (q^a, q^{m-a}, q^m; q^m)_oo`,
`J_m = (q^m;q^m)_oo`, `Q = q^{1/2}`, `phi(-x) = (x;x)^2_oo/(x^2;x^2)_oo`, `psi(x) = (x^2;x^2)_oo/(x;x^2)_oo`,
`[N;K]` Gaussian in base `q`, `1/(q)_n = 0` for `n < 0`.

## Results

**Theorem (N = 5, proved).**

    (q)_oo F_5 = phi(-q^{1/5}) J_{6,14}/J_1
               + q^{1/5} psi(q^{1/10}) S31(q^{1/2}) + q^{1/5} (q^{1/10};q^{1/5})_oo (q^{2/5};q^{2/5})_oo S31(-q^{1/2}),

where `S31(x) = (x, x^6, x^7; x^7)_oo/(x^2;x^2)_oo`. So `F_5` is an explicit sum of three weight-0 theta quotients
(after `eta`-normalization), hence modular. I did not compare this with the family agent's string-function form
`q^{1/21} eta (c^0_0 + 2c^0_2 + 2c^0_4)` (string functions are not theta products). Both forms equal `F_5`: mine by
the proof here, the agent's numerically to `q^300`.

**Theorem (N = 6, proved).**

    (q)_oo F_6 = phi(-q^{1/6}) / ((-q^{1/2};q)_oo (q^2, q^8; q^10)_oo)
               + 2 q^{1/6} psi(q^{1/3}) / ((-q^{1/2};q)_oo (q, q^{3/2}; q^{5/2})_oo)
               = (-q^{1/2};q)_oo [ J_{7,15} - q J_{2,15} + 2 q^{2/3} J_{3,15} ].

The second line is the family agent's form. The equality of the two lines is a theta identity, proved by the valence
formula on `Gamma_1(180)` with bound 624 (`theta6.py`).

**Theorem (N = 7, reduced to two double-sum identities).**

    (q)_oo F_7 = phi(-q^{1/7}) JS(q) + 2 q^{1/7} (q^{8/7};q^{8/7})_oo (-q, -q^{1/7}; q^{8/7})_oo / (q;q^2)_oo
               = [ (-q^{1/2};q)_oo phi(q^{1/14}) + (q^{1/2};q)_oo phi(-q^{1/14}) ] / 2,

with `JS(q) = sum q^{2m^2}/(q)_{2m} = (-q^3,-q^5,q^8;q^8)_oo/(q^2;q^2)_oo` (Jackson-Slater, Slater (39)). The second
equality is a theta identity proved by the valence formula on `Gamma_1(224)` with bound 1152 (`theta7.py`). The first
equality is **proved conditionally** on two identities D1 and D2 (Section 5). Both are checked numerically
(`verify7.py`), but I have no proof of them. This is the only gap in this file.

## 1. Lemma 1 for gamma = 1/N

**Lemma 1_N.** Let `5 <= N <= 7` (the proof works for every `1/8 < gamma < 1/4`). Put `gamma = 1/N` and let `N b1` be
an integer. Define

- `c_L = 1/2 - b1/2 + b2`;
- `c_r = 1/2 - b2 - (N-2) b1/4`;
- `T_m = T^{(N)}_m = sum_{mu = m (mod 8)} q^{mu^2/(16N)}`;
- `K_N(L,r) = (-1)^{L+r} q^{L^2/2 + (6-N) r^2/4}/((q)_{L-r} (q)_{L+r})` on
  `Lambda = {(L,r) in ((1/2)Z)^2 : L +- r in Z_{>=0}}`.

Then

    (q)_oo f_b = q^{-N b1^2/16} sum_{(L,r) in Lambda} K_N(L,r) q^{c_L L + c_r r} T_{4L + (2N-4) r + N b1},

with absolute convergence.

*Proof.* This is the computation of [P3, Lemma 1] with general `gamma`.

1. Expand `1/(q)_{n1} = (1/(q)_oo) sum_j (-1)^j q^{C(j+1,2) + j n1}/(q)_j` and sum `n1` over `Z`.
2. Put `mu = 8 n1 + N j + (4-N) k`, with `k = n2`, `L = (j+k)/2` and `r = (j-k)/2`. Then
   - `4 gamma n1^2 + n1((4gamma-1)k + j) = mu^2/(16N) - (Nj + (4-N)k)^2/(16N)`;
   - the rest of the form is `j^2/2 + gamma k^2 - (Nj+(4-N)k)^2/(16N) = L^2/2 + (6-N) r^2/4`;
   - `N j + (4-N) k = 4L + (2N-4) r`.
3. **Convergence.** The form in `(n1, j, k)` has matrix `M = [[8g, 1, 4g-1], [1, 1, 0], [4g-1, 0, 2g]]`, with
   `det M = 6 gamma - 1`. So `M` is definite only for `gamma > 1/6`, but positivity is only needed on the cone
   `C = {n1 in R, j >= 0, k >= 0}`. Minimizing over `n1` leaves the binary form
   `(1 - 1/(8g))(j^2 + k^2)/2 + ((1-4g)/(8g)) j k`. Both coefficients are positive for `1/8 < gamma < 1/4`. Hence
   `v^T M v >= c |v|^2` on `C` for some `c > 0`, by compactness of the unit sphere intersected with `C`.
   - For `N = 6` the kernel of `M` is spanned by `(1,-1,1)`, which meets `C` only at 0.
   - For `N = 7` the form is indefinite, but it is positive on `C`.

   The triple series therefore converges absolutely. []

The shifts by `c_L, c_r` and `N b1` follow exactly as in [P3]. They give:

| b | `c_L` | `c_r` | factor | T-index |
|---|---|---|---|---|
| (0,0) | 1/2 | 1/2 | 1 | `4L+(2N-4)r` |
| (1,0) | 0 | `(4-N)/4` | `q^{-N/16}` | `+N` |
| (1,1) | 1 | `-N/4` | `q^{-N/16}` | `+N` |

## 2. Proposition (shift and reflection, uniform in N)

**Proposition.** For every `N` with `1/N > 1/8`, with `c = 4L + (2N-4) r`,

    (q)_oo F_N = sum_{Lambda_0} K_N q^{(L+r)/2} (T_c - T_{c+4})  +  2 sum_{Lambda_1} K_N q^{(L+r)/2} T_c.

*Proof.*

1. **Combine `f10` and `f11`.** From the table, `(q)_oo (f11 - f10) = sum K_N q^{(4-N)r/4 - N/16} (q^{L-r} - 1) T_{c+N}`.
   Apply `(1 - q^{L-r})/(q)_{L-r} = 1/(q)_{L-r-1}`.
2. **Shift.** Substitute `L -> L + 1/2` and `r -> r - 1/2`. The constant is
   `1/8 + (6-N)/16 - (4-N)/8 - N/16 = 0`, the linear part becomes `(L - r)/2`, and the index becomes `c + 4`. This
   gives `(q)_oo F_N = sum K_N [q^{(L+r)/2} T_c - q^{(L-r)/2} T_{c+4}]`.
3. **Reflect.** Apply `r -> -r` in the second sum, using `K_N(L,-r) = (-1)^{2r} K_N(L,r)` and
   `T_{4L - (2N-4) r + 4} = T_{c + 4 - 8L}`. Then `8L = 0` or `4 (mod 8)` on `Lambda_0` and `Lambda_1`
   respectively. This is word for word Steps 2-3 of [P3, Section 6]. []

For odd `N` the evaluation of the two parts is uniform:

- **Integer part.** For odd `r`, `T_c - T_{c+4} = T_2 - T_6 = 0`. For `r = 2s`, `T_c - T_{c+4} = (-1)^{L+s}(T_0 - T_4)`.
  Hence

      integer part = (T_0 - T_4) sum_{L,s} (-1)^s q^{C(L+1,2) + (6-N) s^2 + s}/((q)_{L-2s}(q)_{L+2s}).

- **Half part.** Put `L = l + 1/2` and `r = rho + 1/2`. Then the exponent is
  `l^2/2 + l + ((6-N) rho^2 + (8-N) rho)/4 + (5/8 + (6-N)/16)`, and the class of `T_c` is governed by the parity of
  `l + floor(rho/2)`:
  - for `N = 3, 5`: `T_3` if even, `T_1` if odd;
  - for `N = 1, 7`: `T_1` if even, `T_3` if odd.

For `N = 6`, the integer part has `T_c - T_{c+4} = (-1)^L(T_0 - T_4)` for every `r`, and on `Lambda_1` we always have
`T_c = T_2`.

## 3. N = 5

1. **Finite identities.** The finite identities are the images under `q -> 1/q` of (B1)-(B3) of [P3]. Both sides are
   Laurent polynomials, so the substitution is legitimate. Use `[N;K]_{1/q} = q^{-K(N-K)}[N;K]_q` and
   `(x;q^{-1})_n = (-x)^n q^{-C(n,2)}(1/x;q)_n`:
   - (B1') `sum_s (-1)^s q^{s^2+s}[2n;n+2s] = q^{C(n,2)}(-q;q)_n`;
   - (B2') `sum_rho (-1)^{rho+1} Q^{rho(rho+3)/2}[2n+1;n-rho] = (-1)^n Q^{n^2-1}(Q;Q^2)_{n+1}`. This follows from (B2) at
     `Q -> 1/Q` and the reindexing `rho -> -1-rho`;
   - (B3') is (B2') at `Q -> -Q`: `... = -Q^{n^2-1}(-Q;Q^2)_{n+1}`.

   (`verify_finite567.py`, exact for `n <= 30`.)
2. **Integer part.** By (B1'),

       integer part = (T_0 - T_4) sum_L q^{L^2} (-q)_L/(q)_{2L} = (T_0 - T_4) sum_L q^{L^2}/((q)_L (q;q^2)_L) = (T_0 - T_4) J_{6,14}/J_1.

   The last step is Rogers' mod 14 identity (Slater (61)).
3. **Half part.** By (B2'), (B3') and the `T`-class rule, the half part is

       q^{3/16} sum_l q^{l^2+l} [ (T_3+T_1)(Q;q)_{l+1} - (T_3-T_1)(-Q;q)_{l+1} ]/(q)_{2l+1}
         = q^{3/16} [ (T_3+T_1) S31(Q) - (T_3-T_1) S31(-Q) ].

   This uses the Rogers-Selberg identity `sum q^{2n(n+1)} (q;q^2)_{n+1}/(q^2;q^2)_{2n+1} = (q,q^6,q^7;q^7)/(q^2;q^2)`
   (Slater (31)) at `q -> +-Q`.
4. **Unary thetas.** For `T` in base 80, the Jacobi triple product gives
   - `T_0 - T_4 = phi(-q^{1/5})`;
   - `q^{3/16}(T_1+T_3) = q^{1/5} psi(q^{1/10})`;
   - `q^{3/16}(T_1-T_3) = q^{1/5}(q^{1/10};q^{1/5})(q^{2/5};q^{2/5})`.

   This gives the Theorem. (`verify5.py` checks the whole decomposition to `q^50`.)

## 4. N = 6

1. **Integer part.** It is `(T_0 - T_4) sum_L q^{C(L+1,2)} V_L/(q)_{2L}`, with `V_L = sum_r (-1)^r Q^r [2L;L+r]`.
   Write `V_L = (-1)^L Q^{-L} H_{2L}(-Q)`, where `H_n(x) = sum_k [n;k] x^k` is the Rogers-Szego polynomial. Its
   generating function is `sum H_n(x) z^n/(q)_n = 1/((z;q)_oo (xz;q)_oo)`. At `x = -Q` this is
   `1/(z;-Q)_oo = sum z^n/(-Q;-Q)_n`. Hence

       H_n(-Q) = (Q^2;Q^2)_n/(-Q;-Q)_n,
       H_{2L}(-Q) = (Q;Q^2)_L (-Q^2;Q^2)_L,
       H_{2L+1}(-Q) = (Q;Q^2)_{L+1} (-Q^2;Q^2)_L.

   So the integer part is `(T_0 - T_4) sum_L (-1)^L q^{L^2/2}/((q)_L (-q^{1/2};q)_L) = (T_0 - T_4) R_a(-q^{1/2})`.
2. **Half part.** In the same way it is `2 T_2 q^{1/8} sum_l q^{C(l+1,2)}/((q)_l (-q^{1/2};q)_{l+1}) = 2 q^{1/8} T_2 R_c(-q^{1/2})`.
3. **Rogers' mod 20 identities.** Here (Rogers 1894; Slater (79) and (94), see MSZ (2.20.2) and (2.20.5)):
   - `R_a(x) = sum x^{n^2}/(x;x)_{2n} = 1/((x;x^2)(x^4,x^16;x^20))`;
   - `R_c(x) = sum x^{n^2+n}/(x;x)_{2n+1} = 1/((x;x^2)(x^2,-x^3;-x^5))`.

   At `x = -Q` these give the stated products, since `(-Q;-Q)_{2n} = (q;q)_n (-q^{1/2};q)_n` and
`(-Q;-Q)_{2n+1} = (q;q)_n (-q^{1/2};q)_{n+1}`.
4. **Unary thetas.** With `T_0 - T_4 = phi(-q^{1/6})` and `2T_2 = 2q^{1/24} psi(q^{1/3})`, this gives the first line.
   The second line is `theta6.py`. (`verify6.py` checks both lines and the Rogers products to `q^40`. `verify_finite567.py`
   checks V and W.)

## 5. N = 7

By the Proposition, `(q)_oo F_7 = (T_0 - T_4) D1 + 2 q^{9/16} (T_1 P1 + T_3 P3)`, with

    D1 = sum_{L,s} (-1)^s q^{C(L+1,2) - s^2 + s} / ((q)_{L-2s} (q)_{L+2s}),
    P_i = sum_{(l,rho) in class i} (-1)^{l+rho+1} q^{l^2/2 + l + (rho - rho^2)/4} / ((q)_{l-rho} (q)_{l+rho+1}).

Class 1 is `l + floor(rho/2)` even, class 3 is odd. The remaining identities are:

    (D1) D1 = JS(q) = sum_m q^{2m^2}/(q)_{2m}           (Jackson-Slater),
    (D2) P1 = 0,   P3 = q^{-1/2}/(q;q^2)_oo.

Both are verified to `q^30` (`verify7.py`). With them, and with `T_0 - T_4 = phi(-q^{1/7})` and
`2q^{1/16}T_3 = 2q^{1/7}(q^{8/7};q^{8/7})(-q,-q^{1/7};q^{8/7})`, the first line of the Theorem follows.

**Why the method of [P3] stalls here.** The inner finite sums are not closed-form products, for example
`sum_s (-1)^s q^{-s^2+s}[2L;L+2s]` and the `rho`-sums with `q^{(rho-rho^2)/4}` (`finite7.py`). So there is no Bailey
pair with closed-form `beta`. By the `q -> 1/q` duality below, these are the duals of the `N = 1` (Andrews-van
Ekeren-Heluani) sums. `scan7.py` found no linear shift that makes them close. That fits AvEH's need for computer
algebra.

Notably, D1 is the AvEH right-hand side `sum q^{2m^2}/(q)_{2m}`. Proving D1 and D2 (by a polynomial finitization
plus a recurrence, as AvEH did, or by a Hecke-type argument) would finish `N = 7`.

## 6. Uniform structure

- Lemma 1 and the Proposition hold for every `gamma = 1/N` with `1 <= N <= 7`. In every case the problem reduces to
  single sums `sum_L delta_L beta_L` with:
  - `delta_L = q^{C(L+1,2)}` or `q^{L^2/2 + L}`;
  - `beta_L` determined by finite theta sums `sum (-1)^r q^{(6-N) r^2/4 + ...}[2L(+1); ...]`.
- **Duality.** `q -> 1/q` maps the finite sums for `N` to those for `8 - N`, because
  `(6-N)/4 -> 1 - (6-N)/4 = (N-2)/4 = (6-(8-N))/4`. So:
  - the `N = 5` identities are the duals of the `N = 3` identities (B1)-(B3) of [P3];
  - the `N = 6` ones (Rogers-Szego at `-q^{1/2}`) are the duals of the finite Jacobi-triple-product sums for `N = 2`;
  - `N = 7` is dual to `N = 1`, where the finite sums do not factor.
- For even `N`, the odd-`r` terms of the integer part survive and the half part has a single `T`-class. `N = 6` shows
  this. `N = 2, 4` should work the same way; I did not carry them out.

## Scripts (run with `../../../.venv/bin/python`)

| script | checks |
|---|---|
| `verify5.py` | `N = 5` decomposition, to `q^50` |
| `verify6.py` | `N = 6` decomposition, the Rogers mod 20 products, agreement with the family agent's form, to `q^40` |
| `verify7.py` | `N = 7` decomposition, and D1, D2, to `q^30` |
| `verify_finite567.py` | (B1'), (B2'), (B3'), V, W exactly for `n <= 30` |
| `theta6.py`, `theta7.py` | final theta identities (series check plus valence formula, `Gamma_1(180)` and `Gamma_1(224)`) |
| `finite5.py`, `finite6.py`, `finite7.py`, `scan7.py`, `explore7*.py` | exploration: finite-sum factorizations, the failed `N = 7` searches |

`_thetalib.py` is a copy of the theta-product helpers from `../proof/theta_identity1.py`.
