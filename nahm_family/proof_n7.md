# N = 7: proofs of the double-sum identities D1 and D2

Notation: `(a)_n = (a;q)_n`, `Q = q^{1/2}`, `[n;k]` is the Gaussian polynomial in base `q`, `1/(q)_n = 0` for
`n < 0`, and `C(n,2) = n(n-1)/2`. `JS(q) = sum_m q^{2m^2}/(q)_{2m}`.

## 1. Status

**Both D1 and D2 are proved.** The proofs are by hand: a half-step of Bailey's lemma, a two-line
`1phi1` symmetry, and classical sums (Euler, Gauss, Cauchy/Durfee, Jacobi triple product). They need no
computer algebra beyond four terminating identities. Those four have q-Zeilberger certificates, and the
certificates are verified symbolically.

An independent referee (`referee_n7.md`) found no errors, only minor issues m1–m8, and re-checked every step
with independent code: the finite identities to n = 60, the series to q^303, and the full N = 7 theorem to q^500.
m1–m6 and m8 are applied below. m7 (updating `NAHM_FAMILY.md` and `nahm_family/`) is left to the coordinator.

| claim | status |
|---|---|
| D1: `sum_{L,s} (-1)^s q^{C(L+1,2)-s^2+s}/((q)_{L-2s}(q)_{L+2s}) = JS(q)` | **proved** (Section 3); also checked to `q^300` |
| D2: `P1 = 0`, `P3 = q^{-1/2}/(q;q^2)_oo` | **proved** (Section 4); also checked to `q^300` |
| the finite identities (B1'), (B2'), (LA), (LA'), (F1), (F2) | **proved** (certificates verified symbolically, plus classical citations); also checked exactly for `n <= 60` |
| every intermediate series in the two proofs | checked numerically to `q^300` (`chain_check.py`) |

The index ranges are those of `scripts/nahm_family/n567/verify7.py` and `proof_n567.md` §2 and §5, re-derived:

- **D1:** `L >= 0`, `s in Z`, `|2s| <= L`.
- **D2:** `l >= 0`, `-l-1 <= rho <= l`. This comes from `L = l + 1/2`, `r = rho + 1/2` with `L +- r in Z_{>=0}`.
- **Classes in D2:** class 1 is `l + floor(rho/2)` even, class 3 is odd.

Both double sums converge absolutely:

- for D1, the exponent is `>= L^2/4` (the minimum over `|2s| <= L` is at `s = -L/2`);
- for D2, it is `>= l^2/4 + l/4 - 1/2`.

**Consequence.** By `nahm_family/proof_n567.md` §5, D1 and D2 were the only gap in the N = 7 theorem:

    (q)_oo F_7 = [(-q^{1/2};q)_oo phi(q^{1/14}) + (q^{1/2};q)_oo phi(-q^{1/14})]/2.

That theorem is therefore proved too, granted Lemma 1, the Proposition and `theta7.py` of `proof_n567.md`. The
referee re-derived Lemma 1 and the Proposition at N = 7 by hand and checked them to q^500 (`referee_n7.md` §1).
The referee checked the identity of `theta7.py` numerically to q^500, but did not re-audit its valence-formula bound
on Gamma_1(224).

**What made it work.** The method applies known Bailey moves; only their combination here appears new. The D1
inner sums form a Bailey pair `(alpha^(7), beta^(7))` relative to `a = 1`, with `alpha^(7)_{2s} = (-1)^s q^{-s^2+s}`.

- Inverting a *full* Bailey-lemma step (`q^{n^2}`) relates it to Slater's pair C(1). Substituting that into D1
  gives a divergent double sum.
- Inverting only a *half* step relates it instead to `(alpha^(5), beta^(5))`, the closed-form pair of (B1') already
  used for N = 5. The half step is the classical specialization `rho_1 -> oo`, `rho_2 = -q^{1/2}` of Bailey's lemma,
  with weight `q^{n^2/2}`: Bressoud–Ismail–Stanton, *Change of base in Bailey pairs*, Ramanujan J. 4 (2000), (S3);
  for `a = q`, use (S2) with `rho_2 = -sqrt(aq) = -q`.
- Running a Bailey step backwards is also standard:
  - Bailey's lemma is its own inverse under `rho_i -> aq/rho_i` (BIS §2), so (F1inv) below is the Bailey lemma with
    `rho_1 -> 0`, `rho_2 = -q^{1/2}`;
  - for inverse base changes, see BIS Theorem 2.2;
  - for inverse (bilateral) Bailey lattices, see Dousse–Jouhet–Konan, *Bilateral Bailey lattices and Andrews–Gordon
    type identities*, SIGMA 21 (2025) 032, arXiv:2307.02346.
- In Lovejoy's terms (*Bailey pairs and indefinite quadratic forms*, JMAA 410 (2014), Lemma 2.5), the D1 pair is
  the *dual* (`q -> 1/q`, `alpha_n -> q^{n^2} alpha_n(1/q)`) of the (S3) image of Slater's C(1). That image is the
  pair `alpha_{2s} = (-1)^s q^{5s^2-s}` on the AvEH side.
- With the half step, the resulting double sum converges absolutely. A `1phi1` symmetry then turns D1 into the
  symmetric double sum

      D1 = (q^{1/2};q)_oo/(-q^{1/2};q)_oo * sum_{n,k>=0} Q^{(n+k)^2} / ((Q;Q)_{2n} (Q;Q)_{2k}),   Q = q^{1/2},

  which Gauss and Cauchy/Durfee evaluate.
- D2 is the same argument relative to `a = q`, with half step `rho_2 = -q`.

## 2. Literature (details in `LITERATURE.md`)

- **D1 and D2 were not found in the sources checked.** No statement was found as given, after `q -> 1/q`, or in
  single-sum, Bailey-pair or Nahm-sum form. Searched: about 50 web and arXiv queries, 46 local PDFs, 17 arXiv
  downloads, and Lovejoy's two *Bailey pairs and indefinite quadratic forms* papers (2014 and 2022), which I read.
- **Lovejoy (2014)** builds Bailey pairs whose `alpha_n` is an indefinite form in `(n,j)`, namely
  `q^{(K+1)n^2+...} sum_{|j|<=n} (-1)^j q^{-(...)j^2}` with `K >= 1`. He gets them by duals of Bailey-chain pairs
  (his (3.9), whose `alpha` has a negative quadratic) followed by his Lemma 2.4 and the Bailey lemma. His identities
  are mock-theta multisums equal to `f_{a,b,c}/(q)_oo`.
  - D1 is not among them.
  - The D1 pair, supported on even `r` with exponent `-r^2/4 + r/2`, is not in his family: (3.9) has exponent
    `-(2k-1)n^2/2`, `k >= 1`, on all `n`.
  - D1's weight `q^{C(L+1,2)}` is not a specialization of his (1.27).
  - D1 evaluates to a theta quotient, not a mock theta function.
  - The construction is related, though: the D1 pair is a dual of a chain image, as above.
- **The method uses known machinery** (BIS (S2), (S3); the self-inverse Bailey lemma; inverse lattices of
  Dousse–Jouhet–Konan; Lovejoy's dual pairs). What is new is the application: the half-step preimage of Slater's
  C(5), together with Lemma C, turns the indefinite double sum into a positive one.
- **AvEH (arXiv:2005.10769)** prove their N = 1 identity by computer: two polynomial finitizations shown to satisfy
  the same order-8 recurrence (qMultiSum). That method does not dualize to D1, because their finitization is of the
  Nahm sum itself, not of the Bailey-pair form.
- **Relevant facts found:**
  - `A_{1/7}` is the Zagier dual (inverse, coordinates swapped) of the AvEH matrix `[[8,3],[3,2]]`. Zagier lists
    that pair among the rank-two matrices with a torsion solution but no modular `f_{A,B,C}`.
  - The D1 inner sums are Bressoud polynomials `G(L,L;-1,0;2)`, outside Bressoud's range.
  - The pairs with `alpha_{2s} = (-1)^s q^{3s^2+s}` and `(-1)^s q^{s^2+s}` are Slater's C(1) and its dual C(5)
    (McLaughlin–Sills–Zimmer, Tables 5 and 6). These are (B1) and (B1').

## 3. Proof of D1

### 3.1 Finite identities

**(B1')** For `n >= 0`: `sum_s (-1)^s q^{s^2+s} [2n; n+2s] = q^{C(n,2)} (-q;q)_n`.

Proof. Bailey inversion (Andrews, Pacific J. Math. 114 (1984); see `proof_n3.md` §3) with `a = 1` and
`beta_j = q^{C(j,2)}/((q)_j (q;q^2)_j)` gives

    alpha_n = (1+q^n)(-1)^n q^{C(n,2)} S(n)   for n >= 1,   alpha_0 = beta_0 = 1,
    S(n) = sum_j (q^{-n},q^n;q)_j q^{C(j+1,2)}/((q)_j (q^{1/2},-q^{1/2};q)_j) = 2phi2(q^{-n},q^n; q^{1/2},-q^{1/2}; q, -q).

- **Evaluating S(n).** This is Andrews' q-analogue of Gauss's second theorem: G. E. Andrews, *On the q-analog of
  Kummer's theorem and applications*, Duke Math. J. 40 (1973) 525–528, (1.8),

      sum_j (a)_j (b)_j q^{C(j+1,2)}/((q)_j (qab;q^2)_j) = (aq;q^2)_oo (bq;q^2)_oo/((q;q^2)_oo (qab;q^2)_oo),

  at `a = q^{-n}`, `b = q^n`. Then `(qab;q^2)_j = (q;q^2)_j = (q^{1/2},-q^{1/2};q)_j`. In Gasper–Rahman this is
  (II.11), `2phi2(a^2, b^2; abq^{1/2}, -abq^{1/2}; q, -q) = (a^2q, b^2q; q^2)_oo/(q, a^2b^2q; q^2)_oo`, with
  `a^2 = q^{-n}` and `b^2 = q^n`, so that `abq^{1/2} = q^{1/2}`. The right side is
  `(q^{1-n};q^2)_oo (q^{1+n};q^2)_oo/(q;q^2)^2_oo`, which gives `S(n) = 0` for odd `n` and `S(2m) = (-1)^m q^{-m^2}`.
- **Independent check.** `certs.py`, (G2): an order-2 certificate proves `S(n+2) + q^{-n-1} S(n) = 0` **for
  `n >= 1`**. The certificate has a factor `1/(x-1)`, and rewriting `(q^n)_j` needs `n >= 1`. The initial values are
  `S(0) = 1`, `S(1) = 0` and `S(2) = -q^{-1}`, all checked by direct summation (`certs.py` checks n < 9 directly).
  `G = R T` is supported on `1 <= j <= n+2`. The poles of `R` at `j = n+1, n+2` cancel zeros of `T`, so `G` is
  nonzero one or two steps beyond the support of `T`, but it vanishes at `j = 0` and for `j > n+2`. So the
  telescoping sum has no boundary terms.
- **Result.** Hence, for `m >= 1`, `alpha_{2m} = (-1)^m q^{m^2}(q^m + q^{-m})`, and `alpha_odd = 0`; also `alpha_0 = 1`. This simplification is checked
  symbolically. Written bilaterally, this is (B1') divided by `(q)_{2n}`.
- **Earlier proof.** (B1') is also the `q -> 1/q` image of (B1), as derived in `proof_n567.md` §3.

**(LA)** For `n >= 0` and `|r| <= n`:

    sum_j (-Q;q)_j Q^{j^2} / ((q)_{n-j}(q)_{j-r}(q)_{j+r}) = (-Q;q)_n Q^{r^2}/((q)_{n-r}(q)_{n+r}).

This is the kernel summation of Bailey's lemma for `rho_1 -> oo`, `rho_2 = -q^{1/2}`, `a = 1` (BIS (S3); Andrews 1984),
so it can be cited. The certificate below is a second proof.

Proof (`certs.py`): both sides satisfy `(1-q^{n+1-r})(1-q^{n+1+r}) S(n+1) = (1+q^{n+1/2}) S(n)` and agree at
`n = |r|`, where each side has a single term.

- **Certificate.** `R(n,j) = q x (y-z)(yz-1)/(z(qx-y))`, where `x = q^n`, `y = q^j`, `z = q^r`. It is verified
  symbolically.
- **Boundary terms vanish.** `G = R T` is the proper term
  `-q^{n+1-j}(-Q)_j Q^{j^2}/((q)_{n+1-j}(q)_{j-1-r}(q)_{j-1+r})`, supported on `|r|+1 <= j <= n+1`.

**Lemma B (half Bailey step, a = 1; BIS (S3)).** Let `(alpha_r)_{r in Z}` be arbitrary and
`beta_n = sum_{|r|<=n} alpha_r/((q)_{n-r}(q)_{n+r})`. Then

    sum_{j=0}^n (-Q)_j Q^{j^2} beta_j/(q)_{n-j} = (-Q)_n sum_{|r|<=n} Q^{r^2} alpha_r/((q)_{n-r}(q)_{n+r}).

Proof. Substitute `beta_j`, swap the finite sums, and apply (LA). []

**(F1)** Apply Lemma B to `alpha_{2s} = (-1)^s q^{-s^2+s}`, `alpha_odd = 0`, i.e. to
`beta^(7)_L = B_L/(q)_{2L}` with `B_L = sum_s (-1)^s q^{-s^2+s}[2L;L+2s]`. Since `Q^{(2s)^2} alpha_{2s} = (-1)^s q^{s^2+s}`,
(B1') gives, for all `n >= 0`,

    sum_{j=0}^n (-Q)_j Q^{j^2} beta^(7)_j / (q)_{n-j} = u_n := (-Q)_n q^{C(n,2)} (-q)_n/(q)_{2n}.        (F1)

`finite_check.py` checks (F1) exactly for `n <= 60`. Inverting the matrix `(1/(q)_{n-j})` gives

    (-Q)_L Q^{L^2} beta^(7)_L = sum_{n=0}^L (-1)^{L-n} q^{C(L-n,2)} u_n/(q)_{L-n}.        (F1inv)

(F1inv) is the Bailey lemma with `rho_1 -> 0`, `rho_2 = -q^{1/2}`, which inverts the step `rho_1 -> oo` (BIS §2). This single sum is a finite form of the non-factoring sums `B_L`. It has positive denominators and is checked exactly
for `L <= 60`. The inversion uses `sum_k (-1)^k q^{C(k,2)}/((q)_k (q)_{m-k}) = delta_{m0}`.

### 3.2 The infinite sum

1. **Substitute (F1inv).** `D1 = sum_L q^{C(L+1,2)} beta^(7)_L`, and `q^{C(L+1,2)}/Q^{L^2} = Q^L`. So by (F1inv),

       D1 = sum_{n,m>=0} (-1)^m Q^{n+m} q^{C(m,2)} u_n / ((q)_m (-Q)_{n+m}).

   For `|q| < 1` the terms are bounded by `K |Q|^{n+m} |q|^{C(n,2)+C(m,2)}`, using `|u_n| <= K' |q|^{C(n,2)}` and
   `|(-Q)_k| >= (|Q|;|q|)_oo`. So the double sum converges absolutely. Grouping it by `L = n+m` is (F1inv); grouping
   it by `n` is allowed. With `(-Q)_{n+m} = (-Q)_n (-Q q^n)_m`:

       D1 = sum_n Q^n u_n/(-Q)_n * sum_m (-1)^m q^{C(m,2)} Q^m / ((q)_m (-Q q^n)_m).

2. **Lemma C (1phi1 symmetry).** If `(c)_m != 0` and `(w)_m != 0` for all `m`, then

       (c)_oo sum_m (-1)^m q^{C(m,2)} w^m/((q)_m (c)_m) = (w)_oo sum_k (-1)^k q^{C(k,2)} c^k/((q)_k (w)_k).

   Proof. Expand `(c)_oo/(c)_m = (cq^m)_oo` by Euler. This gives
   `sum_{m,k} (-1)^{m+k} q^{C(m,2)+C(k,2)+mk} w^m c^k/((q)_m (q)_k)`, which converges absolutely and is symmetric
   under `(m,w) <-> (k,c)`. []

   Take `w = Q` and `c = -Q q^n`, and use `(-Q q^n)_oo = (-Q)_oo/(-Q)_n`:

       sum_m ... = (Q)_oo (-Q)_n/(-Q)_oo * sum_k q^{k^2/2 + nk}/((q)_k (Q)_k).

3. **Simplify.** `Q^n u_n = q^{n^2/2}/((q)_n (Q)_n)`, because `(q)_{2n} = (q)_n (-q)_n (Q)_n (-Q)_n`. Also
   `(q)_n (Q;q)_n = (Q;Q)_{2n}`. Therefore

       D1 = (Q;Q^2)_oo/(-Q;Q^2)_oo * S,     S = sum_{n,k>=0} Q^{(n+k)^2} / ((Q;Q)_{2n} (Q;Q)_{2k}).

4. **Evaluate S.** Put `a = 2n`, `b = 2k` and use `(1 + (-1)^a)/2` to keep even `a` among pairs with `a ≡ b (mod 2)`:

       S = (1/2) sum_{a≡b (2)} Q^{((a+b)/2)^2}/((Q)_a (Q)_b) + (1/2) sum_{a≡b (2)} (-1)^a Q^{((a+b)/2)^2}/((Q)_a (Q)_b).

   - **First sum.** Write `a = N+t`, `b = N-t` with `t in Z`. Cauchy's identity
     `sum_{m>=0} x^{m^2+mK}/((x)_m (x)_{m+K}) = 1/(x)_oo` (q-Gauss sum with `a, b -> oo`, `c = x^{K+1}`) applies
     with `K = 2|t|`. It gives `sum_t Q^{t^2}/(Q;Q)_oo = (-Q;Q^2)^2_oo/(Q;Q^2)_oo` by the triple product.
   - **Second sum.** Gauss's `sum_a (-1)^a [2N;a]_Q = (Q;Q^2)_N` reduces it to
     `sum_N Q^{N^2}(Q;Q^2)_N/(Q;Q)_{2N} = sum_N Q^{N^2}/(Q^2;Q^2)_N = (-Q;Q^2)_oo` (Euler).

5. **Conclude.** `D1 = (1/2)[(-Q;Q^2)_oo + (Q;Q^2)_oo]`. This is the even part in `Q` of
   `(-Q;Q^2)_oo = sum_n Q^{n^2}/(Q^2;Q^2)_n`, namely `sum_m q^{2m^2}/(q)_{2m} = JS(q)`. []

**A by-product.** In the variables `j = L-2s`, `k = L+2s`, D1 becomes

    D1 = sum_{j,k>=0, j≡k (mod 4)} (-1)^{(k-j)/4} q^{(j^2+6jk+k^2)/16 + k/2} / ((q)_j (q)_k).

This is a signed partial Nahm sum on a coset mod 4, for the *indefinite* form `(j^2+6jk+k^2)/16`. Step 3 rewrites it
as the positive double sum `S`, which runs over even `a = 2n`, `b = 2k`.

## 4. Proof of D2

### 4.1 Reduction to one identity

Let `P = P1 + P3`. The exponent `l^2/2 + l + (rho-rho^2)/4` lies in `(1/2)Z`, so `P` is a series in `Q`. Replace
`Q` by `-Q`:

- `q^{l^2/2} = Q^{l^2}` picks up `(-1)^l`;
- `q^{(rho-rho^2)/4} = Q^{-C(rho,2)}` picks up `(-1)^{C(rho,2)}`, and `(-1)^{C(rho,2)} = (-1)^{floor(rho/2)}`
  (check residues mod 4).

So `P(-Q) = P1 - P3`: `P1` is the even part of `P` in `Q`, and `P3` is the odd part. The proof of P in
Sections 4.2–4.3 uses only `Q^2 = q`. Equivalently, it is an identity of formal Laurent series in `Q`. So it holds
for both square roots `Q` and `-Q`. Since `Q^{-1}/(q;q^2)_oo` goes to its negative under `Q -> -Q`, **D2 is
equivalent to the single identity**

    P = sum_{l>=0} (-1)^{l+1} q^{l^2/2+l} beta^(7)_l = q^{-1/2}/(q;q^2)_oo,
    beta^(7)_l = sum_{rho=-l-1}^{l} (-1)^rho q^{(rho-rho^2)/4} / ((q)_{l-rho} (q)_{l+rho+1}).

`chain_check.py` checks `P(-Q) = P1 - P3` numerically.

### 4.2 Finite identities

**(B2')** For `n >= 0`: `sum_rho (-1)^{rho+1} Q^{rho(rho+3)/2}[2n+1; n-rho] = (-1)^n Q^{n^2-1} (Q;Q^2)_{n+1}`.

Proof. Bailey inversion relative to `a = q`, applied to
`beta_j = (-1)^{j+1} q^{(j^2-1)/2}(Q;q)_{j+1}/(q)_{2j+1} = -Q^{-1}(1+Q)^{-1} (-1)^j q^{j^2/2}/((q,-q,-q^{3/2};q)_j)`.
The inner sum is

    V(n) = 2phi2(q^{-n}, q^{n+1}; -q, -q^{3/2}; q, q^{3/2}).

- **Evaluating V(n).** This is Andrews' q-analogue of Bailey's 2F1(1/2) sum: Andrews, Duke Math. J. 40 (1973),
  (1.9),

      sum_j (b)_j (q/b)_j c^j q^{C(j,2)}/((q^2;q^2)_j (c)_j) = (qc/b;q^2)_oo (bc;q^2)_oo/(c)_oo,

  at `b = q^{-n}` and `c = -q^{3/2}`, where `(q^2;q^2)_j = (q,-q;q)_j`. In Gasper–Rahman this is (II.10),
  `2phi2(b, q/b; c, -q; q, -c)`, with the same parameters. It gives
  - `V(2m) = q^{-m^2+m/2}(1+Q)/(1+q^{2m+1/2})`;
  - `V(2m+1) = q^{-m^2-m/2}(1+Q)/(1+q^{2m+3/2})`.
- **Independent check.** `certs.py`, (BS): an order-2 certificate proves
  `(1+q^{n+5/2})V(n+2) = q^{-n-1/2}(1+q^{n+1/2})V(n)` for all `n >= 0`, with initial values `V(0)` and `V(1)`. The
  closed forms satisfy this recurrence (symbolic). As for (G2), `G = R T` is supported on `1 <= j <= n+2`: it
  vanishes at `j = 0` (factor `y-1`) and for `j > n+2`, and the poles of `R` at `j = n+1, n+2` cancel zeros of `T`.
- **Result.** Inversion then gives, for all `r >= 0` (`r = 0` checked directly), `alpha_r = (c_r + c_{-1-r})/(1-q)` with `c_rho = (-1)^rho q^{(rho^2+3rho)/4}`,
  checked symbolically for `r` even and odd. Because the involution `rho -> -1-rho` fixes the kernel, this is
  (B2') divided by `(q)_{2n+1}`.
- **Earlier proof.** (B2') is also the `q -> 1/q` image of (B2), as derived in `proof_n567.md` §3.

**(LA')** For `n >= 0` and `-n-1 <= r <= n`:

    sum_j (-q)_j q^{C(j+1,2)}/((q)_{n-j}(q)_{j-r}(q)_{j+r+1}) = (-q)_n q^{C(r+1,2)}/((q)_{n-r}(q)_{n+r+1}).

This is the kernel summation of BIS (S2) at `a = q`, `rho_2 = -q`. Second proof (`certs.py`): the recurrence is
`(1-q^{n+1-r})(1-q^{n+2+r}) S(n+1) = (1+q^{n+1}) S(n)`, with certificate `R = q x (y-z)(qyz-1)/(z(qx-y))`, verified
symbolically. `G = R T` is supported on `max(r,-r-1)+1 <= j <= n+1`.

**Lemma B' (half Bailey step, a = q; BIS (S2)).** Let `(alpha_r)_{r in Z}` be arbitrary and
`beta_n = sum_{r=-n-1}^n alpha_r/((q)_{n-r}(q)_{n+r+1})`. Then

    sum_{j<=n} (-q)_j q^{C(j+1,2)} beta_j/(q)_{n-j} = (-q)_n sum_r q^{C(r+1,2)} alpha_r/((q)_{n-r}(q)_{n+r+1}).

Proof. Substitute and apply (LA'). []

**(F2)** Take `alpha_rho = (-1)^rho q^{(rho-rho^2)/4}`, so that `q^{C(rho+1,2)} alpha_rho = (-1)^rho q^{(rho^2+3rho)/4}`.
Lemma B' and (B2') give

    sum_{j<=n} (-q)_j q^{C(j+1,2)} beta^(7)_j/(q)_{n-j} = v_n := (-1)^{n+1} (-q)_n Q^{n^2-1} (Q;q)_{n+1}/(q)_{2n+1}.     (F2)

`finite_check.py` checks (F2) exactly for `n <= 60`. Inverting:

    (-q)_l q^{C(l+1,2)} beta^(7)_l = sum_{n<=l} (-1)^{l-n} q^{C(l-n,2)} v_n/(q)_{l-n}.

### 4.3 The infinite sum

1. **Substitute.** `q^{l^2/2+l-C(l+1,2)} = Q^l`, so

       P = sum_{n,m} (-1)^{n+1} Q^{n+m} q^{C(m,2)} v_n/((q)_m (-q)_{n+m}).

   This converges absolutely, since `|v_n| <= K |q|^{(n^2-1)/2}`. Regrouping by `n`:

       P = sum_n (-1)^{n+1} Q^n v_n/(-q)_n * sum_m q^{C(m,2)} Q^m/((q)_m (-q^{n+1})_m).

2. **Lemma C** with `w = -Q`, `c = -q^{n+1}`, and `(-q^{n+1})_oo = (-q)_oo/(-q)_n`:

       inner sum = (-Q)_oo (-q)_n/(-q)_oo * sum_k q^{C(k,2)+(n+1)k}/((q)_k (-Q)_k).

3. **Simplify.** `(-1)^{n+1} Q^n v_n = Q^{n^2+n-1}/((q)_n (-Q;q)_{n+1})`. The exponents combine to
   `Q^{(n+k)^2+(n+k)-1}`. With `x = -Q`, `(q)_n (-Q;q)_{n+1} = (x;x)_{2n+1}`, `(q)_k (-Q;q)_k = (x;x)_{2k}`, and
   `Q^{N^2+N} = x^{N^2+N}`. Hence

       P = Q^{-1} (-Q)_oo/(-q)_oo * T,     T = sum_{n,k} x^{(n+k)^2+(n+k)} / ((x;x)_{2n+1} (x;x)_{2k}).

4. **Evaluate T.** T sums `x^{((a+b)^2-1)/4}/((x)_a (x)_b)` over `a` odd and `b` even. For a fixed odd `a+b`, the
   summand is symmetric under `(a,b) -> (b,a)`, which swaps the parities of `a` and `b`. So T is half the sum over
   all `(a,b)` with `a+b` odd. Write `a = N+1+t`,
   `b = N-t` with `t in Z`; Cauchy's identity with `K = |2t+1|` gives

       T = (1/2) sum_{t in Z} x^{t^2+t}/(x;x)_oo = (q^2;q^2)_oo/((q;q^2)_oo (-Q;q)_oo (q;q)_oo).

   Here `x^{t^2+t} = q^{t(t+1)/2}`, Gauss gives `sum_{t>=0} q^{t(t+1)/2} = (q^2;q^2)_oo/(q;q^2)_oo`, and
   `(x;x)_oo = (-Q;q)_oo (q;q)_oo`.

5. **Conclude.** `P = Q^{-1}(q^2;q^2)_oo/((-q)_oo (q)_oo (q;q^2)_oo) = q^{-1/2}/(q;q^2)_oo`. []

## 5. Polynomial finitizations

The proofs above use finite identities in the inner index ((F1), (F2), (B1'), (B2'), (LA), (LA')). Each infinite
step is an absolutely convergent rearrangement, so no limit `M -> oo` of a polynomial finitization is needed.

For the record, I tried the direct finitization `G_M = sum_L q^{C(L+1,2)} [M;2L] B_L` of D1:

- It tends to D1 as `M -> oo`.
- At `q = 1`, `G_M(1) = sum_L C(M,2L) 2^L` (since `B_L(1) = 2^L`).
- No linear recurrence of order `<= 6` was found (`finitization_search.py`, mod-p nullspace). So I did not pursue an
  AvEH-style recurrence proof.

The method of Section 3 presumably also gives a computer-free route to AvEH's N = 1 identity through its Bailey
form, since the N = 1 pair is the *forward* half step from Slater's C(1). This is conjectured; I did not try it.

## 6. Files (in `scripts/nahm_family/n7/`; run each from that folder)

| file | purpose | output | time |
|---|---|---|---|
| `chain_check.py [NQ]` | D1, its indefinite `(j,k)` form, D2, `P(-Q) = P1 - P3`, and every intermediate series of Sections 3.2 and 4.3, as exact power series in `Q` (default `NQ = 240`; `600` means `q^300`) | `chain_check_output.txt` | 4 s at `NQ = 600` |
| `finite_check.py [N]` | (B1'), (B2'), (F1), (F2) and the single-sum formula (F1inv) for `B_L`, exactly for `n <= N` | `finite_check_output.txt` | 29 s at `N = 60` |
| `certs.py` | finds and **symbolically verifies** the certificates for (LA), (LA'), (G2), (BS); the closed forms of V; the Bailey-inversion `alpha`s for (B1'), (B2'); direct exact checks for `n < 9` | `certs_output.txt` | 255 s |
| `bailey_pair_scan.py` | factors `sum_s (-1)^s q^{as^2+bs}[2n;n+2s]`: `(3,+-1)` gives `(-q)_n`, `(1,1)` gives `q^{C(n,2)}(-q)_n`, `(5,-1)` and `(-1,1)` do not factor | `bailey_pair_scan_output.txt` | 1 s |
| `qlib.py` | Laurent-polynomial helpers (python-flint) | | |
| `literature_n7.md` (in `nahm_family/`) | literature search record | | |


The independent referee report is `referee_n7.md`; the referee's own scripts, the downloaded papers and the exploratory `finitization_search.py` (a negative result: no recurrence of order <= 6 for the finitization G_M) are not in the repository.
