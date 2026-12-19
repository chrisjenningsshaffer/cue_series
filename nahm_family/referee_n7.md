# Referee report: proofs of D1 and D2 (N = 7), `proof_n7.md`

Referee: an independent agent. All my code is in this folder and imports nothing of the author's. I read the
author's scripts only to extract the certificates being checked. I modified nothing outside this folder and
committed nothing.

## Verdict table

| # | item | verdict |
|---|---|---|
| 1 | Statements of D1 and D2 (index ranges, class-1/class-3 split) as used in `proof_n567.md` §5; that they imply the N = 7 theorem | **Correct.** I re-derived the integer part, the half part and the T-class rule for N = 7 by hand. Lemma 1 (each b separately), the Proposition and the decomposition `(q)_oo F_7 = (T0-T4) D1 + 2q^{9/16}(T1 P1 + T3 P3)` agree with the Nahm sums computed directly, to **q^500**. A control with the classes swapped fails. |
| 2 | Finite identities (B1'), (B2'), (LA), (LA'), (F1), (F2), the single-sum formula (F1inv), and the D2 inverse | **Correct.** All are exact for n <= 60. All four certificates satisfy (*) as rational-function identities, with term ratios computed by my own engine. Boundary terms: the true support of G was computed and (*) was checked pointwise at every j, boundaries included. Both Bailey inversions were recomputed. The instances of Andrews' q-Gauss and q-Bailey sums were checked against Andrews' 1973 paper. Minor issues only (m1, m2, m4). |
| 3 | Passage to infinite sums (absolute convergence, Lemma C, Gauss, Cauchy, JTP, Euler, final even part = JS) | **Correct.** Every rearrangement is absolutely convergent, by the bounds stated (one stated bound is weaker than the truth but still sufficient, m3). Each intermediate series was checked to **q^303**. |
| 4 | D2: P1 +- P3 under Q -> -Q; the a = q argument for P1 + P3 | **Correct.** One sentence should be added: the proof of P = Q^{-1}/(q;q^2)_oo uses only Q^2 = q, so it holds for both square roots (m5). |
| 5 | Independent numerics | **Pass.** D1, D2, P1, P3 and every intermediate series agree to q^303. The full theorem agrees to q^500. mpmath checks at complex q agree to 40 digits. |
| 6 | Literature and novelty | **Mostly correct; the novelty claim is plausible but provisional.** The Zagier passage is correctly reported. A modular F_7 does not contradict Zagier's list. The "half step" is the classical specialization rho_1 -> oo, rho_2 = -q^{1/2} (Bressoud–Ismail–Stanton). Inverse Bailey-lemma and inverse Bailey-lattice steps also exist in the literature (BIS Thm 2.2; Dousse–Jouhet–Konan). RESULTS should present the method as an application of known machinery. Lovejoy, *Bailey pairs and indefinite quadratic forms*, was "not reached" and should be checked before D1 is called new (m8). |

**Overall verdict: D1 and D2 are proved.** I found no mathematical error. Every step was re-derived by hand
and re-checked by independent code. Combined with Lemma 1, the Proposition (both re-checked here for N = 7) and the
theta identity `theta7.py`, this proves the N = 7 theorem:

    (q)_oo F_7 = phi(-q^{1/7}) JS(q) + 2 q^{1/7}(q^{8/7};q^{8/7})_oo(-q,-q^{1/7};q^{8/7})_oo/(q;q^2)_oo
               = [(-q^{1/2};q)_oo phi(q^{1/14}) + (q^{1/2};q)_oo phi(-q^{1/14})]/2.

One caveat: I did not re-audit the valence-formula bound of `theta7.py` on Gamma_1(224). I checked its identity
numerically to q^500 (see item 1). Everything else in the N = 7 chain is now independently refereed.

Required fixes are all minor (m1–m8 below). None affects correctness.

---

## 1. Statements of D1 and D2, and the N = 7 theorem

**By hand.** I specialized the Proposition of `proof_n567.md` §2 to N = 7, with `K_7(L,r) = (-1)^{L+r} q^{L^2/2 - r^2/4}/((q)_{L-r}(q)_{L+r})`
and `c = 4L + 10r`.

- **Integer part (Lambda_0).** For odd r, `c ≡ 4L + 2r ≡ 2, 6 (mod 8)`, so `T_c - T_{c+4} = T_2 - T_6 = 0`. For `r = 2s`,
  `T_c - T_{c+4} = (-1)^{L+s}(T_0 - T_4)`. The weight is
  `(-1)^L q^{L^2/2 - s^2} · q^{(L+2s)/2} · (-1)^{L+s} = (-1)^s q^{C(L+1,2) - s^2 + s}`. This is exactly D1, with `L >= 0`,
  `|2s| <= L` (from `L +- 2s >= 0`).
- **Half part (Lambda_1).** With `L = l + 1/2` and `r = rho + 1/2`, the conditions `L +- r in Z_{>=0}` give `l >= 0` and
  `-l-1 <= rho <= l`. The sign is `(-1)^{l+rho+1}`. The exponent is
  `L^2/2 - r^2/4 + (L+r)/2 = l^2/2 + l + (rho - rho^2)/4 + 9/16`. The T-index is `c = 4l + 10 rho + 7`.
  - For `rho = 2a`, `c ≡ 4(l+a) - 1`.
  - For `rho = 2a+1`, `c ≡ 4(l+a) + 1 (mod 8)`.
  - Using `T_m = T_{-m}`, this gives T_1 when `l + floor(rho/2)` is even and T_3 when it is odd.

  This is exactly the class-1/class-3 split and the factor `2q^{9/16}` of §5.
- **Plugging in D1 and D2.** With `D1 = JS`, `P1 = 0` and `P3 = q^{-1/2}/(q;q^2)_oo`, the right side becomes
  `phi(-q^{1/7}) JS + 2 q^{1/16} T_3/(q;q^2)_oo`. Here:
  - `T_0 - T_4 = sum_nu (-1)^nu q^{nu^2/7}`;
  - by the triple product with base `q^{8/7}`, `q^{1/16} T_3 = q^{1/7} sum_k q^{(4k^2+3k)/7} = q^{1/7}(q^{8/7};q^{8/7})(-q;q^{8/7})(-q^{1/7};q^{8/7})`.

  So D1 and D2 give the first line of the Theorem exactly. The second line is `theta7.py`.
- **Convergence in Lemma 1 at N = 7.** `det M = 6/7 - 1 < 0`, so M is indefinite. Minimizing over n1 leaves
  `(1/16)(j^2+k^2) + (3/8)jk`, which is positive on `j, k >= 0`. Positivity on the cone `C` holds and the triple series converges
  absolutely, as claimed.

**Numerically** (`r1_decomposition.py`, series in `z = q^{1/112}`, everything computed from the definitions):

- Lemma 1 at N = 7 holds for each `b in {(0,0),(1,0),(1,1)}` separately, to q^500.
- The decomposition holds to q^500.
- With the T_1/T_3 classes swapped, the identity fails (control).
- D1 = JS, P1 = 0 and P3 = q^{-1/2}/(q;q^2)_oo hold to q^500.
- Both product forms of the unary thetas hold.
- `(q)_oo F_7` equals the first line and the theta form of the second line to q^500. There are 1997 nonzero
  coefficients, the largest about 4.8e15, so the comparison is not vacuous.
- `r5_numeric.py` also checks the Theorem at complex `q = 0.3+0.25i` directly from the Nahm sums.

**Verdict: correct.** The statements in RESULTS (§1 index ranges and classes) match `proof_n567.md` §5 and `verify7.py`.

## 2. The finite identities

### Exact checks (`r2_finite.py`, exact Laurent polynomials in Q via python-flint, n <= 60)

Each identity is multiplied by an explicit common denominator, and the divisions are asserted exact. The following
hold for all n <= 60:

- (B1') and (B2');
- (LA) for all `|r| <= n+1` and (LA') for all `-n-2 <= r <= n+1` (outside the range both sides vanish);
- (F1) and (F2);
- the single-sum formula (F1inv) for `B_L`, `L <= 60`;
- the inverse of (F2) used in RESULTS §4.2.

### Bailey inversion

The inversion formula is `alpha_n = (1 - a q^{2n}) sum_j (aq)_{n+j-1} (-1)^{n-j} q^{C(n-j,2)} beta_j/(q)_{n-j}`. I
re-derived by hand that it turns into the 2phi2's of RESULTS:

- **a = 1.** `(q)_{n+j-1} = (q)_{n-1}(q^n)_j`, `1/(q)_{n-j} = (q^{-n})_j(-1)^j q^{nj-C(j,2)}/(q)_n` and
  `C(n-j,2) - C(n,2) + nj - C(j,2) = j` give `alpha_n = (1+q^n)(-1)^n q^{C(n,2)} S(n)`.
- **a = q.** The same computation gives `alpha_n = (1-q^{2n+1})/(1-q) (-1)^n q^{C(n,2)} (-Q^{-1}(1+Q)^{-1}) V(n)`, and the
  rewriting of beta_j as `-Q^{-1}(1+Q)^{-1}(-1)^j q^{j^2/2}/(q,-q,-q^{3/2})_j` is right.

`r2_finite.py` then checks exactly, for 1 <= n <= 30 (a = 1) and 0 <= n <= 30 (a = q):

- (a) alpha computed from beta by the inversion formula equals the claimed closed form:
  - `(-1)^m q^{m^2}(q^m+q^{-m})` at `n = 2m`, and 0 at odd n;
  - `(c_r + c_{-1-r})/(1-q)`;
- (b) it equals the 2phi2 rewriting;
- (c) the closed forms of S(n) and V(n) hold by direct summation.

**Folding.** The folding of the bilateral `alpha_{2s} = (-1)^s q^{s^2+s}` into the unilateral `alpha_{2m}`, and of `c_rho`
under `rho -> -1-rho`, is right.

**m1.** The formula `alpha_n = (1+q^n)(-1)^n q^{C(n,2)} S(n)` holds only for `n >= 1`. At n = 0 it gives 2, but
`alpha_0 = beta_0 = 1`. The claimed closed form has `alpha_0 = 1`, so nothing breaks, but RESULTS §3.1 should say `n >= 1`.

### The Andrews summations

I could not find a copy of Gasper–Rahman. I checked the two instances against the original source,
G. E. Andrews, *On the q-analog of Kummer's theorem and applications*, Duke Math. J. 40 (1973) 525–528, copied
from a local article collection. I read the page image (p. 526):

- **(1.8)** `sum (a)_n(b)_n q^{n(n+1)/2}/((q)_n(qab;q^2)_n) = (-q;q)_oo(aq;q^2)_oo(bq;q^2)_oo/(qab;q^2)_oo`. Here
  `(-q;q)_oo = 1/(q;q^2)_oo`. At `a = q^{-n}`, `b = q^n` this is S(n), with right side
  `(q^{1-n};q^2)_oo(q^{1+n};q^2)_oo/(q;q^2)^2_oo`. That is 0 for odd n and `(-1)^m q^{-m^2}` for `n = 2m` (my hand computation).
- **(1.9)** `sum (b)_n(q/b)_n c^n q^{n(n-1)/2}/((q^2;q^2)_n(c)_n) = (qc/b;q^2)_oo(bc;q^2)_oo/(c)_oo`. At `b = q^{-n}`,
  `c = -q^{3/2}` this is V(n). I re-derived `V(2m) = q^{-m^2+m/2}(1+Q)/(1+q^{2m+1/2})`, and the odd case likewise.

`r5_numeric.py` confirms (1.8) and (1.9) non-terminating, at random complex parameters, to 40 digits.

**m4.** The labels "(II.11)" and "(II.10)" agree with my recollection of Gasper–Rahman, which writes (II.11) with
`a^2, b^2`. I did not check them against the book. Citing Andrews (1973), (1.8)–(1.9), in addition would be safer.

### Certificates (`r3_certs.py`)

**(1) The rational identity.** I wrote a small term engine. A term is `sign · w^{E(n,j,r)} · prod (c w^e; q)_{L}^{+-1}`,
with `q = w^2` and each L linear. The engine computes `T(n+i,j)/T(n,j)` and `T(n,j+1)/T(n,j)` itself. For G2 and BS the terms were
first rewritten with `(q^{-n})_j = (-1)^j q^{C(j,2)-nj}(q)_n/(q)_{n-j}`, `(q^n)_j = (q)_{n+j-1}/(q)_{n-1}` and
`(q^{n+1})_j = (q)_{n+j}/(q)_n`. For each of (LA), (LA'), (G2) and (BS), `(*)/T(n,j)` cancels to 0 in sympy, with the
author's R and recurrence coefficients.

**(2) The true support of G.** I wrote G = R·T as a proper term G_c, and the engine checks `G_c/T == R` symbolically:

| identity | G_c |
|---|---|
| (LA) | `-q^{n+1-j}(-Q)_j Q^{j^2}/((q)_{n+1-j}(q)_{j-1-r}(q)_{j-1+r})`, supported on `|r|+1 <= j <= n+1` (as RESULTS says) |
| (LA') | `-q^{n+1-j}(-q)_j q^{C(j+1,2)}/((q)_{n+1-j}(q)_{j-1-r}(q)_{j+r})` |
| (G2) | `(1-q^{2n+2})`-type factor × `(-1)^j q^{...}(q)_{n+j-1}/((q)_{n+2-j}(q)_{j-1}(q;q^2)_{j-1})`, supported on `1 <= j <= n+2` |
| (BS) | similar, supported on `1 <= j <= n+2` |

In every case the poles of R at `j = n+1, n+2` cancel zeros of T. G_c is not zero there, so finite support of T alone
would not justify the telescoping. G_c does vanish at `j = 0` (or `j <= |r|`) and for `j > n+2`.

**(3) Pointwise check.** (*) was checked at every integer j in a window strictly containing the supports, including the
points where T vanishes but G does not. This is exact (sympy) for n <= 5 (LA, LA') or n <= 7 (G2, BS), and mod
2^61-1 at a random w for n <= 30. In total there are about 153,000 points, all passing.

**By hand.** I also checked the upper-boundary instance of (LA) for general n. At j = n+1, (*) reads
`A_1 T(n+1,n+1) = -G_c(n,n+1)`, which is the identity
`(1-q^{n+1-r})(1-q^{n+1+r})/((q)_{n+1-r}(q)_{n+1+r}) = 1/((q)_{n-r}(q)_{n+r})`.

**(4) Closed forms.** The closed forms of S and V satisfy the two recurrences (symbolic). With the initial values, which
hold by direct summation (`r2_finite.py`), this proves S(n) and V(n) for all n.

**m2.** The G2 certificate has the factor `1/(x-1)`, and the rewriting of `(q^n)_j` needs `n >= 1`. So the
certificate proves the recurrence only for `n >= 1`, and S(2) must be checked directly. It is true and is checked in
`certs.py` (n < 9) and here. RESULTS states the initial values as "S(0) = 1, S(1) = 0", which is not quite enough.
It should list S(0), S(1), S(2), or note that the n = 0 step is checked directly. In any case S(n) is also the
Andrews (1.8) instance, so this is presentation only.

**Remark.** (LA) and (LA') are the kernel identities of the classical Bailey lemma with `rho_1 -> oo` and
`rho_2 = -sqrt(aq)` (a = 1, q). They can be cited (e.g. Andrews 1984; Bressoud–Ismail–Stanton (S3)), so the
certificates are a second proof.

### Lemmas B, B', (F1), (F2) and the inverses

These are correct.

- Swapping the two finite sums is legitimate, because the kernel vanishes off the stated ranges.
- In (F1), `Q^{(2s)^2} alpha_{2s} = (-1)^s q^{s^2+s}`.
- In (F2), `q^{C(rho+1,2)} alpha_rho = (-1)^rho q^{(rho^2+3rho)/4} = (-1)^rho Q^{rho(rho+3)/2}`.
- In (F2), `(B2')/(q)_{2n+1}` carries an overall minus sign, which RESULTS accounts for in `v_n`.
- The inverse of the lower-triangular matrix `(1/(q)_{n-j})` is `((-1)^{n-j} q^{C(n-j,2)}/(q)_{n-j})`, as stated.

**Verdict: correct**, with minor issues m1, m2 and m4.

## 3. The passage to infinite sums

I re-derived every step of RESULTS §3.2 by hand and checked every intermediate series (`r4_chain.py`, exact series in Q,
to Q^606 = q^303).

**Absolute convergence.**

- **D1 itself.** `C(L+1,2) - s^2 + s >= L^2/4` for `|2s| <= L`. RESULTS states `>= L^2/4 - L/2`, which is weaker but sufficient (**m3**).
- **D2 itself.** The exponent is `>= l^2/4 + l/4 - 1/2`, as stated.
- **The (n,m) double sums.** The bounds `|u_n| <= K'|q|^{C(n,2)}`, `|v_n| <= K|q|^{(n^2-1)/2}` and
  `|(-Q)_k|, |(-q)_k| >= (|Q|;|q|)_oo` hold. So the terms are `O(|Q|^{n+m}|q|^{C(n,2)+C(m,2)})`, and grouping by L, by n,
  or by m is legitimate. I checked numerically that all three groupings give D1.
- **After Lemma C.** The (n,k) sums have exponents `(n+k)^2` and `(n+k)^2+(n+k)-1` in Q, so they converge absolutely too.
- **Half-integer powers.** Every series is a power series in a fixed `Q` with `Q^2 = q`, `|Q| < 1`. No step depends
  on which root is chosen.

**Lemma C.** The proof is right. The double series
`sum (-1)^{m+k} q^{C(m,2)+C(k,2)+mk} w^m c^k/((q)_m(q)_k)` converges absolutely for all w, c and is symmetric. The
hypotheses `(c)_m, (w)_m != 0` hold for `c = -Qq^n`, `w = Q` and `c = -q^{n+1}`, `w = -Q`.

- Checked as series for n = 0..7 in both applications.
- Checked at random complex c, w, q to 40 digits.

**Simplifications.** The following hold, by hand and as series:

- `(q)_{2n} = (q)_n(-q)_n(Q)_n(-Q)_n`;
- `Q^n u_n = Q^{n^2}/((q)_n(Q;q)_n)`;
- `(q)_n(Q;q)_n = (Q;Q)_{2n}`;
- `(-1)^{n+1}Q^n v_n = Q^{n^2+n-1}/((q)_n(-Q;q)_{n+1})`;
- `(x;x)_{2n+1} = (q)_n(-Q;q)_{n+1}` and `(x;x)_{2k} = (q)_k(-Q;q)_k` for `x = -Q`.

**Evaluation of S.**

- The parity split `(1+(-1)^a)/2` on `a ≡ b (mod 2)` is right.
- **First sum.** `a = N+t`, `b = N-t`, `N = m+|t|` give `Q^{N^2} = Q^{m^2+2|t|m} Q^{t^2}`. Cauchy's identity with
  `K = 2|t|` then applies. It is the `a, b -> oo` limit of q-Gauss with `c = x^{K+1}`, divided by `(x)_K`. The triple
  product gives `(-Q;Q^2)^2/(Q;Q^2)`.
- **Second sum.** Gauss's `sum (-1)^a[2N;a] = (Q;Q^2)_N` and Euler give `(-Q;Q^2)_oo`.

Each of the identities above (Cauchy, triple product, Gauss, Euler), each half of S, and S itself are checked as series. The conclusion
`D1 = ½[(-Q;Q^2)_oo + (Q;Q^2)_oo]` equals the even part of `sum Q^{n^2}/(Q^2;Q^2)_n`, which is `sum q^{2m^2}/(q)_{2m} = JS`.

**Evaluation of T (D2).**

- For fixed odd `a+b`, the summand is symmetric under `(a,b) -> (b,a)`, which swaps the parities. RESULTS' wording
  "the map a -> a+b-a" is garbled (**m6**).
- With `a = N+1+t` and `b = N-t`, I checked both signs of t. The result is `x^{m^2+m|2t+1|} x^{t^2+t}`, so Cauchy applies
  with `K = |2t+1|`.
- `x^{t^2+t} = q^{t(t+1)/2}`, and `sum_{t in Z} = 2 sum_{t>=0}`. The final product algebra gives `P = Q^{-1}/(q;q^2)_oo`.

All of this is checked as series.

**Verdict: correct** (minor m3, m6).

## 4. D2

- **Q -> -Q.** The exponent in Q is `l^2 + 2l - C(rho,2)`, so the sign is `(-1)^{l + C(rho,2)}`.
  `(-1)^{C(rho,2)} = (-1)^{floor(rho/2)}`, because both have period 4 (`C(rho+4,2) - C(rho,2) = 4rho+6`) and agree on
  rho = 0..3. So P1 is even in Q and P3 is odd, and `P(-Q) = P1 - P3` (also checked as series).
- **The a = q argument.** Lemma B', (LA') and (F2) are right.
  - The bilateral kernel is `1/((q)_{n-r}(q)_{n+r+1}) = 1/((1-q)(q)_{n-r}(q^2;q)_{n+r})`.
  - The weight `q^{C(r+1,2)}` is invariant under `r -> -1-r`.
  - `rho_1 -> oo`, `rho_2 = -q` is the standard step `rho_2 = -sqrt(aq)` at a = q.
  - The sign bookkeeping `(-1)^{l+1}(-1)^{l-n} = (-1)^{n+1}` in step 1 is right.

**m5.** RESULTS should say explicitly that the proof of `P = Q^{-1}/(q;q^2)_oo` uses only `Q^2 = q`, so it holds
for both square roots. That is what makes "P(-Q) = P1 - P3" give P1 = 0 and P3 = the target. Equivalently, it is an
identity of formal Laurent series in Q, whose even and odd parts are P1 and P3. `r5_numeric.py` checks both branches
at three values of q.

**Verdict: correct.**

## 5. Independent numerics

| check | script | range | result |
|---|---|---|---|
| Lemma 1 (N=7, each b), the Proposition / decomposition, D1, D2, unary theta products, both lines of the Theorem | `r1_decomposition.py 500` | to q^500, exponents in q^{1/112} | all pass |
| finite identities, Bailey inversions, S(n), V(n) closed forms | `r2_finite.py 60` | n <= 60 (inversions n <= 30), exact | all pass |
| certificates (symbolic), true support of G, pointwise (*), recurrences vs closed forms | `r3_certs.py` | symbolic; pointwise n <= 30 | all pass |
| D1, D2, P1, P3, P(-Q) = P1 - P3, and every intermediate series of RESULTS §3.2, §4.3 (about 30 checks) | `r4_chain.py 610` | to q^303 | all pass |
| Andrews (1.8), (1.9) non-terminating; Lemma C; D1, P1, P3 at complex q on both branches; Theorem at complex q from the Nahm sums | `r5_numeric.py` | 40 digits | all pass |

## 6. Literature and novelty

**Zagier.** I read the passage myself (in a local copy of Zagier's paper).

- `[[8,3],[3,2]]` is among the 22 individual rank-two matrices with `L(xi_A)/L(1) in Q` (value 3/2). Zagier lists them
  "and their inverses".
- It is not in the sublist where all solutions are torsion. Of the others Zagier says "for the others we never find any" B, C
  with `f_{A,B,C}` modular.
- `[[8,3],[3,2]]^{-1} = (1/7)[[2,-3],[-3,8]]`, which with the coordinates swapped is `A_{1/7}`.

So LITERATURE.md reports this correctly.

**No contradiction with Zagier.** Zagier's statement, like Nahm's conjecture, is about *individual* sums
`f_{A,B,C}`. F_7 is a linear combination of three such sums, with `b = (0,0), (1,0), (1,1)` and a common C. A
combination can be modular when no summand is. Andrews–van Ekeren–Heluani already show this for `[[8,3],[3,2]]`: their
character is `f_{A,(0,0)} - q f_{A,(4,2)}`, a difference of two Nahm sums. The N = 7 result is the same
phenomenon for the inverse matrix. It fits Storzer's weaker Guess 6.3.2 and the expected Zagier duality
`A <-> A^{-1}`, which matches the `q -> 1/q` duality N <-> 8-N. So a modular F_7 is consistent with Zagier's list. It
confirms that the list says nothing about combinations.

**The "half step" and its inversion are known techniques.**

- The specialization `rho_1 -> oo`, `rho_2 = -q^{1/2}` (and `rho_2 = -sqrt(aq)`) is classical. See
  Bressoud–Ismail–Stanton, *Change of base in Bailey pairs* (Ramanujan J. 4 (2000)), §2 (S3), in
  Bressoud–Ismail–Stanton.
- Running a Bailey-lemma step backwards is also known. BIS Theorem 2.2 is the inverse of their Theorem 2.1, and
  Dousse–Jouhet–Konan (arXiv:2307.02346) treat "the inverses of Bailey lattices of Lovejoy". See also the inverse Bailey
  transform in Warnaar, *50 years of Bailey's lemma*.
- What appears new is the application: the D1 pair is the half-step preimage of Slater's C(5) pair. Its use with a
  1phi1 symmetry turns the indefinite double sum into a positive one. I found nothing that does this, but my search
  was limited (a few web searches plus the author's local corpus).

**m8.** Two things are needed before calling D1 and D2 "new" in a paper:

1. Cite the classical half step and the existing inverse Bailey lemmas, so the method is not presented as new.
2. Check Lovejoy, *Bailey pairs and indefinite quadratic forms* (J. Math. Anal. Appl. 2004), and Andrews' Hecke-type
   / indefinite-form Bailey-pair papers. LITERATURE.md marks Lovejoy's paper as "not reached". D1 is an
   indefinite-form double sum of exactly the kind such papers produce. Note also that the "by-product" sentence omits part of
   the form. In the variables `j = L-2s`, `k = L+2s`, the exponent is `(j^2+6jk+k^2)/16 + k/2`, on `j ≡ k (mod 4)` with sign
   `(-1)^{(k-j)/4}`. RESULTS omits the linear term and the congruence.

**Other checks.**

- The Bressoud-polynomial identification `B_L = G(L,L;-1,0;2)` is right (put `s = -j`).
- The evaluation of S is elementary, a parity-restricted Durfee/Cauchy double sum. It may be known in some form, but
  it is not needed for novelty.
- The arXiv references with 26xx ids exist with the stated titles. I did not re-verify the subagent's
  claims about their contents, for example that Hakimoglu-Brown's classification omits both matrices.

## Required fixes

**Errors:** none found.

**Minor issues:**

- **m1.** RESULTS §3.1: `alpha_n = (1+q^n)(-1)^n q^{C(n,2)} S(n)` holds for `n >= 1` only (it gives 2 at n = 0, while
  `alpha_0 = 1`). Say so.
- **m2.** RESULTS §3.1 / `certs.py`: the G2 certificate (factor `1/(x-1)`, rewriting of `(q^n)_j`) proves the recurrence
  only for `n >= 1`. List S(2) among the initial values, or note that the n = 0 step is checked directly. The same
  remark applies to stating that the boundary terms vanish: for all four certificates G has poles of R cancelled by zeros
  of T, and its support extends one or two steps beyond T's. RESULTS states this for (LA). It should do so for G2 and BS
  too, giving supports `1 <= j <= n+2`.
- **m3.** RESULTS §1: the D1 exponent bound can be stated sharply as `>= L^2/4`. As stated, `>= L^2/4 - L/2` is true but weaker.
- **m4.** Cite Andrews, Duke Math. J. 40 (1973), (1.8) and (1.9), alongside Gasper–Rahman (II.11) and (II.10), and state
  the parameter matching for (II.11), which is written with `a^2, b^2`.
- **m5.** RESULTS §4.1: state that the evaluation of P is valid for either square root Q (or work with formal Laurent
  series in Q). That is what makes "D2 is equivalent to the single identity" rigorous.
- **m6.** RESULTS §4.3 step 4: replace "the map a -> a+b-a swaps parities" with "(a,b) -> (b,a) swaps the parities of a and b".
- **m7.** Bookkeeping: `proof_n567.md` (Results, §5 "proved conditionally", "Why the method stalls") and `NAHM_FAMILY.md` (the N = 7
  row "reduced to two double-sum identities, verified to q^30") are now out of date. Update them once accepted, citing
  RESULTS and this report.
- **m8.** Literature: cite the classical half step (BIS (S3)) and the inverse Bailey lemmas and lattices (BIS Thm 2.2;
  Dousse–Jouhet–Konan). Check Lovejoy, *Bailey pairs and indefinite quadratic forms*, before claiming D1 is new. Give the
  indefinite-form rewrite of D1 with its linear term and congruence.

## Files

The referee's scripts are not in the repository; this table records what they checked.

| file | purpose | output |
|---|---|---|
| `rlib.py` | my helpers: series in a fractional power of q by residue class; Laurent polynomials (python-flint) | |
| `r1_decomposition.py [M]` | Nahm sums from scratch; Lemma 1 at N = 7 for each b; the Proposition decomposition; D1, D2; unary theta products; both lines of the Theorem (run with M = 500) | `r1_decomposition_output.txt` |
| `r2_finite.py [N]` | exact (B1'), (B2'), (LA), (LA'), (F1), (F1inv), (F2), (F2inv); both Bailey inversions; S(n), V(n) (run with N = 60) | `r2_finite_output.txt` |
| `r3_certs.py` | my term engine; symbolic certificate identities; proper-term form and support of G; pointwise (*) incl. boundaries; recurrences vs closed forms | `r3_certs_output.txt` |
| `r4_chain.py [NQ]` | every intermediate series of RESULTS §3.2, §4.1, §4.3 and the classical identities used (run with NQ = 610, i.e. q^303) | `r4_chain_output.txt` |
| `r5_numeric.py` | mpmath: Andrews (1.8), (1.9); Lemma C; D1, D2 at complex q on both branches; Theorem from the Nahm sums at complex q | `r5_numeric_output.txt` |
