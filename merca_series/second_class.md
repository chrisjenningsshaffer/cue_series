# The second class of Krattenthaler–Merca–Radu identities

*Note (on committing): local copies of papers (`refs/`, `lit_dl/`, `cites/`), and the referee's own scripts and outputs, are not in the repository. Paths below that point to them are kept as a record of where each check was made.*

Started 2026-12-19. Labels: **[P]** proved (by an argument given here, or by an exact finite
computation whose method is stated), **[N]** checked numerically, **[C]** conjectured.
"KMR" means Krattenthaler–Merca–Radu, PROMS 373 (2021), arXiv:1912.04658 (the KMR text extract).

## Status

Revised after the referee report (`referee_second_class.md`, 2026-12-19). The computations stand, and
were reproduced independently by the referee. Some conclusions were overstated; they are corrected
below.

- **Among KMR's 38 theorems, exactly 1–10 have four theta products. [P]** No theorem among 11–38
  does (§1.1). This is a statement about KMR's list. It is not a classification of the second class.
- **Structure. [P]** In all ten, the sign pattern is a *genus-type character*: a product of local
  signs of u = S/b, namely ε_p(u) = ±1 according as u ≡ ±1 (mod p^v), one for each prime power
  p^v ∥ K, together with 2-adic characters (§1.3).
  - K = 840 = 8·3·5·7 uses the *totally odd* character χ_{−4}·ε_3·ε_5·ε_7.
  - Its q → −q image (sign period 4h) uses χ_{−8}·ε_3·ε_5·ε_7.
  - K = 240 = 16·3·5 uses ε_3·ε_5. Its q → −q image uses t_16·ε_3·ε_5.
  - KMR's first quintuple step pairs the two roots that differ only at the prime 3 (§1.2, §1.4).
  - That this pairing is the only one that works is a numerical observation [N].
  - "The final Weierstraß step removes one of the two remaining local doublings" is an
    interpretation, not a checked statement.
- **Transfer theorem. [P]** Whether a sign pattern gives a product depends only on K and on the
  pattern as a function of u = S/b, not on the class b. The products for different b are related
  by the substitution g ↦ bg in the residues of the product (§1.5, now with the gaps closed). So
  the six 840 theorems are one theorem, and the four 240 theorems are another.
- **Exact necessary criterion. [P]** F can be a product only if its theta series has no zeros in H,
  i.e. only if ρ := 24·(mean cusp order over Γ(N0)) equals 1. For pure-tensor patterns, ρ is
  computed exactly from local data (§2.3; the 2-adic local part in exact cyclotomic arithmetic).
- **Search.** Two methods, each over a **restricted space** (§2.1).
  - *Excluded from both:* sign periods other than 2h (and 4h for K ≤ 2000), although KMR's t(n)
    allow any multiple of h; and sums mixing square classes, as in KMR 14, 15, 17, 20.
  - *Excluded from the DFS:* products with some |e_n| > 6 (12 for K ≤ 3000).
  - *Products of KMR type exist outside the space:* the referee found first-class products of least
    sign period 8h at K = 120, 60, 30.
  1. **DFS.** A depth-first search with exact pruning over all even ±1 sign patterns.
     - It covers every modulus K ≤ 20000, and K = 24P for P ≤ 5000 (K ≤ 120000).
     - Sign period 2h; also 4h for K ≤ 2000.
     - Product exponents |e_n| ≤ 6; ≤ 12 for K ≤ 3000.
  2. **Criterion.** The bound-free exact cusp criterion, applied to **pure-tensor patterns at sign
     period 2h** only.
     - Every K ≤ 12000 with ≥ 4 theta products (8 K with a large 2-power skipped).
     - K = 24pr for all primes 5 ≤ p < r ≤ 200.
- **Result: a conditional finite computation. [P]** Within these spaces, the second-class product
  identities are exactly:
  - KMR 1–10, for all classes b;
  - their q → −q images: 4 at K = 240 (sign period 2h) and 6 at K = 840 (sign period 4h);
  - the 2-adic rescalings K = 210 and 420 of K = 840.

  There is nothing with 8 or more theta products in these spaces. Run times are in §2.4.
  The referee's searches at sign periods 3h, 5h, 6h, 8h, 12h and 16h (limited ranges, §2.1) found
  no further second-class identity. **That the second class is sporadic is conjectured [C]**, not
  proved.
- **Explanation: a heuristic [C].** Only the individual ρ values are proved [P].
  - With one local doubling (first class), the cusps of "∞-type" at the big prime supply, in a
    probabilistic model, asymptotically exactly the required order (c_1 = 1). This matches the
    existence of quintuple-type identities for every prime.
  - With two doublings (second class), the model gives c_2 = 23/54 ≈ 0.426. So one expects
    ρ ≈ c_2 + O(1/p + 1/r) < 1, except for very small primes. Neither this error term nor the
    model is proved.
  - Proved in range: ρ = 1 only for 840 and 240. Every other K = 24pr with p < r ≤ 200 has
    ρ ≤ 2/3, with maximum 2/3 at 1848 = 24·7·11. Every non-product pure tensor at period 2h with
    n_θ = 4 and K ≤ 12000 also has ρ ≤ 2/3 (§4).
- **No new identities.** The searches surface identities not *listed* by KMR, but each is an
  immediate rewriting (§3):
  - the q → −q images of KMR 1–10 (KMR's theorems with q replaced by −q);
  - the first-class "type B" and K = 3·2^a (a ≥ 5) identities, which are the quintuple product
    identity at z = ±q^c, q → q^N;
  - some first-class patterns at sign period 4h for odd K.

  Our valence-formula proofs of these are confirmations, not needed for their truth (except for the
  odd-K 4h patterns, whose relation to classical identities we did not work out).
- **Literature.**
  - KMR themselves report (§1) that computer searches for further second-class formulae failed;
    our computation quantifies that remark.
  - No overlap: Ballantine–Feigon, *Truncated theta series related to the Jacobi triple product
    identity*, Discrete Math. 348 (2025) 114319 (arXiv:2401.04019), has a parametric pure-JTP family
    and combinatorial proofs.
  - No overlap: Hong–Zhang, *Proof of the Ballantine–Merca conjecture and theta function identities
    modulo 2*, Proc. AMS 153 (2025) 451–458 (arXiv:2101.09846), classifies unsigned series modulo 2.
  - Neither treats the second class.

## 0. Setting and normalisations

A KMR series is

  F_{K,b,ψ}(q) = Σ_{S>0, S² ≡ b² (mod K)} ψ(S) q^{(S²−b²)/K},

where b is the least positive root of its class, and ψ is a ±1 sign pattern. KMR's "P" is our K
(840, 240, 15, 120, …). KMR's t(n) periodic in n means ψ periodic in S.

- **Coprimality. [P]** Suppose p | gcd(b, K). Then every root is divisible by p. If p² | K, then
  F_{K,b} = F_{K/p², b/p}. If p ∥ K, then F_{K,b}(q) = F_{K/p, b/p}(q^p). Example: the 840-type hits
  at K = 9240 with 11 | b are F_840(q^{11}). So we assume gcd(b, K) = 1.
- **Roots. [P]** The roots form the coset bU, where U = {u mod K : u² ≡ 1}. Let h be the period of
  U. Sign patterns are taken even, ψ(−S) = ψ(S), with period H = 2h (or 4h in the extended run).
  - Restriction to even patterns. A non-even pattern makes F the sum of a theta series and a
    partial (false) theta series. That is not modular, but a periodic product need not be modular
    a priori, so this remark is **not a proof**. The restriction was checked empirically: the
    referee searched all ±1 patterns, even or not, for K ≤ 600 at H = 2h, and found no non-even
    product (`referee/r3_noneven.out`).
  - KMR's 840 patterns have period 2h = 420, with ψ(S+h) = −ψ(S). The 240 patterns have period
    h = 120.
- **2-adic rescaling. [P]** If v_2(K) ∈ {1, 2}, then F_K(q) = F_{2^{3−v}K}(q^{2^{3−v}}), because the
  root set is the same. For example, K = 210 and 420 are 840 at q⁴ and q².
- **q → −q. [P]** F(−q) is the KMR series with signs ψ(S)(−1)^{(S²−b²)/K}. For K = 240 this
  pattern still has period 2h. For K = 840 it has period 4h.
- **Number of theta products. [P]** The triple product turns F into a sum of n_θ = (#roots mod
  h)/2 bilateral theta products:
  - n_θ = 2^{ω−1} if v_2(K) ≤ 3 and ω ≥ 1;
  - n_θ = 2^{ω} if v_2(K) ≥ 4;
  - n_θ = 1 for K = 2, 4, 8 (ω = 0, v_2 ≤ 3);
  - here ω is the number of odd primes dividing K. With these cases, the formula agrees with
    direct counting for 2 ≤ K < 5000. (The referee noted that the original statement failed for
    K = 2, 4, 8.)

  So n_θ = 1, 2 and 4 are the pure-JTP class, the first class and the second class. For example:
  - n_θ(840) = 2^{3−1} = 4 and n_θ(240) = 2^2 = 4;
  - the first class has K = 24P (P prime power ≥ 5), K = 3P, or K = 48.

## 1. Structure found

### 1.1 Which KMR theorems are second class [P]

Count the roots for each theorem.

| class | KMR theorems | K and n_θ |
|---|---|---|
| second (4 thetas) | 1–6 | K = 840, n_θ = 4 |
| second (4 thetas) | 7–10 | K = 240, n_θ = 4 |
| first (2 thetas) | 11, 12 | K = 15 |
| first (2 thetas) | 21–25 | K = 120 or 168 |
| first (2 thetas) | 26, 27 | K = 48 |
| first (2 thetas) | 28–30 | K = 21 |
| pure JTP (1 theta) | 13, 16, 18, 19 | K = 20 |
| pure JTP (1 theta) | 31, 32 | K = 16 |
| outside the single-class framework | 14, 15, 17, 20 | — |

Theorems 14, 15, 17 and 20 add two thetas from *different* square classes. So, among 11–30, none
is second class.

### 1.2 The four-theta forms and the pairings (`kmr_structure.py` → `kmr_structure.out`) [P]

Notation: J_{a,m} = (q^a, q^{m−a}, q^m; q^m)_∞, J_m = (q^m; q^m)_∞, and f(x,y) = (−x, −y, xy; xy)_∞.
Let Q(z) := (z, q^{40}/z, q^{40}; q^{40})_∞ (q^{40}z², q^{40}/z²; q^{80})_∞, the standard quintuple
product on base q^{40}.

**K = 840.** Here the four thetas are ±q^s J_{(105−c)/2,105} for the four root classes ±c (mod 210).
KMR's quintuple step (8.2), with N = 35, pairs classes c, c' with c' ≡ ±c ± 70 (mod 210), that is,
equal (up to sign) mod 35 and different mod 3. Each pair gives q^s J_{2d,35}J_35/J_{d,35}.

| Thm | b | four theta terms (c: term) | quintuple pairs → products | RHS |
|---|---|---|---|---|
| 1 | 19 | 19: J_{43,105}; 61: q⁴J_{22,105}; 79: −q⁷J_{13,105}; 89: q⁹J_{8,105} | (19,89) → J_{18,35}J_35/J_{9,35}; (61,79) → q⁴J_{32,35}J_35/J_{16,35} | J_{1,7}/(q,q⁴;q⁵) |
| 2 | 23 | 23: J_{41,105}; 37: −qJ_{34,105}; 47: q²J_{29,105}; 103: q¹²J_{1,105} | (23,47) → J_{4,35}J_35/J_{2,35}; (37,103) → −qJ_{24,35}J_35/J_{12,35} | J_{1,7}/(q²,q³;q⁵) |
| 3 | 11 | 11: J_{47,105}; 31: qJ_{37,105}; 59: q⁴J_{23,105}; 101: q¹²J_{2,105} | (11,59) → J_{8,35}J_35/J_{4,35}; (31,101) → qJ_{22,35}J_35/J_{11,35} | J_{2,7}/(q,q⁴;q⁵) |
| 4 | 17 | 17: J_{44,105}; 53: q³J_{26,105}; 67: −q⁵J_{19,105}; 73: q⁶J_{16,105} | (17,53) → J_{6,35}J_35/J_{3,35}; (67,73) → −q⁵J_{34,35}J_35/J_{17,35} | J_{2,7}/(q²,q³;q⁵) |
| 5 | 1 | 1: J_{52,105}; 29: qJ_{38,105}; 41: q²J_{32,105}; 71: q⁶J_{17,105} | (1,71) → J_{12,35}J_35/J_{6,35}; (29,41) → qJ_{2,35}J_35/J_{1,35} | J_{3,7}/(q,q⁴;q⁵) |
| 6 | 13 | 13: J_{46,105}; 43: q²J_{31,105}; 83: q⁸J_{11,105}; 97: −q¹¹J_{4,105} | (13,83) → J_{16,35}J_35/J_{8,35}; (43,97) → q²J_{26,35}J_35/J_{13,35} | J_{3,7}/(q²,q³;q⁵) |

**K = 240.** Here the thetas are ±q^s f(q^{60+c}, q^{60−c}). The pairing is by classes
c' ≡ ±c ± 40 (mod 120), again different only mod 3. Each pair is a standard quintuple product
±q^s Q(q^k).

| Thm | b | four theta terms | pairs → products | RHS |
|---|---|---|---|---|
| 7 | 1 | 1: f(q⁶¹,q⁵⁹); 31: q⁴f(q⁹¹,q²⁹); 41: −q⁷f(q¹⁰¹,q¹⁹); 49: −q¹⁰f(q¹⁰⁹,q¹¹) | (1,41) → Q(q⁷); (31,49) → q⁴Q(q¹⁷) | (q,q⁷,q⁸;q⁸)(q⁶,q¹⁰;q¹⁶)/(q,q⁴;q⁵) |
| 8 | 7 | 7: f(q⁶⁷,q⁵³); 17: −qf(q⁷⁷,q⁴³); 23: q²f(q⁸³,q³⁷); 47: −q⁹f(q¹⁰⁷,q¹³) | (7,47) → Q(q⁹); (17,23) → −qQ(q) | same numerator /(q²,q³;q⁵) |
| 9 | 11 | 11: f(q⁷¹,q⁴⁹); 19: qf(q⁷⁹,q⁴¹); 29: −q³f(q⁸⁹,q³¹); 59: −q¹⁴f(q¹¹⁹,q) | (11,29) → Q(q³); (19,59) → qQ(q¹³) | (q³,q⁵,q⁸;q⁸)(q²,q¹⁴;q¹⁶)/(q,q⁴;q⁵) |
| 10 | 13 | 13: f(q⁷³,q⁴⁷); 37: −q⁵f(q⁹⁷,q²³); 43: q⁷f(q¹⁰³,q¹⁷); 53: −q¹¹f(q¹¹³,q⁷) | (13,53) → Q(q¹¹); (37,43) → −q⁵Q(q¹⁹) | same numerator /(q²,q³;q⁵) |

**Uniqueness of the pairing. [N]** In every case, exactly one of the three ways to split the four
thetas into pairs gives two single products: every pair was tested (`kmr_structure.out`). In the
other pairings the product exponents grow to |e_n| ~ 10^20–10^80 by n = 1200 (referee,
`referee/r1_structure.out`). That rules out bounded-exponent products rigorously, but it is not a
proof that no product exists; the cusp criterion was not applied to these two-term sums. The
remaining two-term sum is reduced by a genuine Weierstraß relation (8.1).

**One identity instead of three. [P]** By KMR's right-hand sides, F·(q;q)_∞ = θ_A·θ_B, a product
of two unary theta functions:
- K = 840: F·J_1 = J_{a,7}·J_{c,5};
- K = 240: F·J_1 = (quintuple product on base q⁸)·J_{c,5}.

Here (q,q⁴;q⁵)^{−1} = J_{2,5}/J_1 and (q²,q³;q⁵)^{−1} = J_{1,5}/J_1. So the whole second class is a
weight-one identity Σ_{i=1}^{4} ε_i θ_i·η = θ_Aθ_B: a five-term relation among products of two
theta functions. The three Weierstraß steps (two quintuples and one more) are one such relation.

In quadratic-form terms, the left side is a theta series of x² + (K/24)y² with characters, and the
right side is one of 15X² + 21Y² (for 840) or 5X² + 6Y² (for 240). These are rationally equivalent
forms in different genera. An explicit isometry, such as x = (5X−7Y)/2, y = (X+Y)/2 for 840,
does **not** match the lattice cosets: the identity involves real cancellation. It is not a
lattice-point bijection. [N]

### 1.3 The sign patterns are genus-type characters [P]

Write u = S/b (mod H). The root group U is a product of local groups {±1} at the odd primes and
the 2-adic group {1, 7, 9, 15} (mod 16), or {±1} (mod 4). Its characters are products of the local
signs:
- ε_p(u) = ±1 for u ≡ ±1 (mod p^v);
- χ_{−4}(u);
- t_16(u) = +1 for u ≡ ±1 (mod 16), and −1 for u ≡ ±7 (mod 16).

`charlib.py` finds the following.

| K | product patterns ψ(bu) (one per class b; all classes alike) |
|---|---|
| 840 | χ_{−4}ε_3ε_5ε_7, the *totally odd* character: χ_{12}(S)χ_{12}(b)·ε_5(u)ε_7(u) with u = S/b (KMR 1–6, sign period 2h); χ_{−8}ε_3ε_5ε_7 = χ_{−4}χ_8ε_3ε_5ε_7 (their q → −q images, sign period 4h) |
| 420, 210 | the same two characters (2-adic rescalings of 840 at q², q⁴) |
| 240 | ε_3ε_5 (KMR 7–10); t_16ε_3ε_5 (the q → −q images) |

Here χ_8(u) = +1 for u ≡ ±1 (mod 8) and −1 for u ≡ ±3 (mod 8). The local signs ε_5 and ε_7 must
be evaluated at u = S/b, not at S: for b = 13, S ≡ ±3 (mod 5), so ε_5(S) is undefined.

Of the 8 even characters at K = 840 and sign period 2h, only the totally odd one gives a
product. The "genus-theory"
content: ψ is a character of the 2-torsion group of (Z/K)^*, which is the group indexing the square
roots of b². That group plays the role of the genus group of x² ≡ b² (mod K).

**All product patterns found are pure tensors. [N] (exact within the search)** In runs A, B and D
(sign period 2h, b = 1), every hit (5785, counting the runs separately) is a pure tensor ⊗_p f_p of
local sign functions (`check_hits.out`). For K < 200 this was also checked for every class b
(`validate.out`). At sign period 4h, the only exceptions are first-class or pure-JTP patterns for odd K
(904 hits; see §3.3).

### 1.4 What the quintuple and Weierstraß steps do, locally

There are four thetas because there are 2² local sign choices at the two big components: (5, 7)
for 840, and (2-adic, 5) for 240. The 3-adic doubling is already absorbed by the pairing ±c.
- **The quintuple product identity** collapses the 3-adic doubling. It is the identity
  Σ_{S ≡ ±1 (6)} (S/3) z^{(S−1)/2} q^{(S²−1)/24} = (q, z, q/z; q)(qz², q/z²; q²), whose sign (S/3)
  is the odd 3-adic character.
- So one expects 3 ∥ K. Empirically [N], every product with n_θ ≥ 2 found by the searches has
  3 ∥ K: both 840 and 240, and every first-class hit (§3.2, §4).
- **Weierstraß** then joins two quintuple products that differ in the 5-sign (840) or in the 7- or
  2-adic sign. No local interpretation of this last step was found.

### 1.5 Transfer theorem (b does not matter) [P]

**Theorem.** Fix K and a sign function φ on U, and put ψ_b(bu) = φ(u). Then F_{K,b,ψ_b} is a
generalized eta quotient iff F_{K,1,ψ_1} is. In that case the product for b is obtained from the one
for 1 by replacing each η_{δ,g} with η_{δ, b'g}, for a fixed unit b' ≡ b^{±1}.

**Proof.** Write the theta series as ϑ = Σ_x v(x)θ_x in the Weil representation ρ of D = Z/2m.

1. **Choice of γ_d.** Let M be the lcm of N0 and of all δ occurring in the product, and choose
   γ_d ∈ Γ0(M) with γ_d ≡ diag(d^{−1}, d) (mod M). Only γ_d mod N0 matters for ρ.
2. **Slashing.** For γ ∈ Γ0(N0) the Weil representation gives ρ(γ)e_x = χ(γ)e(bd·Q(x))e_{dx},
   and the phase is 1 when b ≡ 0 (mod N0). So v_bρ(γ_d^{±1}) is a constant multiple of v_1, and
   ϑ_b = const·ϑ_1|γ_d.
3. **Products go to products.** Since δ | M | c(γ_d), Robins' formula gives η_{δ,g}|γ_d =
   ε·η_{δ,dg}. Slashing also preserves the absence of zeros in H.
4. **The bound B is preserved.** The map η_{δ,g} ↦ η_{δ,dg} permutes the exponents along
   n ↦ d^{−1}n (mod L). So max|e_n| is unchanged, and the bounded-exponent search space for b is
   the image of that for 1.
5. **Odd K.** For odd K with b even, use the odd root b + K of the class. ∎

**Scope.**
- *Generalized eta quotients versus periodic products.* The theorem is about generalized eta
  quotients, i.e. products with symmetric exponents e_g = e_{L−g}. The DFS accepts any periodic
  product. Every hit found does have symmetric exponents:
  - all 47 hits with n_θ ≥ 4, in all runs;
  - all first-class hits, which are of the form Q_N(εq^c).

  That a zero-free theta series must have symmetric product exponents is expected (via
  Kubert–Lang modular units) but is not proved here. For the bounded search, the use of b = 1 is
  backed directly by run E (all classes, K ≤ 1500) and by `validate.py` part 3.
- *For the cusp criterion the transfer is fully rigorous.* Since ϑ_b = c·ϑ_1|γ_d and Γ(N0) is normal
  in SL_2(Z), the multiset of cusp orders, and hence ρ, does not depend on b.

Example: Thm 5 (b = 1) has J_{3,7}/(q,q⁴;q⁵). With g ↦ 19g, this becomes Thm 1 (b = 19),
J_{1,7}/(q,q⁴;q⁵), since 3·19 ≡ 1 (mod 7) and 19 ≡ −1 (mod 5).

[N] check (`validate.py`, part 3): for all 13038 classes with K < 600, the product patterns as
functions of u agree with those for b = 1. Search E (all classes, K ≤ 1500) gives the same hits
as b = 1.

## 2. The search

### 2.1 Search space (precise)

For each modulus K, with b = 1 (enough, by §1.5): every even ±1 function ψ on the roots mod H,
normalised by ψ(1) = 1. Here H = 2h (main runs) or 4h (run C). There are 2^{(#free roots)−1}
patterns.

The question is whether F = ∏_{n≥1}(1−q^n)^{e_n} with all |e_n| ≤ B (B = 6, or 12 in run D) and e
periodic. This is a bounded number of factors.

Pure-JTP moduli (n_θ = 1) are not searched at H = 2h: both patterns are single triple products.

**What the space excludes.**
- Sign periods other than 2h (and 4h for K ≤ 2000). KMR's t(n) periodic in n allows any sign period
  that is a multiple of h.
- Products with some |e_n| > 6 (12 for K ≤ 3000).
- Sums that mix square classes, as in KMR 14, 15, 17 and 20.
- Non-even patterns (see §0).

KMR-type products **do** exist outside the space. The referee found first-class products of
least sign period 8h at K = 120, 60, 30, with product periods 80, 160, 320 and max|e| = 2
(`referee/r3_periods.out`).

The referee also searched other sign periods for the second class (`referee/r3_periods.out`,
`referee/r3_single.out`) and found no new second-class identity:

| sign period | range | second-class hits |
|---|---|---|
| 3h | K ≤ 3000 | only the period-h pattern at 240 |
| 5h | K ≤ 600 | only the period-h pattern at 240 |
| 6h | K ≤ 1200 | only the five 2h patterns |
| 8h | K ≤ 800 | only the known 2h and 4h patterns at 210, 240, 420 |

Single moduli: K = 840 at 6h, 8h and 12h; 240 at 12h and 16h; 420 at 8h; 1680 at 2h and 4h. This
is evidence, not coverage.

### 2.2 DFS with exact pruning (`engine.py`, `search_all.py`)

- Roots in (0, H/2] are assigned in increasing order. The exponents e_n are computed exactly and
  incrementally, from q d/dq log F followed by Möbius inversion. e_n for n below the next free
  root's exponent depends only on the signs already assigned.
- A branch is cut at the first |e_n| > B. This cut is exact.
- At a leaf the computation continues until a period L | N0 (the level) is confirmed for n up to
  max(2L, A_last + L, a_1 + L) + 80, or until some |e_n| > B.
- Leaves that stay bounded without a period would be reported as "unresolved". **There were
  none.**
- **So the negative results are rigorous [P]**: every non-hit pattern has an exponent |e_n| > B at
  some n ≤ 2N0 + 80.
- Hits are verified numerically [N], and proved where stated (§3).

### 2.3 Exact cusp criterion (`cusp.py`, `criterion.py`, `criterion_scan.py`)

**Valence count. [P]** Let 4m = N0, D = Z/2m and ϑ = q^{b²/K}F = Σ_x v(x)θ_x. Then ϑ|γ = Σ_y
(vρ(γ))(y)θ_y, with leading exponent ν(γ) = min{ỹ²/4m : (vρ(γ))(y) ≠ 0}. On Γ(N0), which has no
elliptic points,

  Z = |PSL₂(Z/N0)|·(1/24 − mean_{cusps} ν)

is the number of zeros of ϑ in Γ(N0)\H. A convergent product ∏(1−q^n)^{e_n} with periodic e has no
zeros on |q| < 1, so a product has Z = 0. Write ρ = 24·mean ν; then ρ ≤ 1, with equality iff
Z = 0.

Only the necessary direction (product ⇒ ρ = 1) is proved and used. The converse would need a
modular-unit theorem. Every case with ρ = 1 that we found is confirmed separately to be an explicit
product.

**Local formula for pure tensors. [P]** If v = ⊗_p v_p, the support of vρ(γ) is the CRT product of
the local supports. For odd p, with v_p = e_β ± e_{−β} on Z/p^f and γ ≡ (a ∗; c ∗):
- p^f | c: the support is {±a'β};
- p^j ∥ c with 0 < j < f: the support is {x ≡ ±a'β (mod p^j)};
- p ∤ c: the support is all of Z/p^f (even v_p) or Z/p^f ∖ {0} (odd v_p).

The proof factors γ as T^{a/c}S·diag(c, 1/c) when p ∤ c, and as (1 0; c/a 1)·(a ∗; 0 1/a)
otherwise. It then uses quadratic Gauss sums Σ_y e((Ay² + By)/p^f), which vanish unless p^{v_p(A)}
divides B, and are nonzero when it does (p odd, v_p(A) < f).

The probabilities of the three local types (for a uniform primitive column (a, c) mod p^f) are:
- p^f | c: p^{1−f}/(p+1);
- p^j ∥ c with 0 < j < f: (p−1)p^{−j}/(p+1);
- p ∤ c: p/(p+1).

(The previous version attached these to the wrong types; `criterion.py` always used the correct
values.)

**2-adic part. [P]** The 2-part on Z/M, M = 2^f ≤ 2^8, is computed from S, T words in the local
Weil representation, in exact arithmetic (`exact2.py`). The words are applied without
normalization in Z[ζ_{2M}] = Z[x]/(x^M + 1), mapped to Z/N, N = 2^{WM} + 1, by x ↦ 2^W (a ring
homomorphism, since 2^{WM} ≡ −1). The vector starts with entries in {0, ±1}; T permutes and negates
coefficients, and S sums M of them, so after s applications of S every coefficient is at most M^s in
absolute value. With W = fs + 2 an entry is zero if and only if its image mod N is zero (balanced
base-2^W digits are unique), so every support is exact. Supports are cached by
(c, a mod gcd(c, 2M)) and computed without the sign of the word. Both are exact up to y ↦ −y: the
local vector is a T-eigenvector (checked), Γ(2M) acts by scalars, and −1 maps e_y to a multiple of
e_{−y}. That is enough, because every odd-prime condition is symmetric under y ↦ −y and the
criterion minimises y².

Checks of the exact routine:
- It agrees with the former floating-point routine (tolerance 1e-7) on all 704 local problems that
  the scans need (f = 2, …, 8).
- For f ≤ 4 it agrees, at every primitive first column, with plain coefficient arithmetic in
  Z[x]/(x^M + 1) with no reduction and no caching.
- A referee's independent exact implementation (integer coefficient vectors mod x^M + 1) agrees on
  random words for f ≤ 6, and exhaustively, uncached, for f ≤ 3.
- Earlier, the referee's independent brute force (Poisson summation with its own local DFTs) agreed
  with all 80 ρ values compared, including 2-parts up to Z/32.

**Cross-validation. [N] (`validate.py`)**
- The odd formula agrees with brute force in all 132 local cases.
- For K < 200, all 4620 pure-tensor patterns (all classes): Z = 0 ⟺ the DFS finds a product.
  Z is always a nonnegative integer.

### 2.4 Runs (wall time on 10 cores)

| run | space | wall / cpu | patterns (Σ 2^{free−1}) | DFS nodes | hits (n_θ = 2 / 4 / ≥8) | unresolved |
|---|---|---|---|---|---|---|
| A | all K ≤ 20000, H = 2h, B = 6 | 138 s / 1376 s | 6.5·10⁹ | 2.1·10⁵ | 3618 / 5 / 0 | 0 |
| B | K = 24P, P ≤ 5000, H = 2h, B = 6 | 33 s / 331 s | 1.5·10¹¹ | 1.1·10⁵ | 1408 / 3 / 0 | 0 |
| C | all K ≤ 2000, H = 4h, B = 6 | 8 s / 75 s | 1.1·10¹⁰ | 4.3·10⁴ | 1076 / 8 / 0 (plus 2730 with n_θ = 1) | 0 |
| D | all K ≤ 3000, H = 2h, B = 12 | 4 s / 39 s | 4.4·10⁵ | 2.7·10⁴ | 746 / 5 / 0 | 0 |
| E | all K ≤ 1500, **all classes b**, H = 2h | 96 s / 960 s | 4.1·10⁶ | 8.8·10⁵ | 31474 / 26 / 0 | 0 |
| crit-all | pure tensors **at sign period 2h**, every K ≤ 12000 with n_θ ≥ 4 (2953 K; 8 skipped: 2-part > 2⁸) | 455 s / 4195 s | 25400 types | — | products: 210, 240 (×2), 420, 840 | — |
| crit-24pr | pure tensors **at sign period 2h**, K = 24pr, 5 ≤ p < r ≤ 200 prime (946 K) | 168 s / 1680 s | 7568 types | — | products: 840 only | — |

Every product found has all |e_n| ≤ 2; in runs A and B, all |e_n| ≤ 1. Raising B from 6 to 12
changes nothing (run D).

**Second-class hits, complete list (b = 1).**
- Runs A and B: K = 210, 420, 840 (one pattern each) and K = 240 (two patterns).
- Run C (4h): the same, plus the q → −q image of the 840 pattern. That image has period 140 and
  |e| ≤ 2, and similarly at 210 and 420.
- Every one of these is KMR, a q → −q image, or a 2-adic rescaling (checked exactly at the
  level of sign patterns, `qneg_check.py` → `qneg_check.out`). The extra 4h hits at 420 and 210
  are the rescalings of the 840 q → −q image.
- By transfer, the same holds for every class b.
- The referee reproduced runs A (for K ≤ 3000), C and D exactly with independent code
  (`referee/r3_compare.out`).

## 3. Identities not listed by KMR (rewritings, with confirming proofs)

None of the identities in this section is new. Each is a rewriting of a KMR theorem or of the
quintuple product identity. The valence-formula proofs below are confirmations.

### 3.1 q → −q images of the second class (KMR 1–10 with q → −q)

These follow from KMR's theorems by substituting q → −q, which is a complete one-line proof.
- K = 240, b ∈ {1, 7, 11, 13}: the period-40 products are KMR 7–10 with q → −q. The sign patterns
  agree exactly with ψ_KMR(S)(−1)^{(S²−b²)/240}.
- **Confirming valence proofs** (`prove_hits.py` → `prove_hits.out`): all four hold on **Γ₁(120)** with bound
  148. This is smaller than KMR's Γ₁(240) with bound 592, which we reproduce for 7–10 themselves:
  448 cusps, bound 592.
- K = 840 at sign period 4h: the six q → −q images of Thms 1–6 (period-140 products, |e| ≤ 2).
  These follow by substitution in KMR's theorems; the patterns agree exactly. A confirming valence
  proof for b = 1 also holds: 8 theta terms, Γ₁(420), 960 cusps, bound 2036, 10 s.
  The other b follow by transfer.

### 3.2 The first class: every hit is the quintuple product identity at z = ±q^c [P]

**Shape [N, exhaustive in the runs].** First-class hits (n_θ = 2) occur **exactly** when 3 ∥ K:
- K = 2^a·3·p^e with a ≤ 3 (a = 1, 2 being rescalings of a = 3);
- K = 3·2^a with a ≥ 4.

There are **exactly two** product patterns per K (`check_hits.out`):
- *type A* (for v_2(K) = 3: χ_{−4}ε_3, even at p);
- *type B* (ε_3ε_p, even at 2).

None occurs for 3 ∤ K or 9 | K.

**Theorem (uniform). [P]** Every first-class hit is

  F = Q_N(εq^c) = (q^N, εq^c, εq^{N−c}; q^N)_∞ (q^{N+2c}, q^{N−2c}; q^{2N})_∞,

with ε = −1 for type A and ε = +1 for type B:
- N = K/24 for v_2(K) = 3;
- N = 2K/3 for K odd;
- N = K/6 for v_2(K) ≥ 4;
- for v_2(K) ∈ {1, 2}, the rescaled value.

Type A with ε = −1 is KMR's (8.2) form J_{2c,N}J_N/J_{c,N}.

**Proof.** In the quintuple product, substitute q → q^N and z → εq^c and put x = NS + 6c. The sum
becomes Σ (S/3) ε^{(S−1)/2} q^{(x²−(N+6c)²)/24N}, a periodic sign on a periodic root set.
`first_class.py` finds (N, c, ε) for every hit and compares the two series past one full period of
roots, which proves equality.

**Results (`first_class.out`).** The match was found and proved for every first-class hit:
- run A: 3618 hits (1809 K, one ε = −1 and one ε = +1 each);
- run B: 1408 hits (704 K);
- none unmatched.
- KMR covers type A for K = 24P and 3P with P an odd prime power (Thms 34–37, so 21–25, 11, 12
  and 28–30), and K = 48 (Thms 26, 27).
- **Not listed by KMR, but classical:** all type-B identities, for example
  Σ(−1)^{⌊(n+1)/2⌋}q^{a_n} = (q,q⁶,q⁷;q⁷)(q⁵,q⁹;q¹⁴) for 168m+1; and the family K = 3·2^a with
  a ≥ 5 (96, 192, …), both types.
- As identities they are the quintuple product identity with q → q^N and z = ±q^c, written in
  KMR's form. They are not new.
- Confirming valence proofs of samples hold for K = 15, 21, 33, 48, 96, 120, 168, 192 and 264, both types
  (`prove_hits.out`).

### 3.3 Odd K at sign period 4h [P for samples, N otherwise]

Run C finds 904 product patterns for odd K (n_θ ≤ 2) that are not pure tensors: the sign depends
jointly on S mod 4 and S mod K, for example K = 3 with signs ++−− and period-24 product. Valence
proofs hold for K = 3, 5, 7, 15 and 21, all patterns (`prove_hits.out`). These are first-class or
JTP-level phenomena, outside the second class, and were not analysed further.

## 4. What is proved: a conditional finite computation; sporadicity conjectured

Both theorems below are finite computations inside restricted spaces (§2.1). They are not a
classification of the second class.

**Theorem 1 (bounded search). [P]** Consider every K ≤ 20000, and K = 24P with P ≤ 5000, every
class b coprime to K, and every even sign pattern of period 2h. The KMR series is a product
∏(1−q^n)^{e_n} with all |e_n| ≤ 6 exactly in these cases:
- n_θ ≤ 2: the pure-JTP case, or the quintuple cases of §3.2;
- n_θ = 4: K ∈ {240, 840}, or their 2-adic rescalings 210 and 420, with the patterns of KMR 1–10
  and (240) their q → −q images.

The same holds with B = 12 for K ≤ 3000, and at period 4h for K ≤ 2000, adding the 840 q → −q
images. For n_θ ≥ 8 there is nothing.

The negative part is exact (§2.2), and the hits are proved (§3, KMR). Classes b ≠ 1 follow from
§1.5, which applies to products with symmetric exponents (see "Scope" there). They were also
checked directly for K ≤ 1500 (run E).

**Theorem 2 (no bound on the product, sign period 2h). [P]** For every K ≤ 12000
with n_θ ≥ 4 (except 8 values with v_2 ≥ 8), and for K = 24pr with 5 ≤ p < r ≤ 200, every
pure-tensor (genus-character) pattern **of sign period 2h** has zeros in H, hence is not a
product, except:
- the totally odd character at 840 (and 210, 420);
- the two characters at 240.

The restriction to period 2h is essential. At period 4h the 840 q → −q pattern χ_{−8}ε_3ε_5ε_7 is a
pure tensor with ρ = 1 (the referee computed this exactly on Γ(3360), `referee/r4_cusp_q840.out`;
see also `check_hits.out`, run C). So are its rescalings to 420 and 210. Without "period 2h" the
statement as first written was false.

For non-products, the largest value of ρ is 2/3 when n_θ = 4 (at 1848, equivalently 462) and 0.41
when n_θ = 8.

**The mechanism (why the second class should be sporadic): a heuristic [C], supported by [N].**
Only the individual ρ values below are proved.

Take K = 24pr. The (2,3)-part of the totally odd character is η-like: its support is always
y ≡ ±1 (mod 6).
- At cusps where p and r are both of ∞-type (probability ≈ 1/pr), the support is
  y ≡ ±z₁, ±z₂ (mod pr) with y ≡ ±1, ±5 (mod 12). These cusps must supply almost all of the
  required order pr.
- For **one** class (first class), the expected least y² is asymptotically exactly 1·(pr)²
  (c_1 = 1, `asymptotics.out`). This is why the quintuple identities exist for every prime.
- For **two** independent classes, the model gives c_2 = 23/54 ≈ 0.426, times (pr)². One then
  expects ρ → 23/54 + O(1/p + 1/r). Neither the limit nor the error term is proved, and the shapes
  48p, 96p and 3pr are not covered by the model.
- In general c_n is the expected minimum of n copies.
  - Exact values, from the referee's integration (`referee/r6_asymptotics.out`): c_1 = 1,
    c_2 = 23/54, c_3 = 32/135, c_4 = 62/405, c_8 = 14768/295245.
  - Our Riemann sums agree (`asymptotics.out`).
- Exact values confirm this: best ρ over the 8 types at K = 24pr is 0.427 for (47, 53), 0.437 for
  (19, 131). (An earlier version also listed 0.153 at 40040 (n_θ = 8); no script output in the repository supports it.)
- Only small primes leave room for the O(1/p) terms to close the gap, and exactly computed, only
  (5, 7) closes it.

| best ρ at K = 24pr | r = 7 | 11 | 13 | 17 | 19 | 23 | 29 | 31 | 37 | 59 |
|---|---|---|---|---|---|---|---|---|---|---|
| p = 5 | **1.000** | 0.611 | 0.571 | 0.569 | 0.581 | 0.583 | 0.567 | 0.567 | 0.573 | 0.567 |
| p = 7 | | 0.667 | 0.536 | 0.514 | 0.507 | 0.505 | 0.507 | 0.510 | 0.503 | 0.501 |
| p = 11 | | | 0.605 | 0.469 | 0.502 | 0.470 | 0.461 | 0.458 | 0.459 | 0.458 |

ρ for the 8 characters at K = 840: 1 (totally odd), then 0.556, 0.528, 0.417, 0.354, 0.340,
0.292, 0.236.

**By shape of K (`crit_summary.py` → `crit_summary.out`, all K ≤ 12000 with n_θ = 4).** Shape
means (v_2, v_3, #primes > 3).

| shape | largest ρ of a non-product (K) | products |
|---|---|---|
| (3, 1, 2), i.e. 24pr | 0.667 (1848) | 840 |
| (4, 1, 1), i.e. 48p | 0.583 (336) | 240 |
| (5, 1, 1), i.e. 96p | 0.667 (672) | none |
| (6, 1, 1) | 0.557 (960) | none |
| (7, 1, 1) | 0.566 (1920) | none |
| (0, 1, 2), i.e. 3pr | 0.611 (165) | none |
| (1, 1, 2), (2, 1, 2) | 0.667 (462, 924) | 210, 420 (rescalings of 840) |
| every shape with 3 ∤ K or 9 ∣ K | ≤ 0.4329 (max at K = 630, shape (1,2,2)) | none |

So 3 ∥ K is visibly necessary [N]: the 3-adic quintuple part must be present. Even then, the gap to
ρ = 1 is at least 1/3 except at 840 and 240. For n_θ = 8, ρ ≤ 0.41.

The idoneal numbers are a red herring. Both 840 and 240 are idoneal, but so are 1320 and 1848,
also with n_θ = 4, and they have ρ_max = 0.611 and 0.667.

**[C] Conjecture.** The second class consists exactly of KMR 1–10, their q → −q images, the
2-adic rescalings, and the transfers to all classes b. There is nothing with n_θ ≥ 8.

A proof would need explicit error terms for ρ(24pr) → c_2 (and the analogue for 2^a·3·p), plus
the finite computation above. The ingredients — local formulas and the equidistribution of
(z₁, z₂)/pr — are all explicit.

## 5. Open questions

1. Make the heuristic bound ρ ≤ c_2 + C(1/p + 1/r) explicit and proved, and so turn Theorem 2
   into a full classification of pure tensors at period 2h. Extend to other sign periods: a
   bound-free criterion at period 4h, 8h, … is the same computation. Do the same for the other n_θ = 4 shapes, K = 2^a·3·p with a ≥ 4, and odd K.
2. Prove that every product pattern is a pure tensor (genus character). It is true in all runs at
   period 2h.
3. Find a conceptual reason why exactly one pairing works (the 3-adic one) and what the final
   Weierstraß step means locally. Equivalently, explain F·η = θ_Aθ_B as an identity of weight-one
   forms. The Eisenstein and CM decomposition over Q(√−35) and Q(√−10) was not attempted.
4. Extend beyond the search space: sign periods other than 2h/4h, unbounded exponents for
   non-tensor patterns, mixed square classes, and non-even patterns (§2.1).
5. The 2-part: local supports for v_2 ≥ 9 (only 8 moduli ≤ 12000 skipped). A closed formula would
   cover them all.
6. Analyse the 904 non-tensor patterns of §3.3 (odd K, period 4h).

## Files

- `kmrlib.py`, `engine.py` (DFS), `charlib.py` (characters, pure tensors), `cusp.py`,
  `criterion.py` (exact criterion).
- `search_all.py` → `search_{A..E}.out/.jsonl`; `criterion_scan.py` → `crit_{all,pr}.out/.jsonl`.
- `kmr_structure.py` → `kmr_structure.out`; `check_hits.py` → `check_hits.out`;
  `first_class.py` → `first_class.out`; `prove_hits.py` → `prove_hits.out`;
  `validate.py` → `validate.out`; `asymptotics.py` → `asymptotics.out`;
  `qneg_check.py` → `qneg_check.out`; `crit_summary.py` → `crit_summary.out`.
- `run*.log`, `crit_*.log`, `first_class.log` and `qneg840.log` are run logs.
- `kmr_structure.out` was empty in the first version: importing `kmr_structure` from
  `check_hits.py` truncated it. This is fixed, and the file is regenerated (121 lines).
- `referee/`: the referee's report and independent scripts. It is cited, not modified.
