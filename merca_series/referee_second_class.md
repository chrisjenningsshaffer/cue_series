# Referee report on `second_class/RESULTS.md`

*Note (on committing): local copies of papers (`refs/`, `lit_dl/`, `cites/`), and the referee's own scripts and outputs, are not in the repository. Paths below that point to them are kept as a record of where each check was made.*

Subject: the "second class" of the Krattenthaler–Merca–Radu (KMR) product formulae (PROMS 373, 2021;
arXiv:1912.04658; text in the KMR text extract). Written 2026-12-19.

All code here is my own. It does not import the author's scripts (`kmrlib`, `engine`, `cusp`,
`criterion`, `charlib`, and so on). The author's output files were read only to compare with mine. The
one exception: while diagnosing a bug *in my own* valence-bound code, I compared it once against the
`cue_series` library's order function (§7). Every number quoted below comes from one of my output files.

## Verdict table

| # | Claim | Verdict |
|---|---|---|
| 1 | Structure of KMR 1–10: character form of the signs, the n_θ formula, the pairing in KMR's steps | **Confirmed.** Small defects: the n_θ formula fails for K = 2, 4, 8; the "uniqueness of the pairing" is numerical, not proved; one notational slip; §1.3 leaves out the 840 q → −q character. |
| 2 | Transfer theorem (product-ness depends only on K and φ(u)) | **Correct in substance; the proof is a sketch with gaps** (choice of γ_d; periodic product versus generalized eta quotient; preservation of the bound B). None of the gaps is fatal. |
| 3a | The search is exhaustive over the stated space | **Confirmed.** Reproduced exactly for K ≤ 3000 (B = 6 and B = 12) and for sign period 4h with K ≤ 2000 (see §3). |
| 3b | The pruning is exact | **Confirmed.** Every rejection rests on an integer exponent with \|e_n\| > B. There were no unresolved leaves, in my runs or the author's. |
| 3c | The space is "natural": it covers every pattern KMR's framework allows | **No.** It covers only sign periods 2h (and 4h for K ≤ 2000), exponents \|e_n\| ≤ 6 (12), and one square class at a time. KMR-type products exist outside it: I found first-class products of sign period 8h at K = 120, 60, 30. My extra searches at sign periods 3h, 5h, 6h, 8h, 12h and 16h found no new second-class identity. |
| 4 | Cusp-order test ρ = 1 | **The criterion is correct as a necessary condition, which is how it is used.** The local computation agrees exactly with my independent computation on all 80 types compared. **Error:** Theorem 2 and the Status bullet leave out "sign period 2h". Without it the statement is false: the 840 q → −q pattern is a pure tensor at period 4h with ρ = 1. There is also a typo in the probabilities of §2.3 (the code is right). |
| 5 | Classification | **What is proved is a finite, conditional computation, not a classification.** It holds inside the bounded-exponent DFS space and inside the space of pure tensors at period 2h. "Nothing with ≥ 8 theta products" holds only in those spaces. §4 labels this correctly ([C]); the Status section overstates it. |
| 6 | Sporadicity: c₁ = 1 against c₂ ≈ 0.426 | **Heuristic.** The constants are right: exactly c₁ = 1 and c₂ = 23/54 = 0.42593. The bound ρ ≤ c₂ + O(1/p + 1/r) is not proved. The Status label "[P] in the range" is misleading. |
| 7 | New identities and their valence proofs | **The valence bounds reproduce exactly** (Γ₁(120): 148; Γ₁(420): 2036, 960 cusps; also KMR's 592 and 148), and the identities hold to q^5000. **But none of them is a new identity.** The q → −q images are KMR 1–10 with q replaced by −q. The first-class "new" ones are the quintuple product identity at z = ±q^c. All 746 first-class hits with K ≤ 3000 have exactly that form. |
| 8 | Novelty against Ballantine–Feigon (2025) and Hong–Zhang (2025) | **No overlap** on the second-class question. Ballantine–Feigon has a parametric pure-JTP family; Hong–Zhang has a mod-2 classification of unsigned f_a. Neither has the type-B quintuple or 2-adic families. But those families are trivial consequences of a classical identity, and RESULTS.md cites neither paper. |

**Overall verdict.** The computations are sound, independently reproducible, and correct as stated
inside their stated spaces. That covers the exhaustive DFS, the exact cusp-order values, the valence
bounds, and the structure of KMR 1–10. The document overstates its conclusions in four places:

- Theorem 2 leaves out the period restriction, and is false without it.
- The "classification" is a bounded-range computation plus a heuristic. Its own §4 says so, but the
  Status section does not.
- The search space is narrower than KMR's framework, and products of KMR type exist outside it.
- The "new identities" are immediate rewritings of KMR's theorems or of the quintuple product identity.

With the fixes listed at the end, the note is an accurate and useful computational study. It is not a
proof that the second class is sporadic.

---

## 1. Structure of KMR Theorems 1–10 (`r1_structure.py` → `r1_structure.out`)

**What I did.**
- I built each left-hand side directly from KMR's statement of t(n) (`merca.txt` lines 116–214). Each
  LHS equals the RHS to O(q^2500), for all ten theorems.
- From the series I read off ψ(S) and tested every product of local signs as a function of u = S/b.

**Character form: confirmed.**
- Thms 1–6: ψ(bu) = ψ(b)·χ₋₄ε₃ε₅ε₇(u), with sign period 420 = 2h. This is the only product of local
  signs that fits.
- Thms 7–10: ψ(bu) = ψ(b)·ε₃ε₅(u), with period 120 = h.
- The q → −q images of 7–10: t₁₆ε₃ε₅, period 240. Confirmed.
- **Omission in §1.3.** The q → −q images of Thms 1–6 are also characters: χ₋₄χ₈ε₃ε₅ε₇ = χ₋₈ε₃ε₅ε₇,
  period 840 = 4h (`r1_structure.out` (b2)). The table in §1.3 lists the 240 q → −q character but not
  this one. That matters for §4 below.
- **Notation.** "χ₁₂(S)χ₁₂(b)·ε₅(S)ε₇(S)" is right for the (2,3)-part. But ε₅ and ε₇ must be evaluated
  at u = S/b, not at S: for b = 13, S ≡ ±3 (mod 5), so ε₅(S) is undefined.

**n_θ formula.**
- It agrees with a direct count of the classes ±c (mod h) for every K < 5000 except K = 2, 4, 8. There
  ω = 0 and v₂ ≤ 3, so the formula gives 2^{−1}, but n_θ = 1. The formula needs the condition
  "ω ≥ 1 or v₂ ≥ 4", and the claim "checked for K < 5000" is literally false.
- These edge cases change nothing else.

**Pairings.**
- For each theorem I computed the four theta terms (classes ±c mod h) and all three ways to split them
  into pairs. In every theorem exactly one pairing gives two single products: max|e| = 1, period 35
  for 840 and 80 for 240.
- That pairing is the one tabulated in §1.2. In every case its classes agree up to sign modulo h/3
  (70, respectively 40), i.e. they differ only at the prime 3, as claimed.
- In the other pairings the exponents explode, to |e| ~ 10^20–10^80 by n = 1200. That signals zeros in
  the disc, so those sums are not products.
- This is strong evidence, but it is a finite computation. The label should be [N], not [P]; or
  apply the cusp criterion of §2.3 to the two-term sums, which would make it rigorous.
- "The final Weierstraß step removes the 5- or 7-doubling" is an interpretation, not a statement that
  was checked or proved.

## 2. Transfer theorem (review of the proof)

The argument in §1.5 is right in outline. I checked it against the standard Weil-representation
formula: for γ ∈ Γ₀(N₀), ρ(γ)e_x = χ(γ)e(bd·Q(x))e_{dx}, and the phase is 1 when b ≡ 0 (mod N₀). It
has three gaps, each easy to close.

1. **Robins' formula needs δ | c for each η_{δ,g} in the product.** The proof takes γ_d ∈ Γ₀(N₀) but
   never shows that every δ divides N₀. Fix: choose γ_d ≡ diag(d⁻¹, d) modulo lcm(N₀, all δ). Only
   γ mod N₀ matters for ρ.
2. **"Product" in the search is not "generalized eta quotient" in the theorem.** The search accepts
   ∏(1−q^n)^{e_n} with *any* periodic e. Generalized eta quotients need e_g = e_{L−g}. The theorem is
   proved only for the latter, but it is applied to the search ("b = 1 is enough").
   - One needs: a theta series that is a periodic product has symmetric exponents. This is true. For
     example, a zero-free ϑ makes ϑ/η a modular unit, hence a product of Siegel functions up to finite
     index (Kubert–Lang), and Galois averaging gives symmetric integral exponents. But it is not said.
   - Run E (all classes b for K ≤ 1500) and `validate.py` part 3 cover the gap numerically.
3. **The bound |e_n| ≤ B is preserved, but the proof does not say so.** It holds because η_{δ,g} ↦
   η_{δ,dg} permutes the exponents along n ↦ d⁻¹n.

For the cusp criterion, transfer is fully rigorous without any of this. ϑ_b = c·ϑ₁|γ_d, and Γ(N₀) is
normal, so the multiset of cusp orders, and hence ρ, does not depend on b.

The worked example checks out: Thm 5 maps to Thm 1 under g ↦ 19g, since 3·19 ≡ 1 (mod 7) and
19 ≡ −1 (mod 5).

## 3. The search

### 3.1 Exhaustiveness and exact pruning: confirmed by independent reproduction

`r3_search.py` is a new implementation.
- DFS over the even ±1 patterns on the roots in (0, H/2], with ψ(1) = 1.
- Exact integer exponents from q·d/dq log F and divisor inversion, asserting divisibility.
- Pruning at the first |e_n| > B, using that coefficients below (r_{j+1}² − 1)/K depend only on the
  signs already assigned.
- Survivors are expanded to n ≤ max(3H²/K, 3H, 2K, 600) + 100 and tested for a period. My period test
  does not assume L | N₀.

| run | space | result | comparison (`r3_compare.out`) |
|---|---|---|---|
| B6 | every K ≤ 3000 (including n_θ = 1), H = 2h, B = 6 | 435,025 patterns, 26,443 nodes, 0 unresolved; hits n_θ=1: 1905, n_θ=2: 746, n_θ=4: 5, n_θ=8: 0 | identical (signs, period) hit sets to run A on all 2045 moduli with n_θ ≥ 2; same pattern counts |
| B12 | K ≤ 3000, H = 2h, B = 12 | same 751 hits | identical to run D |
| H4 | every K ≤ 2000, H = 4h, B = 6 | 10,746,012,494 patterns, 43,204 nodes, 0 unresolved; hits n_θ=1: 2730, n_θ=2: 1076, n_θ=4: 8 | identical hit sets to run C on all 1999 moduli; same pattern and node counts |

- The second-class hits are exactly K = 210, 240 (two patterns), 420 and 840, as reported.
- n_θ = 1: every one of the 954 moduli has all its patterns products, which supports the author's
  decision to skip them.
- The rejections are rigorous: integer witnesses. The hits are only numerical in the search itself,
  but they are proved elsewhere (§7).

### 3.2 Is the space natural? No

KMR's framework allows any sign (−1)^{t(n)} with t periodic in n. In terms of S that means any sign
period that is a multiple of h. The search covers only 2h, and 4h for K ≤ 2000. It also bounds the
exponents and takes one square class at a time; KMR's Thms 14, 15, 17 and 20 already mix classes.

**Products exist outside the space.**
- At sign period 8h I find first-class products whose least sign period is 8h, at K = 120, 60, 30
  (product periods 80, 160, 320, max|e| = 2; `r3_periods.out`). They lie outside both the 2h space and
  the 4h space.
- Presumably they are q → −q images of 4h patterns. Either way, the claim that the space contains
  everything KMR's framework allows is false.

**Second class at other periods: nothing new, in limited ranges.**

| sign period | range | second-class hits |
|---|---|---|
| 3h | K ≤ 3000 | only the period-h pattern at 240 |
| 5h | K ≤ 600 | only the period-h pattern at 240 |
| 6h | K ≤ 1200 | only the five 2h patterns |
| 8h | K ≤ 800 | only the known 2h and 4h patterns at 210, 240, 420 |

- Single moduli (`r3_single.out`): K = 840 at 6h, 8h, 12h; 240 at 12h, 16h; 420 at 8h; 1680
  (n_θ = 8) at 2h and 4h. Only the KMR patterns and their q → −q images appear.
- So the second-class conclusion survives these larger periods. But this is evidence, not coverage.

**Even patterns.**
- Non-even patterns are excluded by an unproved remark: partial theta functions are not modular,
  hence not products. A periodic product need not be modular a priori, so the remark is not a proof.
- I searched all ±1 patterns, even or not, for K ≤ 600 at H = 2h (`r3_noneven.out`). No non-even
  pattern gives a product, so the restriction is harmless empirically. A short argument should be
  given.

**Exponent bound.** Products with |e_n| > 12 are not excluded by the DFS. The cusp criterion has no
such bound, but it covers only pure tensors at period 2h. So for patterns that are not pure tensors
there is no bound-free statement.

### 3.3 First class (`r3_firstclass.out`)

- Every one of the 746 first-class hits with K ≤ 3000 equals Q_N(εq^c) with the N claimed in §3.2.
  For v₂ = 1 and 2 the rescaled values are N = 2K/3 and N = K/6.
- There are exactly two hits per modulus, and every modulus with hits has 3 ∥ K.
- The largest |e_n| of any hit is 1.

## 4. The cusp-order test

**The criterion as used.**
- A convergent product ∏(1−q^n)^{e_n} with periodic e is zero-free on |q| < 1, whatever the e_n (and
  whether or not it is modular). So "Z > 0 ⇒ not a product" is correct.
- On Γ(N₀) (no elliptic points, all cusps regular for N₀ ≥ 3), the valence formula for weight 1/2 with
  a unitary multiplier gives Z = |PSL₂(Z/N₀)|·(1/24 − mean ν). The mean over cusps equals the mean over
  primitive (a, c) mod N₀, since ν(a, c) = ν(−a, −c).
- Only this necessary direction is used: all the positives are known products. The docstrings of
  `cusp.py` and `criterion.py` say "iff"; sufficiency is not proved there (it would need a modular-unit
  theorem). RESULTS.md's Status says "only if", which is right.

**Independent cross-check (`r4_cusp.py`).** I did not reuse the local formulas. I derived the expansion
at a cusp by Poisson summation. For f(τ) = Σ_n ψ(n)e(n²τ/K), ψ even and periodic mod M, and γ = (a b; c d)
with c ≥ 1:

  f(γτ) = (P√s)⁻¹ Σ_j C(j) e(j²cK(cτ+d)/4P²),  where P = lcm(M, cK), s = 2i/(cK(cτ+d)),
  C(j) = Σ_{r mod P} ψ(r) e((A r² + j r)/P),  and A = aP/(cK).

So ν(γ) = min{ j²c²K/4P² : C(j) ≠ 0 }.

- **The formula itself.** I checked it numerically against direct evaluation of f(γτ): 36 cases,
  error ≤ 3·10⁻¹⁴ (`r4_cusp_poisson.out`).
- **Local sums.** For pure tensors C factors into local sums C_ℓ. I evaluated those by brute force
  (a DFT of length ℓ^π), with no closed formula. The zero test has a wide gap: the smallest value
  counted as nonzero is 0.24, the largest counted as zero is 3·10⁻¹⁴.
- **The mean.** I enumerated every primitive (a, c) mod N₀, between 9,216 and 7,077,888 pairs per type,
  and computed the mean of ν as an exact rational.

**Results (`r4_compare.out`).** I tested 85 types on 12 (K, H) pairs: 120 (4 of them) and 840 at 4h (1)
are outside the author's period-2h scan; the other 80 types are on 10 moduli. Each of those 80 values
equals the author's crit_all value:
- the shapes tested include 3pr (165), 48p (336), 96p (672), 24pr (840, 1320, 1560, 1848, 2184),
  9 | K (2520), and 240;
- this tests the odd local formula, including the partial type p^j ∥ c with j < f at 3² | 2520;
- it also tests the floating-point 2-adic part, with 2-parts up to Z/32.

Exact values:
- 840: 1, 5/9, 19/36, 5/12, 17/48, 49/144, 7/24, 17/72. This is the list in §4 of RESULTS.md.
- 1848: 2/3. 1320: 11/18. 336: 7/12. 672: 2/3. 165: 11/18. 1560: 4/7. 2184: 15/28 = 0.5357.
- 240: exactly two types with ρ = 1, namely 2:++++ and 2:+--+ (each with 3:+- 5:+-).

**Error in the statement of Theorem 2 (and of the Status bullet and the run "crit-all").**
- `criterion_scan.py` uses H = 2h only. But Theorem 2 and the Status say "every pure-tensor
  (genus-character) pattern".
- The q → −q image of KMR 5 is the character χ₋₈ε₃ε₅ε₇ at period 4h, a pure tensor. I computed its ρ
  exactly: ρ = 1 on Γ(3360), over 7,077,888 cusp columns (`r4_cusp_q840.out`). It is a product, and it
  is not among Theorem 2's exceptions.
- The author's own `check_hits.out` also finds it (Z = 0 at 4h).
- Theorem 2 must say "sign period 2h", or list the q → −q characters at 840, 420 and 210 as further
  exceptions.

**Typo in §2.3.** The three local types are listed as p^f | c, p^j ∥ c, p ∤ c, but the probabilities
are given in the order p/(p+1), (p−1)p^{−j}/(p+1), p^{1−f}/(p+1). The correct values are
p^{1−f}/(p+1), (p−1)p^{−j}/(p+1) and p/(p+1). `criterion.py` uses the correct ones; I rederived them
from |SL₂(Z/p^f)|.

## 5. What exactly is proved (the classification statement)

- **Theorem 1 (bounded search).** Rigorous as a finite computation: every K ≤ 20000 and K = 24P with
  P ≤ 5000; sign period 2h; |e_n| ≤ 6. Also K ≤ 3000 with |e_n| ≤ 12, and period 4h for K ≤ 2000.
  - For b = 1 it is direct. For other b it uses the transfer theorem, with the gap 2 of §2, plus the
    direct check for K ≤ 1500.
  - The hits are proved: second class by KMR, first class by the quintuple identity, and the q → −q
    images trivially.
  - I reproduced the K ≤ 3000 and the 4h (K ≤ 2000) parts.
- **Theorem 2 (pure tensors, no exponent bound).** Rigorous for pure tensors **at sign period 2h**,
  for K ≤ 12000 with n_θ ≥ 4 (8 moduli skipped) and for K = 24pr with p < r ≤ 200. The 2-adic part is
  floating point, but my independent brute force agrees exactly on all moduli I tested.
- **Not proved:**
  - anything beyond these ranges;
  - patterns that are not pure tensors with |e| > 12;
  - other sign periods (with the evidence of §3.2);
  - patterns mixing square classes;
  - "nothing with n_θ ≥ 8" beyond the ranges.
- "The second class is exactly KMR 1–10 plus images and rescalings" is therefore a conjecture. §4
  labels it correctly as [C].
- The Status headline "The second class is exactly KMR Theorems 1–10. [P]" refers only to KMR's own
  list: no KMR theorem among 11–38 has four thetas. It reads as a classification and should be
  reworded.

## 6. The sporadicity explanation (`r6_asymptotics.py` → `r6_asymptotics.out`)

I computed the model constants exactly. S(u) = P(Y > u) is piecewise linear, and
c_n = ∫ S(u)^n d(u²) can be integrated in rationals:

| c₁ | c₂ | c₃ | c₄ | c₈ |
|---|---|---|---|---|
| 1 | 23/54 = 0.425926 | 32/135 | 62/405 | 14768/295245 |

These agree with `asymptotics.out` (which is a Riemann sum).

- The model is plausible. The (2,3)-part χ₁₂ is η-like, so its support is invariant. For the two
  classes, (z₁, z₂)/pr = (x + y, x − y) with x, y independent and uniform, which is equidistributed
  in the limit.
- But nothing is proved:
  - there is no error term for ρ(24pr) → c₂;
  - the claim that the other cusp types contribute O(1/p + 1/r) is not proved;
  - the shapes 48p, 96p and 3pr are not covered by the heuristic at all.
- The exact values in range are proved computations: best ρ of 0.667 at 1848, 0.611 at 1320, 0.571 at
  1560, and 0.536 at 2184. I confirmed all four.
- **Verdict:** a heuristic with numerical support. §4 says "[C], supported by [N]", but the Status
  says "Explanation. [P] in the range". The Status label should be changed.

## 7. The new identities and their valence proofs (`r7_identities.py` → `r7_identities.out`)

**High-order checks.** I built the q → −q image of each of KMR 1–10 from KMR's t(n), and its product
exactly as RHS(−q): (1+q^n) = (1−q^{2n})/(1−q^n). LHS = product to O(q^5000) for all ten, with product
periods 140 (840) and 40 (240) and max|e| 2 and 1.

**Valence bounds, recomputed with my own code.** I wrote my own Γ₁(N) cusp enumeration, my own
Robins-order and width formulas, and my own conversion of the theta terms and the RHS into generalized
eta quotients. I verified the conversion by re-expanding the terms.

| identity | group | cusps | Robins-modular | Σ (width · order) = 0 for every ratio | bound | checked past the bound |
|---|---|---|---|---|---|---|
| KMR 5 | Γ₁(105) | 192 | yes | yes | 148 | yes |
| KMR 7 | Γ₁(240) | 448 | yes | yes | 592 (= KMR's) | yes |
| 240 q → −q (b = 1) | Γ₁(120) | 192 | yes | yes | **148** | yes |
| 840 q → −q (b = 1) | Γ₁(420) | 960 | yes | yes | **2036** | yes |

- The cusp counts agree with (1/2)Σ_{d|N} φ(d)φ(N/d).
- My first version gave smaller bounds. The bug was mine: it treated every cusp a/N as ∞, whereas in
  Γ₁(N) only a ≡ ±1 (mod N) is ∞. After the fix, the author's bounds are reproduced exactly.

**Novelty.**
- **q → −q images.** They follow from KMR's theorems by substituting q → −q. That is a complete
  one-line proof (§3.1 even says so for 840). They are not new identities, and the valence proofs are
  redundant.
- **Type B and K = 3·2^a.** They are the quintuple product identity at z = ±q^c with q → q^N
  (§3.2 of RESULTS.md, and my `r3_firstclass.out`). Their specific forms are "not in KMR's list", but
  as identities they are classical. The example 168m+1: (q,q⁶,q⁷;q⁷)(q⁵,q⁹;q¹⁴) is verified to q^3000.
- The Status bullet "New identities. [P]" should be "reformulations not listed by KMR".

## 8. Novelty against Ballantine–Feigon and Hong–Zhang

I read both texts: `../../refs/arxiv_2401.04019.txt` and `../../refs/arxiv_2101.09846.txt`.

- **Ballantine–Feigon, Discrete Math. 348 (2025) 114319.**
  - Their Theorem 5.1 is the parametric pure-JTP identity Σ q^{n(mn+s)} = …, with an analytic and a
    combinatorial proof. m = 5 gives KMR 13, 16, 18, 19. They also give a combinatorial proof of KMR 38.
  - They state that a combinatorial proof of the Weierstraß-type Thms 14, 15, 17, 20 is open.
  - Nothing on the second class, on signed four-theta sums, on quintuple families, or on searches or
    classifications.
- **Hong–Zhang, Proc. AMS 153 (2025) 451–458.**
  - They classify the triples with f_a ≡ f_b f_c (mod 2), for the unsigned f_m = Σ_{mk+1 square} q^k
    (b = 1).
  - This is a mod-2 problem about products of such series, not about signed series that are infinite
    products. There is no overlap with the second-class question, and they do not cite KMR.
- So, against these two papers, the systematic search, the exact cusp criterion, and the observation
  that the sign patterns are characters are new. KMR §1 already reports failed searches for more
  second-class formulae, so the negative result itself is a quantified confirmation of KMR's remark.
- The first-class "new" identities are not in either paper, but they are trivial (§7).
- RESULTS.md should cite both papers (they appear only in `literature.md`).

## Required fixes

**Errors (must fix)**
1. **Theorem 2, the Status bullet "Search 2", and the crit-all row of §2.4.** Add "at sign period 2h".
   As stated, the theorem is false: the 840 q → −q pattern χ₋₈ε₃ε₅ε₇ is a pure tensor at period 4h
   with ρ = 1. Also add this character (and its rescalings to 420 and 210) to the 840 row of §1.3.
2. **Status "Explanation. [P] in the range".** The mechanism is a heuristic ([C]). Only the individual
   ρ values are [P]. Give c₂ = 23/54 exactly.
3. **Status "New identities. [P]" and §3.1.**
   - The q → −q images are KMR's theorems with q → −q.
   - The first-class identities are the quintuple product identity at z = ±q^c.
   - Present them as reformulations not listed by KMR, not as new identities, and say that the valence
     proofs are confirmations.
4. **Search space ("all even ±1 sign patterns").** State explicitly what is excluded:
   - sign periods other than 2h (4h for K ≤ 2000), even though KMR's t(n) allow any period;
   - |e_n| > 6 (12);
   - patterns that mix square classes.
   Note that KMR-type products do exist outside the space (first class at 8h: K = 120, 60, 30).
   "There are no new second-class identities" holds only within the space.
5. **Provenance.** `kmr_structure.out` is empty (0 bytes), yet §1.2 cites it for the theta-term tables
   and the "every pair was tested" claim. Regenerate it. (My independent check confirms the content.)

**Minor issues**
1. n_θ formula: wrong for K = 2, 4, 8 (ω = 0, v₂ ≤ 3 gives 1/2, not 1). Add "ω ≥ 1 or v₂ ≥ 4", and
   correct "checked for K < 5000".
2. §2.3: the probabilities are attached to the wrong local types (the code is right).
3. Uniqueness of the pairing (§1.2) is [N], not [P]. Or prove it with the cusp criterion.
4. Transfer theorem: choose γ_d modulo lcm(N₀, δ); state that the bound B is preserved; address the
   step from periodic product to generalized eta quotient (symmetric exponents), or say that run E
   covers it for the bounded search.
5. Restriction to even patterns: give an argument. (Empirically harmless: no non-even product for
   K ≤ 600.)
6. Notation: ε₅(S)ε₇(S) should be ε₅(u)ε₇(u), with u = S/b.
7. The docstrings of `cusp.py` and `criterion.py` claim "iff". Only "only if" is proved, and only it
   is used.
8. The 2-adic zero tests are floating point. The observed gap is wide; exact cyclotomic evaluation
   would remove the [N].
9. Cite Ballantine–Feigon and Hong–Zhang in RESULTS.md, and say that KMR themselves report failed
   searches.

## Files (all in this directory; each script writes the output named after it)

| script | output | content |
|---|---|---|
| `ref_lib.py` | — | own helpers: roots, h, n_θ, series, exact product exponents, periodic products |
| `r1_structure.py` | `r1_structure.out` | KMR 1–10 from t(n); characters; q → −q characters; n_θ check; pairings |
| `r3_search.py` | `r3_search_{B6,B12,H3,H4,H5,H6,H8}.out` / `.jsonl` (logs `*.log`) | independent exhaustive DFS (B, sign period as arguments; also a non-even mode) |
| `r3_compare.py` | `r3_compare.out` | comparison with the author's runs A, D, C |
| `r3_periods.py` | `r3_periods.out` | least sign period of each hit in the 3h, 5h, 6h, 8h runs |
| `r3_single.py` | `r3_single.out` | K = 840, 240, 420, 1680 at large sign periods |
| `r3_noneven.py` | `r3_noneven.out` | all patterns, even or not, K ≤ 600 |
| `r3_firstclass.py` | `r3_firstclass.out` | first-class hits against Q_N(εq^c); shapes; max\|e\| |
| `r4_cusp.py` | `r4_cusp_poisson.out`, `r4_cusp_{small,mid,more,q840}.out` / `.jsonl` (logs) | Poisson-summation cusp orders; exact ρ by full enumeration |
| `r4_compare.py` | `r4_compare.out` | comparison with the author's crit_all.jsonl |
| `r6_asymptotics.py` | `r6_asymptotics.out` | exact c_n |
| `r7_identities.py` | `r7_identities.out` | q → −q identities to q^5000; own valence bounds on Γ₁(N); first-class example |
