# Circle method notes (classical, and for mock and mixed mock forms)

Papers are copied to papers/circle/ (from a local article collection, read-only, and arXiv), with text extracts.

## 1. Classical (Hardy–Ramanujan 1918, Rademacher 1937, Zuckerman 1939)
- Write the coefficient as a Cauchy integral, c(n) = (1/2πi)∮ F(q) q^{-n-1} dq, on |q| = e^{-2π/N²}. Split the circle into Farey arcs (Ford circles) around q = e^{2πih/k}, with k ≤ N.
- On the arc at h/k, put τ = (h + iz)/k and use the modular transformation. For example, η((h+iz)/k) = e^{πi(h−h′)/(12k)} ω_{h,k}^{-1} z^{-1/2} η((h′ + i/z)/k), with hh′ ≡ −1 (mod k). This rewrites F near the cusp as (multiplier) × z^{-w} × F(transformed), where the transformed q is tiny.
- **Principal part.** The finitely many terms of F(transformed) with negative exponent, of the form e^{2π m/(kz)}, give the main contribution. Complete each arc integral to the full circle/line. The integral ∫ z^{-w} e^{2π(m/k)/z + 2π n z/k} dz is an I-Bessel function I_{1−w}(4π √(|m|n)/k) times powers.
- **Non-principal part.** The rest is bounded by the arc lengths, which are about 1/(kN). For weight w < 0 the total error → 0 as N → ∞, giving an exact convergent series c(n) = Σ_k A_k(n) × (Bessel). Here A_k(n) are Kloosterman-type sums, e.g. A_k(n) = Σ_h ω_{h,k} e^{-2πinh/k} for p(n).
- **Weight conventions.** For w = 0 one needs Kloosterman-sum cancellation (Weil, Salié), and for 0 < w ≤ 1/2 the series converges only conditionally. Weight 1/2 is borderline: compare the slow, non-monotone convergence in andrews_dragonette.py.
- **Tools that only give asymptotics.** Wright's circle method (stacks) uses only the major arc at q = 1 plus a bound away from 1. Ingham's Tauberian theorem: positivity and monotone coefficients plus the asymptotic at q → 1 give the leading term (see 1910.03036 for its pitfalls). The saddle-point method gives the same leading terms.

## 2. Mock theta functions alone: f(q)
- Watson's transformation of f(q) under S produces a theta function plus a **Mordell integral** ∫_R e^{-3πz x²}/cosh(πx) dx, equivalently an R-function or Zwegers' h.
- Dragonette (1952) and Andrews (1966) put the Mordell integrals into the error terms. Andrews conjectured an exact formula with error O(n^ε).
- **Bringmann–Ono (Invent. 2006, Annals 2010).** q^{-1}f(q^{24}) is the holomorphic part of a weight-1/2 harmonic Maass form, equal to a Maass–Poincaré series. Its coefficients give the exact formula
  α(n) = π(24n−1)^{-1/4} Σ_{k≥1} (−1)^{⌊(k+1)/2⌋} A_{2k}(n − k(1+(−1)^k)/4)/k · I_{1/2}(π√(24n−1)/(12k)),
  with A_k(n) = ½√(k/12) Σ_{x mod 24k, x² ≡ 1−24n (mod 24k)} χ₁₂(x) e(x/(12k)).
  Checked numerically in andrews_dragonette.py: α(59) = 1244, and the K = 600 cutoff gives 1243.97.
- **The general principle.** For a harmonic Maass form of weight ≤ 1/2, the Mordell integrals contribute nothing to the exact formula beyond the Poincaré-series structure. The coefficients are determined by the principal part and the transformation law: Bringmann–Ono, "Coefficients of harmonic Maass forms". Weight exactly 1/2 has convergence issues.

## 3. Products of mock and modular forms (mixed mock): the extension
- **Bringmann–Mahlburg, Amer. J. Math 133 (2011), partitions without sequences.**
  - G₂(q) = (modular) × χ(q), and a mixed form like this is not covered by Poincaré series.
  - In the circle method the modular factor's principal part e^{2πm/(kz)} multiplies the mock factor's Mordell integral. The integral can no longer be discarded, because an exponentially large term multiplies it.
  - **Key step.** Write the Mordell integral as ∫_R e^{-πzx²}·(…)/cosh(πx) dx. Combined with the principal part, interchange the integrals and evaluate the z-integral. The result is a **principal part integral** of Bessel type:
    I_{k,ν}(n) = ∫_{-1}^{1} (weight function of x) · I_ν(c/k · √(n(1−x²))) dx,
    where the weight is typically 1/cosh(π…x…) or a polynomial times (1−x²)^{…}.
  - Proposition 5.1 gives the asymptotics of these integrals by Laplace's method at x = 0. The resulting series have Bessel terms and principal-part integrals, and the shadow can enter the leading exponential term. For p₂(n) the error integrals do.
  - This yields an asymptotic expansion, typically not a convergent exact formula, because the mixed objects have weight issues.
- **Bringmann–Manschot, Amer. J. Math 2013 (arXiv:1006.0915), sheaves on P².**
  - Class number generating functions h_j (mock, weight 3/2) divided by η⁶ (mixed mock of weight −3/2) give an exact convergent Rademacher-type formula, a generalization of the Rademacher expansion:
    α_j(n) = (Bessel I_{5/2} series) + (I_{3/2} series) + Σ_k Σ_g K_{j,ℓ}(n, g²; k)/k² · I_{k,g}(n),
    with I_{k,g}(n) = ∫_{-1}^{1} f_{k,g}(u) I_{7/2}(π/(2k)·√((4n−j−1)(1−u²)))(1−u²)^{7/4} du.
  - The I_{5/2} term is a Niebur negative-weight Poincaré series. The third term comes from the shadow (period integrals), and the shadow contributes to the leading asymptotics.
- **Also:** Bringmann–Manschot, "Asymptotic formulas for coefficients of inverse theta functions" (arXiv:1304.7208), for the Kac–Wakimoto/inverse-theta setting; Bringmann–Mahlburg on stacks and unimodal sequences; and the circle-method papers on rank moments and ranks (Bringmann; Bringmann–Mahlburg–Rhoades; the user's 1805.11319 on the M₂-rank, where Thm 2.2 has the ⌊2ka/c⌋ typo).

## 4. Checklist for applying it to a new mixed mock form F = (modular) × (mock)
1. Get the transformation of each factor at every cusp h/k: multipliers, and Mordell integrals for the mock factor (from Zwegers' μ̃ or h).
2. Find the principal parts at each cusp, including which shifts produce negative exponents.
3. For each pair (principal part of the modular factor) × (Mordell integral), interchange the integrals and reduce to principal-part Bessel integrals I_{k,·}(n).
4. Bound the non-principal remainders; weight matters for convergence.
5. Kloosterman-type sums: assemble the multipliers into K(n, m; k).
6. Leading asymptotics: the k = 1 terms plus Laplace on the principal-part integral.
7. Check numerically against exact coefficients. The scripts here (andrews_dragonette.py) are a template.
