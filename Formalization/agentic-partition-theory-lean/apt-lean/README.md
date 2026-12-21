# APT — a Lean 4 formalization of *Agentic Partition Theory – Ego Death* (Jennings-Shaffer & Uncu)

Lean 4.15, **core only** (no Mathlib). Build with `lake build` (≈ 1 minute from clean).
Every module is precompiled to native code (`precompileModules := true`), so the
`native_decide` checks run at native speed.

```
lake build          # builds everything; any false check is a build error
```

## How the paper's proofs are formalized

Almost every identity in the paper is proved the same way: each term is a modular
function on Γ₁(N); the valence formula bounds the order at ∞ of a nonzero combination;
so it suffices that the q-expansion vanishes up to that bound. This project
implements that method in Lean. It does not re-enter the paper's tables; it recomputes them.

| Component | File | What it does |
|---|---|---|
| Sparse integer polynomials | `APT/Poly.lean` | canonical form, so polynomial identities are decided by `decide` |
| Truncated q-series | `APT/Series.lean` | exact arithmetic modulo `q^M` (optionally also modulo `m`) |
| Generalized eta quotients | `APT/Eta.lean` | `⟨g⟩_δ`, `J_d`, the forced power of `q`, the order formula at a cusp |
| Cusps of Γ₁(N) | `APT/Cusps.lean` | enumeration, widths, orders, admissibility (Robins' conditions, integrality at every cusp, total order 0) |
| Valence engine | `APT/Valence.lean` | computes the valence bound `B = −Σ_{s≠∞} min ord_s` and checks the expansion through `q^B` |

The engine **independently recomputes** every valence bound and monomial count. Each
`modular_identity` declaration also checks that these equal the numbers printed in the
paper. All 101 agree. For example, for Theorem 2.1 it reproduces Table A.1 exactly: 12 cusps,
the widths, the orders of `u` and `v` at every cusp, index 72, bound 5, lowest order −7.

### Trust base

1. **One axiom**, `APT.valence_principle` (in `APT/Valence.lean`). It packages three
   published theorems: Robins' criterion for generalized eta quotients on Γ₁(N), the
   order formula for `η_{δ,g}` at a cusp (Robins; Yang 2004; Ligozat), and the valence
   formula. It is stated over the *computable* data, so it is only as sound as the
   cusp/width/order implementation. That implementation is cross-checked in three ways:
   it reproduces the paper's bounds in all 101 cases, it requires every building block
   to have integral order at *every* cusp, and it requires the orders to sum to 0 over
   all cusps.
2. **`native_decide`** (`Lean.ofReduceBool`), i.e. trust in Lean's compiler, for the
   finite computations.
3. **Correctness of the series code** as an implementation of truncated q-series
   arithmetic. This is not proved in Lean. It is exercised by 154 `example`s, most of
   which re-check q-expansions printed in the paper. Since every function was transcribed
   by hand from a PDF-to-text extraction, these examples also act as transcription checks.

`APT/Controls.lean` contains negative controls: a changed coefficient, a wrong bound, a
wrong monomial count, a wrong `q`-power, a weight ≠ 0 block, and a misreading of `Φ₅`
are all rejected.

Axiom audit over all 179 theorems (`#print axioms`):

| Axioms used | # | Meaning |
|---|---|---|
| `valence_principle`, `ofReduceBool`, `propext` | 101 | modular identities |
| `ofReduceBool` (± `propext`, `Quot.sound`) | 37 | finite verifications |
| none, or only `propext` / `Quot.sound` | 39 | fully kernel-checked proofs |
| `valence_principle`, `propext` | 2 | the certificate lemmas |

## Coverage, section by section

Legend: **P** = proved (modulo the trust base above); **K** = proved and kernel-checked
(no `native_decide`, no custom axiom); **V** = verified in a stated finite range (the
paper's own proof is not formalized); **S** = statement only; **—** = not formalized.

### §2 Modular equations — `APT/Sec2/*` — all 98 theorems **P**

| Theorems | Content | Status |
|---|---|---|
| 2.1–2.8 | Hauptmoduln of Γ₁(7), Γ₁(9), Γ₁(11), Γ_H(13); degrees 2, 3, 5 | P |
| 2.9–2.11 | triple covers of X₀(7), X₀(9), X₀(13) | P |
| §2.5 algebra | Shanks' simplest cubic, invariance under `t ↦ 1/(1−t)`, the `a = 6,4,2` family | **K** (`Sec2/Algebra.lean`) |
| 2.12–2.20 | groups strictly between Γ₁(N) and Γ₀(N) | P |
| 2.21–2.28 | genus 2 | P |
| 2.29–2.64 | genus 3–7 (incl. 2.32: 85 monomials, bound 291; 2.54: 114 monomials) | P |
| 2.65–2.94 | genus ≥ 8, primitive and non-primitive (incl. 2.80, bound 720) | P |
| 2.95–2.98 | Alladi, Chan–Huang and others, reproduced | P |
| Tables 1–2 | least degrees of eta quotients (LLL searches) | — |

Note on Theorem 2.45: in the text extraction the twelve factors of `y` appear without
a fraction bar. A search over all 4096 sign patterns shows that only "all in the numerator"
matches the printed expansion and the forced `q⁻²`, and the theorem then verifies.

### §3 Congruences for `d_k` — `APT/Sec3/Congruences.lean`

| Item | Status |
|---|---|
| Theorems 3.1, 3.8, 3.15–3.17 (infinite families) | S, plus V: every displayed congruence in a range (e.g. Thm 3.1 for all `a` and all `n < 15000`, incl. `d₁(14323) ≡ 0 mod 125`) |
| `λ_a` recursions, `12λ_a − 1 = 7·5^a / 11·5^a` (and the 7-adic analogue), `0 < λ_a < p^a`, for **all** `a` | **K** |
| X₀(10) setup: `z = 1 + 5x` and the degree-5 modular equation | P |
| X₀(14) setup: `(z−1)/7`, `(y₀−1)/8` integral | V (to `q³⁹⁹`) |
| Localization induction (Thms 3.2–3.7, 3.9–3.14, 3.18–3.23) | — |

### §4 spt — `APT/Sec4/Spt.lean`

| Item | Status |
|---|---|
| Prop. 4.1 (cusp orders of Zwegers' μ̃) | — |
| Prop. 4.2 (modular / mock / Garvan classes for ℓ = 5, 7, 13) | **K** |
| Thm. 4.3 (ℓ = 5) | V through `q⁵⁹` (the valence argument needs `q³`) |
| Thm. 4.10 (ℓ = 5 mock classes, with the Appell sums `A_{b,c}`) | V through `q⁵⁹` |
| Thm. 4.12 (Garvan, ℓ = 5, 7, 13) | V through 36/42/88 coefficients (the paper's proof needs 35/41/87) |
| Prop. 4.13 (Andrews' and Garvan's congruences) | V for all arguments < 1200 |
| Thms. 4.3 (ℓ = 7), 4.8, 4.11, Lemmas 4.4–4.9, 4.14–4.15 | — |

### §5 Nahm sums — `APT/Sec5/Nahm.lean`

| Item | Status |
|---|---|
| `det A_γ = 8γ − 1`, adjugate/inverse, pairing `1/N ↔ 1/(8−N)` | **K** |
| Theorems 5.1–5.8 and the functional equation | V through `q³⁰` (paper: `q⁵⁰⁰`) |
| Theta identity behind Theorem 5.5 (Γ₁(20), bound 4) | P |
| Lemma 5.13 (B1)–(B6), (B1′), (B2′), (V), (W) | V for all `n ≤ 12` |
| Theorem 5.14, `D₁ = Σ q^{2m²}/(q)_{2m}` | V through `q⁵⁹` |
| Theorem 5.9 (872 non-modular γ, interval certificates), Prop. 5.10 | — |

### §6 Tails of colored Jones polynomials — `APT/Sec6/KnotTails.lean`

| Item | Status |
|---|---|
| Expansion of Φ (tail of 8₅) and its q-Chu–Vandermonde form | V (through `q⁵⁹`) |
| Saddle point: `X³+X²+X−1`, `(1+X)/(1−X) = X⁻²`, Bloch relation, unique real root | **K** |
| Prop. 6.6 Hessian identities | **K** |
| Enclosures of `X` and `d₂`, hence `d₂ > 0` (the input to Thm 6.1) | **K** |
| Theorems 6.1, 6.2, 6.7–6.10, Prop. 6.11 (asymptotics, intervals) | — |

### §7 Truncated theta series — `APT/Sec7/Merca.lean`

| Item | Status |
|---|---|
| Counterexample to the misquoted Conjecture 6.15(iii) | V |
| Theorem 7.1 (incl. `2S ≥ R`) | V: all `1 ≤ S < R ≤ 9`, `k ≤ 3`, through `q¹⁹⁹`, with lowest term `q^{D_k}` |
| Theorem 7.4 (exact support for `k ≥ 2`) | V: `k ∈ {2,3}`, `R ≤ 8`, 150 coefficients |
| Theorem 7.7 | V (same range as 7.1) |
| Theorem 7.6, algebraic core: `P(1) = 0`, `P′(1) = −σκ` for **all** `k, ℓ` | **K** |
| Theorems 7.9–7.12 (KMR second class searches) | — |

### §8 Circle method — `APT/Sec8/Circle.lean`

| Item | Status |
|---|---|
| Theorem 8.6 (four class-number formulas, with `H(n)` and `r₃(n)` computed) | V for `1 ≤ n ≤ 60` |
| Rank generating function used in Theorem 8.5 vs. direct count of ranks | V (`n ≤ 16`, `m ≤ 16`) |
| Watson's relation `2F(−q) = ξf + g₂` (Theorem 8.8) | V through `q¹⁹⁹` |
| Theorems 8.1–8.5, 8.7, 8.8 (Rademacher-type series) | — |

### §9 Errata — `APT/Sec9/Errata.lean`

Items 7, 8, 37, 52, 67 and 79 are checked: the corrected statement holds, and the printed
one fails where that is meaningful. Item 52 is **K**.

## Reading a theorem

```lean
def T2_1 : ModId := ⟨14, t7, t7.dilate 2,
  U^3*(V-1)^2 + U^2*(-6*V^2+6*V-1) - U*V*(V^2-6*V+3) - V⟩
modular_identity theorem_2_1 : T2_1 bound 5 monomials 10
-- theorem_2_1 : ∀ n : Int, T2_1.qcoeff n = 0
```

`T2_1.qcoeff n` is the exact coefficient of `qⁿ` in `P(t(τ), t(2τ))`. The theorem says
the whole Laurent expansion vanishes, which is Theorem 2.1.
