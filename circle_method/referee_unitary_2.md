# Referee report, round 2: revised `unitary_proof.md` and `unitary_audit.md`

*Note (on committing): the referee's own scripts, outputs and downloaded papers are not in the repository; only the reports are.*

Referee: 2026-12-19. This round checks the author's response to `referee_unitary.md`. As before, I wrote only in `referee/` and committed nothing.

## Verdict table

| item | verdict |
|---|---|
| **Proposition 5.4′** (PROOF §5.2): G_k = S^{ρ_u⁺}_{Q_{m̃},Pe_{x₀}}(m̃, ñ, ±k), with no factor 2 | **Correct.** Parts (i)–(iii) check, including the lift γ̃⁻¹ = γ̃_{h,k} and the phase e(1/8). Confirmed with independent code (r7) to 10⁻²⁹; the factor-2 version is off by 100%. |
| Error 2: the Fay claim (AUDIT §0, §3.5; PROOF §3.6) | **Fixed.** The claim is withdrawn, and the text says Fay was not checked. |
| Minor 1: density sign (Lemma 2.3) | **Fixed.** ω = y²\|∇u\|² − ky Im(ū u_x), matching r1 (3). |
| Minor 2: uniformity in Im s (Lemma 3.1(b)) | **Fixed.** The text now says the majorant does not depend on t. |
| Minor 3: E_ρ through −Δ_k | **Fixed** (Theorem A statement). |
| Minor 4: AA's slips (Γ(2s−1) → Γ(2s+1); the missing conjugate in (5.6)) | **Fixed** (PROOF §3.4; AUDIT rows 16–17). |
| Minor 5: extracting β(ñ, s) (Thm B, Step 4) | **Fixed.** The text divides by W at a locally chosen y₀ ≥ 3 with W ≠ 0. |
| Minor 6: exact level of ρ_V from ord ρ_V(T) | **Fixed, and correct** (details below). |
| Minor 7: citations (Shimura (1.10); the cocycle argument after Zwegers Prop. 1.3) | **Fixed.** The cocycle argument is correct: two automorphy factors that agree on S and T agree on SL₂(ℤ). |
| Minor 8: slot-matrix remark | **Fixed.** Correct: the proof of Thm 5.6 computes the formal slot entries. |
| Minor 9: `kloosterman_partial_sums_output.md` | **Fixed.** It now says the formal sum is S⁺ + S⁻ and that formal(−c) ≠ formal(c). The genuine ρ_u⁺ sums are in `rho_u_plus_partial_output.md` and stay bounded. |
| Minor 10: AUDIT cross-references (rows 12, 17) | **Fixed.** Row 12 now cites Lemma 2.2(b)/(c); row 17 cites Lemma 2.5 and Lemmas 3.2–3.3. |

**Verdict: PROOF.md is now accepted, and so is AUDIT.md.** No errors remain. I have no further required changes.

## 1. Proposition 5.4′

**(i) Q_{m̃} ∈ V_{−i} and is a T-eigenvector.** The argument is correct.
- F_u takes values in V_{−i}, so (1−P)F_u = 0.
- (1−P)F_u⁺ = −(1−P)F_u⁻. The left side is holomorphic. The right side is a combination of Γ(½, 4π|ν|y)q^ν terms, which can be holomorphic only if it is zero. So (1−P)F_u⁺ = 0, and its Fourier coefficients lie in V_{−i}.
- Comparing q^{m̃}-coefficients in F_u(τ+1) = ρ_u(T)F_u(τ) gives ρ_u(T)Q = e(m̃)Q.
- Pe_{x₀} is a T-eigenvector, because x₀T = x₀ and P commutes with ρ_u(T).

**(ii)** P = P* commutes with ρ_u and PQ = Q. Correct.

**(iii) The lift.** Let γ = γ_{h,k}⁻¹ = (δ, −β; −k, h).
- The inverse of the principal lift (γ, √(−kτ+h)) is (γ_{h,k}, 1/√(−kγ_{h,k}τ + h)).
- I recomputed −kγ_{h,k}τ + h = (hδ − kβ)/(kτ+δ) = (kτ+δ)⁻¹.
- For w ∈ ℍ, the principal √(1/w) equals 1/√w, because arg(1/w) ∈ (−π, 0).
- So γ̃⁻¹ = γ̃_{h,k}. Confirmed numerically (r7 (b), 10⁻²⁸).

**(iii) The phases.**
- With c = −k, d = h and a = δ, the exponential in (0.1) is e((m̃δ + ñh)/(−k)), which is G_k's e((−m̃δ − ñh)/k).
- The prefactor e(−sgn(c)·½/4) = e(1/8) for c < 0. This is GAPS's e^{πi/4}.
- The d-sum mod |c| is the h-sum mod k. It is well defined because Q and Pe_{x₀} are T-eigenvectors.
- S⁺(−k) = S⁺(k) by Lemma 1.1(2).
- The T_k^{vec} formula is consistent with Theorem B(ii) in its vector form (w = Pe_{x₀}; the coefficient is linear in w).

**Numerical check (r7).** My r4 code, extended, builds Q_{m̃} from GAPS Lemma PP (B- and D-cases) for (u, l) ∈ {(5,1), (8,1), (8,3), (9,2)}, n ∈ {1, 7} and k ≤ 20.
- (a) ‖ρ(Z)Q + iQ‖ ≤ 5·10⁻³⁰ and ‖ρ(T)Q − e(m̃)Q‖ ≤ 3·10⁻³⁰.
- (c) |G_k − S⁺(−k)| ≤ 1.7·10⁻³⁰ and |G_k − S⁺(k)| ≤ 2.2·10⁻²⁹, over 280 (n, k, m̃) cases.
- (d) |2S⁺ − G_k|/|G_k| = 1 for every nonzero G_k: the factor-2 version is false.

This agrees with the author's independent `rho_u_plus_sums_output.txt`, which also includes u = 12 and T_k^{vec} = T_k to 3·10⁻³⁰.

## 2. Exact level of ρ_V (minor 6)

The new argument is correct.
- If ρ_V(s_θ(Γ(N))) = 1, then s_θ(Tᴺ) = Tᴺ (since j_θ(Tᴺ, ·) = 1), so ρ_V(T)ᴺ = id.
- O_{(1,0)} ≠ 0, and its exponents lie in −(c−2)²/(16c²) + (2c)⁻¹ℤ. This follows from θ = ½(1/c − ½)² = (c−2)²/(8c²) and the halving by T = τ/2.
- The numerator −(c−2)² + 8cj is odd and prime to c, because gcd((c−2)², c) = gcd(4, c) = 1. So 16c² | N.
- This matches r5 (iii): for N = 16c² the ratio is 1, while N = 8c² and N = 16c²/p fail.
- The revised sharpness sentence correctly says which slot family fails depends on γ.

## 3. Files added this round

| script → output | content | run time |
|---|---|---|
| `r7_prop54prime.py` → `r7_prop54prime_output.txt` | Prop. 5.4′: the lift identity; Q_{m̃} ∈ V_{−i} and T-eigen; G_k = S⁺_{Q,Pe_{x₀}}(±k); failure of the factor-2 version | 28 s |
