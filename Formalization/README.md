# A Lean 4 formalization of *Agentic q-Series and Modular Forms* (Jennings-Shaffer & Uncu)

This version follows the article as it is in `article/agentic_q_series_and_modular_forms.pdf` (165 pages), with the errata in `article/errata_supplement.pdf`. Section 0 below says what changed from the previous version, *Agentic Partition Theory – Ego Death*.

This package has three parts:

| Path | What it is |
|---|---|
| `core/` | The computational formalization, in plain Lean 4.15 with no Mathlib. It covers every section of the paper. |
| `mathlib/` | The same identities proved as theorems about functions on the upper half-plane, using Mathlib v4.15.0. It includes a copy of the core. |
| `Agentic_q-Series_and_Modular_Forms_with_Lean_notes.pdf` | The article's PDF, unchanged, with a margin added on the right that names the Lean declarations beside each passage. |
| `Agentic_q-Series_and_Modular_Forms_errata_supplement_with_Lean_notes.pdf` | The errata supplement's PDF, unchanged, with the same kind of margin notes. |

## The two projects: `core/` and `mathlib/`

Both are Lean formalizations of the same paper. They differ in what the theorems are about and in what they rely on.

**`core/`: plain Lean, no Mathlib.**
* *Coverage:* the whole formalization. It covers Sections 2–8 and the errata supplement.
* *What the theorems say:* they are statements about computed numbers. For example, `theorem_2_1` says that every coefficient of the q-expansion of P(u, v) is 0.
* *What it checks:*
  * everything the paper's proofs compute: the cusp tables, the orders at the cusps, the valence bounds and the monomial counts;
  * that these match the numbers printed in the paper.
* *The other sections:* congruences, spt, Nahm sums, knot tails, truncated theta series, the circle-method formulas and the errata. Some of these are proved in general; most are checked on a finite range.
* *What it relies on:* one axiom of its own, `valence_principle`, which bundles the valence-method facts.
* *Build:* about 1–2 minutes, with no dependencies.

**`mathlib/`: built on Mathlib, Lean's mathematics library.**
* *Coverage:* the 101 identities proved by the valence method. That is Theorems 2.1–2.98, plus three identities from Sections 3 and 5.
* *What the theorems say:* they are about actual functions on the upper half-plane. For example, `theorem_2_1` says that P(u(τ), v(τ)) = 0 for every τ, where u and v are the actual infinite products.
* *What it relies on:* three published theorems as axioms: Robins' criterion, the order formula and the valence formula. Everything else is proved. That includes the correctness of the cusp tables, and the fact that the computed q-expansions are the true q-expansions of those functions.
* *Kernel-checked versions:* `APTMathlib/Kernel/` proves 58 of the identities again, with every check run by Lean's kernel instead of compiled code.
* *Contents:* it contains its own copy of the core code, because the proofs reuse its computations.
* *Build:* about 3 minutes once Mathlib is available, plus about an hour for the kernel-checked files.

**Which one to use.** `core/` is the complete, self-contained check of the paper's computations. `mathlib/` gives the stronger result for the modular-function identities: theorems about the actual functions, resting only on published results.

Contents of this README:

0. Changes for the new version of the article
1. Where each Lean declaration is in the paper
2. Building
3. What is proved
4. The axioms: what they mean and why they are used
5. Coverage, section by section
6. Known limitations

---

## 0. Changes for the new version of the article

I compared the LaTeX sources of the new version with those of the previous one, section by section.

**What did not change.** The mathematics of Sections 2–8 and Appendices A–G did not change:
* The numbered statements are the same 186 theorems, propositions, lemmas and corollaries, with the same numbers.
* No statement environment changed.
* Every valence bound in Tables A.1–A.98 is the same, and all 98 still match the bounds stated in Lean.

The changes in those sections are to the prose only:
* references to test files and scripts were removed;
* the literature remarks were rewritten. For example, Theorems 2.9 and 2.10 are now credited to Elkies, and two genus-2 models are identified as Ramanujan's P–Q identities.

So no Lean statement or proof needed to change.

**What did change, and what I updated:**

| Change in the article | Update |
|---|---|
| New title, abstract and introduction, with six "technique" boxes | The first box, "Modular function identities by the valence formula", describes exactly the method formalized here. The three axioms and the main theorems now also point to it. |
| The errata ("The many errors of Chris Jennings-Shaffer") moved from Section 9 to a separate supplement; Section 9 is now "Implementation and availability" | The errata checks point to the supplement, with the same item numbers. The module keeps its old name `APT.Sec9`. |
| Every page moved, and the bibliography was renumbered (Robins is now [100]) | All 1151 `-- Paper:` comments were regenerated from the new PDF. |

**The supplement of modular equations at levels above 50 is not formalized.** This is `article/modular_equations_supplement.pdf`, with 121 identities. It was not formalized in the previous version either.

**Latest revision (`agentic_q_series_and_modular_forms.pdf`).** This revision adds the authors' addresses and changes a few words in the introduction. The sections, the errata supplement and all 186 numbered statements are unchanged, and every item is on the same page as before. I regenerated all 1151 `-- Paper:` comments and both annotated PDFs from the new PDFs, and checked every cross reference independently against the PDF text.

That check found two errors in the earlier comments, which are now fixed:
* **Cusp-table comments.** These name every table for their level, but they gave only the page of the first table. They now give the page of each one.
* **Negative control for Theorem 2.3.** One negative control named Table A.3 but gave only the page of the proof of Theorem 2.3. It now gives both pages.

The remaining flagged references are correct. They point to a remark after a theorem, or to a proof that continues on the next page.

---

## 1. Where each Lean declaration is in the paper

Every declaration in both projects has a comment just above it saying how it relates to the paper. That covers every `def`, `theorem`, `axiom`, `example`, `structure` and `instance`, 1151 in all. For example:

```lean
-- Paper: Theorem 2.1; its proof; Table A.1 — p. 5; pp. 95–96.
--   Proves Theorem 2.1: every coefficient of the q-expansion of P(u, v) vanishes, by the valence
--   argument with the printed bound 5 (matches Table A.1) and 10 monomials (as in the proof).
/-- **Theorem 2.1.** `u = t(τ)`, `v = t(2τ)`. -/
modular_identity theorem_2_1 : T2_1 bound 5 monomials 10
```

**How locations are given.** Each comment names the item (theorem, table, subsection or displayed definition) and gives its page in `agentic_q_series_and_modular_forms.pdf`. Those are the article's printed page numbers. The positions were read from the PDF itself. For the errata checks the page is that of `errata_supplement.pdf`.

**Declarations with no counterpart.** Some declarations are supporting code that does not appear in the paper, such as polynomial arithmetic or lemmas about O(q^r). Their comment says so and states what they are used for.

**Bounds checked against the paper.** For the 98 theorems of Section 2, the comment also says whether the valence bound stated in Lean matches the one in the paper's Table A.k. All 98 match.

**The annotated PDFs** (`Agentic_q-Series_and_Modular_Forms_with_Lean_notes.pdf` and `Agentic_q-Series_and_Modular_Forms_errata_supplement_with_Lean_notes.pdf`) are the article's own PDFs. Every page is left exactly as it was: the page content and fonts are unchanged. Checks confirm three things:
* the original area of every page renders pixel for pixel as before;
* all of the PDF's internal links are kept, with the same targets (985 in the article, 85 in the supplement);
* all of its bookmarks are kept. Each page is only widened by a margin on the right.

In that margin, beside each theorem, definition, proof or table, a note gives the Lean declaration(s) for it and the file(s) they are in:
* `Sec2/…`, `Sec3/…` and so on are the core project.
* `Mathlib/Instances` is the version on ℍ.
* `Kernel` is the kernel-checked version.

Each note also has a one-line description. A coloured bar shows how far the passage extends. The colours are:

| Colour | Meaning |
|---|---|
| Green | Proved. |
| Orange | Checked numerically on a finite range. |
| Blue | A definition, or data from the paper. |
| Purple | An axiom (a published theorem). |

Supporting code that is tied to a passage, such as the series or cusp code next to Table A.1, is listed in one small blue line. Supporting code with no counterpart in the paper does not appear in the margin. Its description is in the `-- Paper:` comments.

---

## 2. Building

### Requirements

* Lean toolchain `leanprover/lean4:v4.15.0`. Both projects pin it in `lean-toolchain`.
* For `mathlib/`: Mathlib v4.15.0. The lakefile fetches it with `require mathlib from git … @ "v4.15.0"`.

### Commands

```bash
# core: no dependencies
cd core
lake build                      # ≈ 1 minute; every check is a build step, a false check fails the build

# Mathlib layer
cd mathlib
lake exe cache get              # Mathlib binaries (or let lake build Mathlib from source)
lake build                      # core + APTMathlib (the 101 identities on ℍ), ≈ 2 minutes after Mathlib

# optional: the 58 identities checked by the kernel, without Lean.ofReduceBool
lake build APTMathlib.Kernel.Cusps0
lake build APTMathlib.Kernel.Cusps1
lake build APTMathlib.Kernel.Cusps2
lake build APTMathlib.Kernel    # then the K_* files (62 minutes in all here)
```

### Two practical points

* **Memory for the kernel files.** Some of them need 4–6 GB each. Lake builds files in parallel, so on a machine with less than about 16 GB, build them one at a time as shown above. On the 7 GB machine used here, a parallel build was killed for lack of memory.
* **The core is compiled to native code.** It uses `precompileModules := true`, so the `native_decide` checks run at native speed. Without this they take minutes instead of seconds.

### Recorded builds

The builds were run on a 2-core, 7 GB Linux machine. Mathlib v4.15.0 was compiled there from source, because the binary cache could not be reached from that machine.

| Log file | What it records |
|---|---|
| `core/build-log.txt` | Clean build of the core project: 106 s, exit code 0. It ends with `#print axioms` for all 179 core theorems (`core/audit-core.lean`). |
| `mathlib/build-log-mathlib.txt` | Clean build of `APT` and `APTMathlib` (main theorem and 101 instances): 178 s, exit code 0. It ends with `#print axioms` for representative theorems (`mathlib/audit.lean`). |
| `mathlib/build-log-kernel.txt` | Build of the kernel-checked files, one file at a time, with the time of each: 3749 s (62 minutes), all exit code 0. It ends with `#print axioms` for all 58 kernel-checked theorems (`mathlib/audit-kernel.lean`). |

These logs come from a build of the delivered code, with the paper comments in place. The commands and times are inside each log. The two projects were built inside a Mathlib checkout, with `APT` and `APTMathlib` added as libraries. The standalone `mathlib/lakefile.lean` declares the same libraries, but I have not run it as a separate project.

---

## 3. What is proved

There are three levels of result. They are the green and orange items of the PDF.

### (a) Identities as statements about functions on ℍ (`mathlib/`)

```lean
theorem APT.Analytic.Instances.theorem_2_1 : ∀ τ : ℍ, ModId.evalFun APT.Sec2.T2_1 τ = 0
-- evalFun τ = P(u(τ), v(τ)); u, v : ℍ → ℂ are the actual eta quotients
-- (q^shift · ∏_{m≥1} (1 - q^m)^{e(m)}, with q = e^{2πiτ})
```

All 101 identities proved by the valence method are covered:
* Theorems 2.1–2.98;
* z = 1 + 5x and the degree-5 modular equation of X₀(10) in Section 3.1.1;
* the theta identity on Γ₁(20) in the proof of Theorem 5.5.

The proof follows the paper's argument:
1. Each function is a modular function on Γ₁(L), by Robins' criterion.
2. The orders at the cusps give the valence bound B, exactly as in Appendix A.
3. The q-expansion of P(u, v) vanishes through q^B.
4. The valence formula then gives P(u, v) = 0.

Several steps that the paper takes for granted are proved in Lean:
* **The cusp tables are correct** (`CuspProof.lean`). This includes the classification of the cusps of Γ₁(N) and their widths.
* **The computed q-expansion is the true one** (`Expansion.lean`). It is proved to be the q-expansion of the actual infinite products, including convergence of the products and a bound on their tails.
* **The bound is computed as in Appendix A** (`Main.lean`).

### (b) The same identities, as statements about q-expansions (`core/`)

```lean
modular_identity theorem_2_1 : T2_1 bound 5 monomials 10
-- theorem_2_1 : ∀ n : Int, T2_1.qcoeff n = 0
```

Here `qcoeff n` is the exact coefficient of qⁿ in P(u, v). The core recomputes every cusp table, order, valence bound and monomial count. It also checks that the bound and monomial count equal the numbers printed in the paper. All 101 agree.

### (c) Results outside Section 2 (`core/APT/Sec3`–`Sec9`)

Some of these are proved for all parameters, for example:
* the λ_a recursions of Section 3;
* the algebra of the A_γ family in Section 5;
* the saddle-point algebra and enclosures in Section 6;
* the algebraic core of Theorem 7.6;
* the classification of Proposition 4.2.

Most statements in these sections are **checked numerically** on a stated finite range. Section 5 explains which.

---

## 4. The axioms: what they mean and why they are used

### 4.1 The three mathematical axioms (`mathlib/APTMathlib/Axioms.lean`)

Each one states, in Mathlib's language, a theorem published in the literature. The paper uses all three without proof in every valence-method argument. The proof of Theorem 2.1 reads: "Each of the ten monomials is a modular function on Γ₁(14) … By the valence formula, a nonzero P(u, v) would have order at most 5 at ∞."

**`robins_criterion`.** This is Robins, *Generalized Dedekind η-products* (1994), Theorem 3, cited in the paper as [125].

```lean
axiom robins_criterion (N : ℕ) (hN : 0 < N) (f : GEQ) (hf : robinsOK N f = true) :
    IsModFun N f.toFun
```

*Meaning.* Take a generalized eta quotient f whose data pass four checks:
* every δ divides N;
* the weight is 0;
* the power of q in front is the one the eta functions force;
* the order at the cusp 0 is an integer.

Then f, as a function of τ, is holomorphic on ℍ and invariant under Γ₁(N). In other words, it is a modular function on Γ₁(N).

*Where the paper uses it.* In the first sentence of every proof in Section 2 ("is a modular function on Γ₁(L)"), and explicitly in the proof of Theorem 5.5 ("satisfy Robins' criterion [125, Theorem 3]").

**`order_formula`.** This is the order of a generalized eta quotient at a cusp, due to Robins, Ligozat and Yang (2004).

```lean
axiom order_formula (N : ℕ) (hN : 0 < N) (f : GEQ) (hf : robinsOK N f = true)
    (γ : SL(2, ℤ)) (h : ℕ) (hh : IsWidth N γ h) :
    OrdGe f.toFun γ h (((h : ℤ) * f.ordNum N (cuspA γ) (cuspC γ)) / (24 * (N : ℤ)))
```

*Meaning.* Let a/c = γ∞ be a cusp of width h. Then the eta quotient has order at least h·ord at that cusp, in the local parameter q_h = e^{2πiτ/h}. Here ord is given by an explicit formula. Each factor ⟨g⟩_δ^r contributes r · gcd(c,δ)²/(2δ) · P₂(ag/gcd(c,δ)). Each factor J_d^r contributes r · gcd(c,d)²/(24d). P₂ is the second Bernoulli function.

*Where the paper uses it.* The "ord u" and "ord v" rows of every Appendix A table.

**`valence_formula`.** This is the valence formula for weight-0 modular functions, for example Diamond–Shurman, or Rankin, Theorem 4.1.4.

```lean
axiom valence_formula (N : ℕ) (hN : 0 < N) (F : ℍ → ℂ) (hF : IsModFun N F)
    (L : List CuspEntry) (hL : IsCuspSystem N L) (m : CuspEntry → ℤ)
    (hm : ∀ e ∈ L, e.inf = false → OrdGe F e.γ e.h (m e))
    (hinf : OrdGe F 1 1 (-((L.filter (fun e => !e.inf)).map m).sum + 1)) :
    ∀ τ, F τ = 0
```

*Meaning.* Suppose:
* F is a modular function on Γ₁(N);
* L is a complete list of the cusps;
* F has order at least m_s at every cusp s ≠ ∞;
* F has order at least −Σ m_s + 1 at ∞.

Then F is identically zero, because a nonzero modular function has total order 0.

*Where the paper uses it.* "By the valence formula" in every proof, and in the convention of Appendix A: "The valence bound is minus the sum of these lower bounds over all cusps other than ∞".

**Why these three are axioms.** Proving them needs modular-form theory that Mathlib v4.15 does not have:
* the transformation law of the Dedekind eta function and of the generalized eta functions under SL₂(ℤ);
* local parameters and orders at cusps;
* the compact modular curve X₁(N) with the degree of a meromorphic function on it.

Formalizing that is a research project in its own right. Everything specific to this paper is proved from these three statements, and the instances of them that are actually used are concrete and checkable.

Earlier versions also had two implementation axioms, `cusp_table_correct` and `expand_correct`. Both are now theorems: `isCuspSystem_of_check` and `OB_of_checkL`.

### 4.2 Lean's standard axioms

| Axiom | Meaning | Why it appears |
|---|---|---|
| `propext` | Propositions that imply each other are equal. | Used by Lean's `simp` and by Mathlib throughout. |
| `Classical.choice` | The axiom of choice. | Mathlib's analysis, such as infinite sums and products, is classical. |
| `Quot.sound` | Quotients identify related elements. | Used for function extensionality and by Mathlib. |

Almost every Mathlib proof uses these three. They are part of Lean's standard logical foundation.

### 4.3 `Lean.ofReduceBool` (from `native_decide`)

Many facts in the proofs are finite computations:
* the cusp table of each level;
* Robins' conditions;
* the valence bound;
* the vanishing of up to 801 q-coefficients.

`native_decide` proves such a Boolean fact by running compiled code. The axiom `Lean.ofReduceBool` records that the result of the compiled run is trusted. In effect, Lean's compiler becomes part of the trusted base.

**Why it is used.** These computations are far too large for the kernel to evaluate in reasonable time and memory. The checks run in about 0.5 s per identity this way.

**Where it can be avoided.** `mathlib/APTMathlib/Kernel/` proves 58 of the 101 identities again, with every check done by the kernel itself (`decide +kernel`). The audit at the end of `build-log-kernel.txt` shows that these 58 theorems use only `propext`, `Classical.choice`, `Quot.sound` and the three axioms of 4.1, with no `Lean.ofReduceBool`.

The remaining 43 identities need between 97 and 801 coefficients, and they ran out of memory on the 7 GB build machine. A single product of two 229-term series costs about 1.7 GB in the kernel.

### 4.4 The core project's single axiom

The core project (`core/`, no Mathlib) has one axiom, `APT.valence_principle` in `APT/Valence.lean`. It combines the three results of 4.1 into one statement about the computed data. Because it is stated over the data, it is only as reliable as the computed cusps, widths and orders. The Mathlib layer does not use it. There, those computations are proved correct.

### 4.5 Axiom audit

These counts come from `#print axioms` on the delivered code. The audits are at the end of the build logs.

**Mathlib layer**

| Theorems | Axioms used | # |
|---|---|---|
| `APTMathlib.Instances` | `propext`, `Classical.choice`, `Quot.sound`, `Lean.ofReduceBool`, and the three axioms | 101 |
| `APTMathlib.Kernel` | `propext`, `Classical.choice`, `Quot.sound`, and the three axioms | 58 |
| `Apx_expandL`, `OB_of_checkL`, `isCuspSystem_of_check`, `sameCusp_iff_relDec` | standard axioms only | — |

**Core project**

| Theorems | Axioms used | # |
|---|---|---|
| The modular identities | `valence_principle`, `Lean.ofReduceBool`, `propext` | 101 |
| Finite verifications | `Lean.ofReduceBool` (± `propext`, `Quot.sound`) | 37 |
| Fully kernel-checked proofs | none, or only `propext` / `Quot.sound` | 39 |

---

## 5. Coverage, section by section

Status codes:

| Code | Meaning |
|---|---|
| **P** | Proved, from the trust base of section 4. |
| **K** | Proved and checked by the kernel, with no `native_decide` and no custom axiom. |
| **V** | Verified on a stated finite range. The paper's own proof is not formalized. |
| **S** | Statement only. |
| **—** | Not formalized. |

The margin notes of the annotated PDFs give the same information passage by passage.

### Section 2: Modular equations (`APT/Sec2/*`, and `APTMathlib/Instances.lean` on ℍ)

All 98 theorems are proved (**P**). 58 of them are also kernel-checked on ℍ.

| Theorems | Content | Status |
|---|---|---|
| 2.1–2.8 | Hauptmoduln of Γ₁(7), Γ₁(9), Γ₁(11), Γ_H(13); degrees 2, 3, 5 | P |
| 2.9–2.11 | triple covers of X₀(7), X₀(9), X₀(13) | P |
| Remark after 2.11 | Shanks' simplest cubic, invariance under t ↦ 1/(1−t), the a = 6, 4, 2 family | **K** (`Sec2/Algebra.lean`) |
| 2.12–2.20 | groups strictly between Γ₁(N) and Γ₀(N) | P |
| 2.21–2.28 | genus 2 | P |
| 2.29–2.64 | genus 3–7 | P |
| 2.65–2.94 | genus ≥ 8, primitive and non-primitive (2.80 has bound 720) | P |
| 2.95–2.98 | known identities reproduced | P |
| Tables 1–2 | least degrees of eta quotients (searches) | — |

**Theorem 2.45.** The article prints y as a single product of twelve factors ⟨g⟩₃₉ times q⁻², with no fraction bar. I check that this reading reproduces the printed expansion and the forced q⁻². With this y, the theorem holds.

### Section 3: Congruences for d_k (`APT/Sec3/Congruences.lean`)

| Item | Status |
|---|---|
| Theorems 3.1, 3.8, 3.15–3.17 | S. Also V: every displayed congruence on a range; Theorem 3.1 for all a and all n < 15000. |
| λ_a recursions and minimality, for all a | **K** |
| X₀(10): z = 1 + 5x and the degree-5 modular equation | P |
| X₀(14) setup: (z−1)/7 and (y₀−1)/8 are integral | V, to q³⁹⁹ |
| Localization induction (Theorems 3.2–3.7, 3.9–3.14, 3.18–3.23) | — |

### Section 4: spt (`APT/Sec4/Spt.lean`)

| Item | Status |
|---|---|
| Proposition 4.2: modular, mock and Garvan classes for ℓ = 5, 7, 13 | **K** |
| Theorem 4.3 (ℓ = 5) | V through q⁵⁹ |
| Theorem 4.10 (ℓ = 5) | V through q⁵⁹ |
| Theorem 4.12 | V through the 35, 41 and 87 coefficients the paper's proof needs |
| Proposition 4.13 | V for arguments < 1200 |
| Proposition 4.1, Theorems 4.3 (ℓ = 7), 4.8, 4.11, lemmas | — |

### Section 5: Nahm sums (`APT/Sec5/Nahm.lean`)

| Item | Status |
|---|---|
| det A_γ = 8γ − 1, the inverse, the pairing 1/N ↔ 1/(8−N) | **K** |
| Theorems 5.1–5.8 and the functional equation | V |
| The theta identity behind Theorem 5.5 (Γ₁(20), bound 4) | P |
| Lemma 5.13 and (V), (W) | V for n ≤ 12 |
| Theorem 5.14, first part | V through q⁵⁹ |
| Theorem 5.9, Proposition 5.10 | — |

### Section 6: Knot tails (`APT/Sec6/KnotTails.lean`)

| Item | Status |
|---|---|
| Expansion of Φ and its q-Chu–Vandermonde form | V |
| Minimal polynomial, critical equation, Bloch relation, unique real root, Hessian identities | **K** |
| Enclosures of X and d₂ | **K** |
| Asymptotic theorems 6.1, 6.2, 6.7–6.10 | — |

### Section 7: Truncated theta series (`APT/Sec7/Merca.lean`)

| Item | Status |
|---|---|
| Counterexample to the misquotation | V |
| Theorem 7.1 | V: 1 ≤ S < R ≤ 9, k ≤ 3 |
| Theorem 7.4 | V: k ∈ {2, 3}, R ≤ 8 |
| Theorem 7.7 | V |
| Theorem 7.6, algebraic part, for all k and ℓ | **K** |
| Theorems 7.9–7.12 | — |

### Section 8: Circle method (`APT/Sec8/Circle.lean`)

| Item | Status |
|---|---|
| Theorem 8.6 (four class-number formulas) | V for 1 ≤ n ≤ 60 |
| Rank generating function vs. a direct count of ranks | V |
| Watson's relation | V through q¹⁹⁹ |
| Theorems 8.1–8.5, 8.7, 8.8 (analytic) | — |

### Errata supplement (`APT/Sec9/Errata.lean`; formerly Section 9 of the article)

Items 7, 8, 37, 52, 67 and 79 are checked. In each, the corrected statement holds, and where it makes sense the printed one fails. Item 52 is **K**.

### Negative controls (`APT/Controls.lean`)

Each of the following is rejected:
* a changed coefficient;
* a wrong valence bound;
* a wrong monomial count;
* a wrong power of q;
* a block of nonzero weight;
* the literal reading "54" of Φ₅ in Theorem 4.12, which means 5⁴.

---

## 6. Known limitations

* **v = u(kτ) is not proved as an equality.** In each identity, v is written as the eta quotient with δ and g scaled by k = 2, 3 or 5. That is u(kτ) by the definition of the product, but Lean does not prove the equality. So the theorems are about the product as written.
* **"V" items are finite checks.** They verify a statement on a stated finite range. They do not prove it for all parameters.
* **43 identities still use `native_decide`.** They are proved only in the `Lean.ofReduceBool` version (see 4.3).
* **Placement of the margin notes.** The notes are placed by matching each declaration's passage against the text of the PDF. A note can sit a line or two away from its passage where formulas break up the text.
* **The supplement of modular equations at levels above 50 is not formalized** (121 identities). The same machinery would apply. It would add 121 data entries and much longer computations.
