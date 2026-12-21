> **Update (Chen–Yao read in full, `refs/chen_yao.pdf`).** Chen–Yao, JCTA 210 (2025) 105956, prove *all* of Merca's
> Conjecture 5.7 = KMR Conjecture 42 [T]: their Conjectures 1.4 and 1.5 are S ∈ {1, 2} with denominators (q,q⁴;q⁵) and
> (q²,q³;q⁵), and their Conjecture 1.6 is S ∈ {3, 4, 5, 6} with (q^R, q^{5−R}; q^5), R ∈ {1, 2}. They prove stronger
> versions with fewer denominator factors, by Pólya–Szegő. Sections 3–4 (Conjectures 1.5, 1.6) are proof sketches.
> Merca's published Conjecture 5.7 (Exp. Math. 30 (2021), `refs/merca_expmath.pdf`) states S ∈ {1, …, 6} for both
> denominators [T]. The earlier entry below, "S = 3..6 apparently open", came from a secondary source and is wrong.

*Note (on committing): local copies of papers (`refs/`, `lit_dl/`, `cites/`), and the referee's own scripts and outputs, are not in the repository. Paths below that point to them are kept as a record of where each check was made.*

# Literature notes: Krattenthaler–Merca–Radu (KMR) and Merca's truncated-theta conjectures

Compiled 2026-12-19. Labels:

- **[T]**: checked in the paper's own text (PDF in `refs/`, or `merca.txt`).
- **[A]**: from the abstract or metadata only (arXiv, Crossref, Semantic Scholar, OpenAlex).
- **[S]**: from a secondary source (another paper's description, or a search-engine summary).
- **[own]**: my own deduction or numerical check (scripts in `scripts/merca/checks/`).

Sources not reachable: Google Scholar (it redirects), ScienceDirect, Taylor & Francis and Springer full
text (403 errors), and Unpaywall. **I never obtained the full text of Merca's Exp. Math. paper or of
Chen–Yao (JCTA 2025).** That gap matters for Conjecture 42; see §3.

Files gathered here: `refs/arxiv_*.pdf/.txt` (14 arXiv papers plus Hong–Zhang), four local papers copied
into `refs/`, `refs/web/radu_aec2022.*` (Radu's slides on KMR), and the scripts in `scripts/merca/checks/`.

---

## 0. Bibliographic data

**KMR.** C. Krattenthaler, M. Merca, C.-S. Radu, *Infinite product formulae for generating functions for
sequences of squares*.
- In: A. Bostan, K. Raschel (eds.), *Transcendence in Algebra, Combinatorics, Geometry and Number
  Theory* (TRANS 2019), Springer Proc. Math. Stat. **373**, Springer, Cham, 2021, pp. 193–236. [A: arXiv
  journal-ref, Crossref]
- doi:10.1007/978-3-030-84304-5_8.
- arXiv:1912.04658 (v1 10 Dec 2019; v3 7 Aug 2021, 38 pp.). Also RISC report 6013.
- Not a journal paper. One search summary gave "pp. 355–366": that range is van Hoeij–Radu in the same
  volume. The KMR slides (`refs/web/radu_aec2022.txt`) confirm pp. 193–236. [T]
- `merca.txt` is a preprint version, since it cites Merca's paper as "to appear". The conjecture numbers 40–42
  agree with those used by Zhou 2024 for the published version. [T]

**Merca.** M. Merca, *Truncated theta series and Rogers–Ramanujan functions*, Exp. Math. **30** (2021),
no. 3, 364–371.
- doi:10.1080/10586458.2018.1542642. Online 2019. [A]
- Abstract (OpenAlex): "for each S∈{1,2} we obtain a linear recurrence relation for the number of
  partitions of n into parts congruent to ±S mod 5". It conjectures that for 1≤S<R and k≥1 the series
  (−1)^k/(q^S,q^{R−S};q^R)_∞ · Σ_{j≥k}(−1)^j q^{Rj(j+1)/2−jS}(1−q^{(2j+1)S}) has non-negative
  coefficients (its Conjecture 4.3). It also reports "twenty identities", which are Ids 5.1–5.6 and
  6.1–6.14, all proved in KMR. [A]
- The other conjectures in the paper, as other authors quote them: Conj. 4.1 and 4.2 (Zhou), Conj. 4.3
  (Ballantine–Feigon, Ding–Sun), Conj. 6.15 (Ballantine–Feigon), and the Rogers–Ramanujan-denominator
  conjecture that KMR restate as their Conjecture 42 (Liu–Liao, Chen–Yao). [S]

## 1. The structure of KMR (for orientation) [T]

There are four kinds of formula.

- **Pure Jacobi triple product (JTP).** Theorems 13, 16, 18, 19, and Theorems 31 and 32. The last two are
  unified by Theorem 38.
- **First class: one Weierstraß step.** Theorems 14, 15, 17, 20, 26 and 27. Also every case of the two
  parametric families:
  - Theorem 34 and Corollary 35: 24Pm+a² a square, with P an odd prime power. These cover Theorems 21–25.
  - Theorem 36 and Corollary 37: 3Pm+a² a square. These cover Theorems 11, 12 and 28–30.
- **Second class: Theorems 1–10.** Here JTP gives **four** theta products.
  - Theorems 1–6 have modulus 840 = 24·35, with theta products to modulus 105.
  - Theorems 7–10 have modulus 240 = 24·10.
  - Two Weierstraß applications reduce four products to two, then a third reduces two to one.
  - KMR found no parametric family, and their computer searches for more second-class formulae failed (§1).
- **How the Weierstraß parameters were found.** Radu's slides add that the four parameters in the final
  Weierstraß application (8.1) were found partly by hand by Krattenthaler. Radu wrote an exhaustive-search
  program that finds them automatically, with integral exponents. [T, slides]

---

## 2. Question 1: citations and follow-ups

**Citation counts.**
- KMR: 3 citing works on OpenAlex, 4 on Semantic Scholar. These are Zhou 2024, Ballantine–Feigon 2025, and
  Saikia–Sarma 2026 (arXiv:2609.25739, Sept. 2026). [A]
- Merca's Exp. Math. paper: 35 citations on OpenAlex, 39 on Semantic Scholar, essentially all on truncated
  theta series. The full list is in `cites/s2_merca.json`. [A]
- An arXiv full-text search is not available through the API. Title and abstract searches turned up nothing
  more.

**Nobody has extended the product formulae for 24Pm+b², 3Pm+b², and so on beyond KMR.** No citing work
- gives a new parametric family of the KMR type,
- explains the second class,
- proves a classification or completeness result for these product formulae, or
- gives an automatic proof aimed specifically at these identities.

What does exist:

1. **Ballantine–Feigon, *Truncated theta series related to the JTP identity*.** Discrete Math. 348 (2025)
   114319; arXiv:2401.04019. [T]
   - Their Theorem 5.1 is a parametric version of KMR's pure-JTP class, with both an analytic and a
     combinatorial proof:
     Σ_{n∈ℤ} q^{n(mn+s)} = (q^s,q^{2m−s},q^{2m};q^{2m})_∞ (q^{2m−2s},q^{2m+2s};q^{4m})_∞ / (q^s,q^{m−s};q^m)_∞.
   - The case m=5 gives Merca's Ids 6.7, 6.10, 6.12 and 6.13 (KMR Theorems 13, 16, 18, 19).
   - They also give a combinatorial proof of KMR Theorem 38.
   - They state as **open** a combinatorial proof of Ids 6.8, 6.9, 6.11 and 6.14 (KMR Theorems 14, 15, 17,
     20). The obstacle is a combinatorial proof of Weierstraß's formula (8.1).
   - Their Theorem 6.1 interprets two instances of (8.1) in terms of distinct 5-regular partitions.
2. **Hong–Zhang, *Proof of the Ballantine–Merca conjecture and theta function identities modulo 2*.** Proc.
   AMS 153 (2025), 451–458; arXiv:2101.09846. [T]
   - Set f_m = Σ_{mk+1 square} q^k. This is exactly an unsigned KMR-type generating function with b=1.
   - They classify all triples with f_a ≡ f_b f_c (mod 2): the families (2q,4q,4q) and (4q,8q,8q) with q
     odd, plus 8 sporadic triples.
   - This is the only classification result I found for generating functions of square-restricted sequences.
     It works mod 2 only and has b=1. It does not cite KMR.
3. **Automatic proofs.**
   - KMR §§5–6 already verify every sporadic identity on Γ₁(N), following Paule–Radu. For example,
     Theorem 1 needs N=105 with a Sturm-type bound of 148 coefficients. [T]
   - Frye–Garvan's `thetaids` (*Automatic proof of theta-function identities*, Springer 2019,
     arXiv:1807.08051) proves generalized eta-quotient identities on Γ₁(N) by the valence formula, so it
     would verify each sporadic KMR identity. [A]
   - I found no paper that applies `thetaids`, Chern–Tang, or Paule–Radu software to the KMR identities, or
     that proves a parametric family by machine. Parametric statements need the Weierstraß route.
4. **My own check of the "no second class beyond 35 and 40" claim** (`scripts/merca/checks/search2.py` and
   `scripts/merca/checks/search_second_class.py`).
   - Method: for 24Pm+b², all root classes b, and all JTP-compatible sign patterns, I tested whether
     Σ ±q^{a_n} = ∏(1−q^n)^{e_n} with e_n periodic and |e_n| ≤ 3. [own]
   - It finds exactly:
     - P=35: KMR Theorems 1–6, all six classes.
     - P=10: Theorems 7–10.
     - P=2: Theorems 26 and 27.
     - P prime or prime power (5, 7, 11, 13, 25, 49): Theorem 34 and Corollary 35.
   - It finds **nothing** for P ∈ {14, 20, 22, 26, 28, 40, 44, 50, 55, 65, 77, 85, 91, 95, 115, 119, 133,
     143, 155, 161}, with period P up to 8P depending on P.
   - So the second class looks sporadic, at moduli 24·5·7 and 24·2·5. This agrees with KMR's remark.

---

## 3. Question 2: status of the conjectures

### 3.1 KMR Conjecture 40

The conjecture: for k>0, the series
(−1)^{k−1}((q;q)_∞^{−1}Σ_{j=−(k−1)}^{k}(−1)^j q^{j(3j−1)/2} − 1)(q,q^6,q^7;q^7)_∞
has coefficients that are zero for n<g_k=k(3k+1)/2 and at n=g_k+1, and positive at n=g_k and for
n≥g_k+2.

- **Proved for k≥2.** N. H. Zhou, *Positivity and tails of pentagonal number series*, JCTA 208 (2024)
  105933, arXiv:2403.06196. [T]
  - Corollary 2.3 is the case d=2, i=1, τ=1 of his Theorem 2.1, the mod 7 Andrews–Gordon case.
  - The proof uses Pólya–Szegő quasi-polynomials for 1/((1−q^α)(1−q^β)(1−q^γ)), plus Mathematica checks
    of finitely many cases.
- **False for k=1 as stated.** Zhou's footnote 1 says the coefficients also vanish at n=5, 7, 9. [T]
- My check (`scripts/merca/checks/conj40_41.py`, n≤400, k≤5): for k=1 the zeros at n≥2 are exactly n ∈ {3, 5, 7, 9}.
  For k=2, …, 5 the only zero at n≥g_k is at g_k+1. There are no negative coefficients. [own]
- Non-negativity itself does hold for k=1: this is Zhou's Theorem 2.1 and Lemma 2.6. [T]

### 3.2 KMR Conjecture 41 (inequalities for A(n))

- **No paper states it, but it follows from Zhou.** [own]
  - Conjecture 41's generating function is Conjecture 40's series times 1/(q,q^4;q^5)_∞. That factor has
    non-negative coefficients and constant term 1, and the δ(n) term enters through KMR's Theorem 1.
  - For k≥2, Conjecture 41 (including its strict cases) follows directly from Zhou's Corollary 2.3.
  - For k=1, write C(n) for the coefficients in Zhou's Lemma 2.6. The coefficient of q in 1/(q,q^4;q^5)_∞
    is 1, so Conjecture 41's coefficient is at least C(n)+C(n−1). Since C ≥ 0 vanishes only at n ∈ {3, 5,
    7, 9}, this is positive at n=2 and for all n≥3.
- Numerically there are no zeros at n≥g_k for k≤5 and n≤400, so strictness even holds at n=g_k+1. [own]
- Status: **proved, as a corollary of Zhou 2024, for all k≥1** (my deduction). It is worth one sentence in
  any write-up.

### 3.3 KMR Conjecture 42 (Merca's Rogers–Ramanujan-denominator conjecture)

The conjecture, as KMR state it: for k>0 and S ∈ {1, …, 6}, both
(−1)^k Σ_{j≥k}(−1)^j q^{7j(j+1)/2−jS}(1−q^{(2j+1)S}) / (q,q^4;q^5)_∞ and the same over (q²,q³;q⁵)_∞
have non-negative coefficients. That is 12 statements.

**What I could verify about Chen–Yao.**
- The paper: Y. Chen and O. X. M. Yao, *Proofs of some conjectures of Merca on truncated series involving
  the Rogers–Ramanujan functions*, JCTA 210 (2025) 105956. No arXiv version exists, and the full text was
  not obtained.
- They prove "three groups" of Merca's conjectures with the Pólya–Szegő method and show that fewer
  denominator factors suffice. [A/S]
- Liu–Liao describe it precisely. The paper is J.-C. Liu and K.-L. Liao, *On the positive coefficients of two
  families of q-series*, Exp. Math. (2025), doi:10.1080/10586458.2025.2520839, arXiv:2411.04726. [T]
  - In their words, Merca conjectured, in equivalent bilateral form, that
    Σ_{j∉[−k,k−1]}(−1)^{j+k}q^{Aj²+Bj} divided by (q,q^4;q^5)_∞, respectively by (q²,q³;q⁵)_∞, lies in
    ℕ[[q]].
  - This is for **(A,B) ∈ {(5/2,3/2), (5/2,1/2), (7/2,5/2), (7/2,3/2)}**.
  - Chen–Yao proved these with the finite products over Z={1,4,9,11,19} and Z={2,3,7,13,17}. These are
    Liu–Liao's Corollaries 2.3 and 2.4, which Liu–Liao reprove with the Z's ending in 29 and 23.
- The dictionary: KMR's S corresponds to (A,B)=(7/2, 7/2−S). So **Chen–Yao, as reported, cover exactly
  S=1 and S=2 of Conjecture 42, for both denominators**, plus two R=5 analogues.
  - S=3 corresponds to B=1/2. S=4, 5, 6 correspond to B<0: by j ↦ −j these become the shifted window
    j∉[−k+1,k], which lies outside Liu's framework (it needs A>B≥0).
  - The cases are not formally equivalent. I checked the identity
    tail_{7−S}(k) = tail_S(k) + q^{7k(k−1)/2+Sk}(1−q^{(7−2S)k}). [own]

**What remains open.**
- One of two things is true:
  - (a) Merca's *published* statement covers only S ∈ {1,2}, with R ∈ {5,7}, and KMR quoted a broader
    preprint statement; or
  - (b) Chen–Yao prove more than Liu–Liao report.
- Settling this needs the Merca and Chen–Yao PDFs.
- **Unless (b) holds, KMR Conjecture 42 for S ∈ {3,4,5,6} is open.**

**Numerical evidence for the open cases** (`scripts/merca/checks/conj42.py`, `scripts/merca/checks/finiteZ.py`). [own]
- All 12 cases hold for n≤2500 and k≤10. So do the R=5 analogues with S=1..4.
- The **stronger finite-denominator forms** with Z={1,4,9,11,19} and Z={2,3,7,13,17} hold for **all
  S=1..6** with R=7, and S=1..4 with R=5, for n≤1500 and k≤8.
- So the Chen–Yao and Liu machinery should prove S=3..6 by a finite computation: a quartic quasi-polynomial
  main term for 5-part partitions, plus a finite check.

### 3.4 Merca's other Exp. Math. conjectures

- **Conjectures 4.1 and 4.2.** [T in Zhou]
  - The statements: the truncated pentagonal series in the Andrews–Merca form
    Σ_{n≥k} q^{C(k,2)+(k+1)n}/(q;q)_n·[n−1, k−1], times (q²,q³,q⁵;q⁵)_∞, respectively times (q,q⁴,q⁵;q⁵)_∞,
    has non-negative coefficients.
  - **Proved** in Zhou 2024, Corollary 2.2:
    - (q²,q³,q⁵;q⁵)_∞: proved for all k≥1.
    - (q,q⁴,q⁵;q⁵)_∞: proved only for k>1. **For k=1 the coefficients of q⁷ and q¹³ are −1.** I confirmed
      this numerically. [own]
  - Not checked: whether Merca stated the (q,q⁴,q⁵;q⁵) case for k≥1 (which would make it false at k=1), and
    which of the two cases is numbered 4.1.
- **Conjecture 4.3, the "stronger truncated JTP" conjecture** (T_{R,S,k}≥0 for 1≤S<R). **Proved in 2026.**
  The history:
  - k=1, 2, 3, all 1≤S<R: Ballantine–Feigon 2025, Theorem 1.1. [T]
  - R=3S: X. Ding, L. H. Sun, *Truncated theta series from the Bailey lattice*, Adv. Appl. Math. 167 (2025)
    102884, arXiv:2403.11608. [T abstract]
  - Large N: R. Mao, *Asymptotics for the coefficients of the truncated theta series*, Appl. Math. Comput.
    507 (2025) 129592, arXiv:2408.09467. He uses Wright's circle method. [T]
  - Ding–Sun, arXiv:2411.13818: an explicit threshold N(r,s,k), and all n once k ≥ 64r⁹s/(r−2s)³ under a
    gcd condition. [T]
  - **Full proof:** X. Ding and L. H. Sun, *A combinatorial proof for the positivity of the normalized Jacobi
    triple product tails*, arXiv:2606.27507, J. Combin. Theory Ser. A 226 (2027), Paper No. 106281.
    - Their Theorem 1.2 states J_k(z,q) ∈ ℤ_{≥0}[z,z^{−1}][[q]].
    - Corollary 1.3 states that Merca's Conjecture 1.1 holds, for 1≤S<R. [T]
    - The proof uses mex statistics and Konan's bijection.
  - **Independent analytic proof:** N. H. Zhou, *Positivity and tails of Jacobi theta series*,
    arXiv:2607.10968 (July 2026). His Theorem 1.5 is the d=∞ case of his own two-variable conjecture. [T]
  - Both papers are very recent. The JCTA version of Ding–Sun is listed with doi 10.1016/j.jcta.2026.106281.
    [A]
- **Conjecture 6.15 (quintuple-type).** I take the statement as quoted by Ballantine–Feigon §7:
  T_±(q,k,S,R) = Σ_{n≥k} q^{n(3n∓1)R/2 ± 3nS}(1−q^{S±nR}) / (q^S,q^{R−S};q^R)_∞. The conjecture says that
  T_+, −T_− and T_−+T_+ are all non-negative.
  - (i) T_+ ≥ 0 and (ii) −T_− ≥ 0 are **proved** by Ballantine–Feigon, Theorem 7.1. [T]
  - (iii) as quoted is **false**. For example, with R=5, S=1, k=1, the coefficient of q³ in T_−+T_+ is −1.
  - With the opposite sign, **−(T_−+T_+) ≥ 0 holds numerically** for R≤8, all S, k≤5 and n≤1200. I
    excluded k=1 with S>R/2, where negative exponents appear (`scripts/merca/checks/conj615.py`). [own]
  - So there is a sign slip, in Ballantine–Feigon's quotation, not in Merca's original (see `c615.md`). Before `c615.md`, the corrected (iii) was **open** as
    far as I found.
  - B. He and S. Liu, *A conjecture of Merca on nonnegativity of theta series*, JNT 269 (2025) 17–36, is not
    on arXiv. A search snippet says it "refines a conjecture of Andrews and Merca", and its references
    include Chan–Ho–Mao (quintuple) and Bressoud's memoir. **Its content is unverified.** It might settle
    (iii), or part of Conjecture 42, or neither. [S] Check it first.
- **Ids 5.1–5.6 and 6.1–6.14:** all proved in KMR. Ids 5.3, 5.5, 6.1, 6.3, 6.4 and 6.5 needed corrections.
  [T]

### 3.5 Related truncated-theta literature (brief)

- **Andrews–Merca, JCTA 119 (2012) 1639–1643.** The truncated pentagonal number theorem. [T] Their
  Question (2) is the truncated JTP problem.
- **Guo–Zeng, JCTA 120 (2013) 700–707.** Two truncated Gauss identities, plus their Conjectures 6.1 (JTP)
  and 6.4 (on (q;q)³). [S]
- **Andrews–Merca, JCTA 154 (2018) 610–619.** Solve a problem of Guo–Zeng through the Rogers–Fine identity.
  [T: first page]
- **Mao, JCTA 130 (2015) 15–25, and Yee, JCTA 130 (2015) 1–14.** Prove the Andrews–Merca / Guo–Zeng JTP
  conjecture; Mao also proves Guo–Zeng's 6.4. Further work: He–Ji–Zang, EJC 51 (2016) (bilateral);
  Wang–Yee, JCTA 166 (2019) 382–392 (explicit form) and Adv. Math. 365 (2020) 107051 (Hecke–Rogers);
  Schlosser–Zhou, PAMS 152 (2024) 4659–4673. [S, as described in Zhou 2024 and Ding–Sun]
- **Chan–Ho–Mao, JNT 169 (2016) 420–438.** Truncated quintuple product series. [S]
  - Merca, *On two truncated quintuple series theorems*, Exp. Math. 31 (2022) 606–610, conjectures a
    stronger form.
  - Mao 2025 proves it for large N only. [T]
  - Qu–Zang, *Bilateral truncated quintuple product*, Discrete Math. (2026), arXiv:2503.14243, gives
    bilateral identities but no positivity proof of Merca's conjecture. [T]
  - So the full conjecture was **open** as far as I found; Wu's Zenodo preprints now claim it (see `small.md`).
- **Ballantine–Merca, 6-regular partitions (RACSAM 2023).** Their conjecture was proved by Yao, JCTA 206
  (2024) 105903, and again by Ding–Sun via the Bailey lattice. [S/T]
- **Further papers.** [S] Chern, Acta Arith. 189 (2019); Chern–Xia, JCTA 206 (2024) 105874 (two conjectures
  of Andrews–Merca–Yee); Xia–Yee–Zhao, EJC 101 (2022); Xia, AAM (2022); Xia–Zhao, RACSAM (2022).
- **Pólya–Szegő line.** [T] Zhou 2024; Liu, J. Algebraic Combin. 62 (2025) no. 46 (arXiv:2409.19907), which
  proves Merca's Conjectures 13 and 15 from Aequationes Math. 2025; Liu–Liao 2025.
- **Saikia–Sarma, arXiv:2609.25739.** Prove four more Merca conjectures with 2-adic products, by "orbit
  telescoping". [T]
- **Other Merca-type conjectures.** [S] Zhang–Yao, RACSAM 2025 (Göllnitz–Gordon) and Ramanujan J. 2025
  (cubic partitions); Yao, JCTA 2025 (Ballantine–Merca, mex in congruence classes).

---

## 4. Question 3: open problems in the neighbourhood

1. **KMR Conjecture 42 for S=3..6** (unless Chen–Yao already did it). This is the most concrete target.
   - The finite-Z strengthening holds numerically.
   - The case S=3 sits inside Liu's A>B≥0 framework, with (A,B)=(7/2,1/2).
   - The cases S=4..6 need the shifted window, a routine extension.
   - This is not a valence-formula problem: it is Pólya–Szegő plus a finite check.
2. **A parametric family or explanation for KMR's second class.** No literature on this. My search (§2.4)
   reproduces 840 and 240 and finds nothing else up to P≈160.
   - A natural theorem would classify all (P, b, sign pattern) whose four-theta JTP combination collapses to
     one product.
   - Each instance is checkable by the valence formula on Γ₁(N). A classification needs a structural argument.
3. **Zhou's two-variable conjecture.** This is Conjecture 4 in Zhou 2024 and Conjecture 1.3 in Zhou 2026:
   positivity of L^d_{k,n}(z) for finite d≥2, and unimodality for d>3.
   - Only d=∞ is proved (Zhou 2026). Finite d is claimed in Wu's unrefereed Zenodo preprints (see `small.md`).
   - The Schlosser–Zhou unimodality conjecture (Conjecture 3 in Zhou 2024) is also open as far as I found.
     [T for the statements]
4. **Ding–Sun Conjecture 7.1** (arXiv:2411.13818): eventual non-negativity of doubly truncated JTP series
   when k−ℓ is even. **Open.** The case k−ℓ odd is their Theorem 7.3. [T]
5. **Merca 6.15(iii) with corrected sign**, and **Merca's quintuple conjecture** (Exp. Math. 2022), which is
   proved only for large N. Both are open unless He–Liu covers one of them.
6. **Combinatorial proofs** of Weierstraß-class identities, KMR Theorems 14, 15, 17 and 20. This is stated as
   open by Ballantine–Feigon. [T]
7. **Saikia–Sarma's expected family** e_c(m) = m(ν₂(m)+c) with c≥4. They state it as expected, not proved.
   [T]
8. **Variants of the Hong–Zhang mod-2 classification.** Signed or b≠1 analogues, or more factors. These are
   speculative; I found no literature.

**Provable by the valence formula on Γ₁(N):** any new sporadic product identity found by a systematic search
of the §2.4 kind. None turned up beyond KMR. Conjectures 40–42 and the other positivity statements are
Pólya–Szegő, circle-method or combinatorial problems, not modular identities.

---

## 5. Status table

| Conjecture | Statement (short) | Status | Who / where | Label |
|---|---|---|---|---|
| KMR 40 | trunc. pentagonal × (q,q⁶,q⁷;q⁷): zero pattern + positivity | **Proved for k≥2; false for k=1** (extra zeros at n=5,7,9); non-negativity holds for all k | Zhou, JCTA 208 (2024) 105933, Cor. 2.3 and footnote 1 | [T], [own] numerics |
| KMR 41 | inequalities for A(n) | **Holds for all k≥1** as a corollary of Zhou Cor. 2.3 / Thm 2.1; not stated in print | my deduction | [own] |
| KMR 42, S=1,2 | R=7 tail over (q,q⁴;q⁵) or (q²,q³;q⁵) | **Proved**, with fewer factors | Chen–Yao, JCTA 210 (2025) 105956; reproved by Liu–Liao, Exp. Math. 2025 | [S]/[T via Liu–Liao] |
| KMR 42, S=3..6 | same | **Apparently open** (unless Chen–Yao cover it; unverified); true numerically, also with finite Z | — | [own] |
| Merca 4.1 / 4.2 | trunc. pentagonal × (q²,q³,q⁵;q⁵) and (q,q⁴,q⁵;q⁵) | **Proved**; (q,q⁴,q⁵;q⁵) only for k>1 (k=1: coefficients of q⁷ and q¹³ are −1) | Zhou 2024, Cor. 2.2 | [T], [own] |
| Merca 4.3 | stronger truncated JTP, 1≤S<R | **Proved (2026)**; earlier partial results: k≤3 (B–F), R=3S, large n / large k | Ding–Sun arXiv:2606.27507 (JCTA 2026); Zhou arXiv:2607.10968 | [T] |
| Merca 6.15 (i), (ii) | T₊≥0, −T₋≥0 | **Proved** | Ballantine–Feigon 2025, Thm 7.1 | [T] |
| Merca 6.15 (iii) | T₋+T₊≥0 | **False as quoted** (Ballantine–Feigon's sign slip); −(T₋+T₊)≥0 **proved for all 1 ≤ S < R** in `c615.md` | — | [own], [S] |
| Merca Ids 5.1–6.14 | 20 product identities | **All proved** (6 corrected) | KMR 2021 | [T] |
| Merca quintuple (Exp. Math. 2022) | D_{R,S,k}≥0 | Mao (large N); Wu (S < R/2); **all S < R** in `c615.md`, `small.md` | Mao, AMC 2025 | [T] |
| Zhou Conj. 4 (2024) | two-variable positivity, finite d; unimodality | **Open** (d=∞ proved) | Zhou 2026 | [T] |
| Ding–Sun Conj. 7.1 | doubly truncated JTP, k−ℓ even | **Proved** in `small.md` (from Mao's asymptotic; N not effective) | arXiv:2411.13818 | [T] |
| Ballantine–Merca parity | Σ_{ak+1 □} p(n−k) odd ⇔ bn+1 □ | **Proved**, with a full classification mod 2 | Hong–Zhang, PAMS 153 (2025) | [T] |

## 6. Next steps

1. Get the Chen–Yao PDF (JCTA 210, 105956) and the Merca Exp. Math. PDF to settle whether Conjecture 42
   covers S=3..6 and whether Chen–Yao proved those cases. Also get He–Liu (JNT 269, 17–36).
2. If S=3..6 is open, prove it with Liu's Theorem 2.2 machinery: a 5-part Pólya–Szegő quasi-polynomial with
   Z={1,4,9,11,19} or {2,3,7,13,17}, plus a finite check.
3. For a second-class explanation, extend `scripts/merca/checks/search2.py` to non-squarefree and three-prime P.
