# Literature search for D1 and D2 (N = 7)

**Conclusion: D1 and D2 were not found in any source checked.** Nothing turned up as stated, after `q -> 1/q` or
reindexing, or as a single-sum, Bailey-pair or Nahm-sum equivalent. This includes Lovejoy's *Bailey pairs and
indefinite quadratic forms* (§4a), which I read after the referee asked. They are now proved in `RESULTS.md`.

The proof applies known Bailey machinery (§4b). Only the application appears new.

The search covered about 50 web and arXiv queries, 46 local PDFs (grepped as text) and
17 arXiv downloads.

Sources of the entries below:

- **Read myself:** AvEH, the Zagier passage, Lovejoy (2014, 2022), BIS §2, and the Dousse–Jouhet–Konan abstract.
- **Reported by the search subagent:** the other entries. I checked the Bressoud-polynomial identification
  algebraically. The arXiv ids `26xx.xxxxx` are as the subagent gave them, and I did not open them.

## 1. Andrews–van Ekeren–Heluani (N = 1), read in full where relevant

G. E. Andrews, J. van Ekeren, R. Heluani, *The singular support of the Ising model*, arXiv:2005.10769 (IMRN 2023).
(arXiv:2005.10769).

- **Theorem 1 / Theorem 4 (1.12.2).** `sum_{k1,k2} q^{4k1^2+3k1k2+k2^2}(1 - q^{4k1+2k2+1})/((q)_{k1}(q)_{k2})` is the
  Ising vacuum character `sum q^{2m^2}/(q)_{2m}`. They also prove two companion identities for the characters of
  `V_{1/2}` and `V_{1/16}`.
- **Method (§4).** Two polynomial families, `S_n = sum_k q^{2k^2}[n-k;2k]` and a double-sum `T_n` built from
  `[n-3k-m;k][n-4k-m;m]`, are shown equal with RISC qMultiSum. Both satisfy the order-8 recurrence (4.3.1), and the
  initial values agree.
- **Why it does not dualize to D1.** Their finitization is of the Nahm sum itself, not of the Bailey form
  `sum_L q^{C(L+1,2)} beta_L`. Its `q -> 1/q` image is not D1.
- **Relation to our proof.** The proof in `RESULTS.md` is a different, computer-free route. It works on the Bailey
  form and uses a half Bailey step instead of a finitization.

## 2. The matrix in the literature

- **Zagier**, *The dilogarithm function* (Frontiers in Number Theory, Physics and Geometry II, Springer 2007).
  Checked in a local copy of Zagier's paper.
  - `[[8,3],[3,2]]` is one of the 22 rank-two matrices with a torsion solution, with `L(xi_A)/L(1) = 3/2`. Zagier
    lists them "and their inverses".
  - For matrices not in the all-torsion sublist, Zagier "never" finds a modular `f_{A,B,C}`.
  - `A_{1/7} = (1/7)[[8,-3],[-3,2]]` is `[[8,3],[3,2]]^{-1}` with the coordinates swapped. So N = 7 is the Zagier
    dual of AvEH, which matches the `q -> 1/q` duality N <-> 8-N of `proof_n567.md` §6.
- **Hakimoglu-Brown**, arXiv:2611.12868: classification of individually modular rank-two Nahm sums. Neither matrix
  appears, which is consistent with Zagier. It does not treat linear combinations.
- **Zagier-duality papers**: L. Wang 2411.09701; Shi–Wang 2607.23257; Cao–Wang 2412.15767; Xia 2609.08816. None
  contains `A_{1/7}`.
- **Vlasenko–Zwegers**, *Nahm's conjecture: asymptotic computations and counterexamples* (local copy): only the
  families `[[a,1-a],[1-a,a]]` and similar.

## 3. Papers citing AvEH

The subagent went through the Semantic Scholar list of 20 citing papers. None proves a q-series identity for the
`[[8,3],[3,2]]` or `1/7` sums, and none gives another proof of AvEH.

- **Salazar** 2306.07920 (J. Algebra 2024): refined characters as Nahm-type sums for `[[8,3],[3,2]]`, proved by
  Gröbner bases.
- **Salazar** 2405.07126.
- **Jiménez-Pastor–Uncu** 2402.04392: factorial-basis method; Example 5.6 is a toy recurrence modelled on AvEH.
- **Li–Milas, Kanade–Russell 2010.01008, Tsuchioka, Linshaw–Song, Capparelli–Meurman–Primc, Adamović–Möller,
  Guo 2610.15587, Hakimoglu-Brown 2609.28509**: these cite AvEH for VOA or partition context only (judged from the
  abstracts).
- **Closest method:** Uncu–Zudilin, *Reflecting (on) the modulo 9 Kanade–Russell identities*, SLC 85 (2021),
  2106.02959. It reflects finite forms under `q -> 1/q`, and the reflected identities were later proved by Xia,
  2609.24129.

## 4. Bailey pairs and finite sums

- **D1 inner sums are Bressoud polynomials.** Bressoud's
  `G(N,M;a,b,K) = sum_j (-1)^j q^{Kj((a+b)j+a-b)/2}[M+N;N-Kj]` gives `sum_s (-1)^s q^{-s^2+s}[2L;L+2s] = G(L,L;-1,0;2)`.
  I checked this algebraically: put `s = -j`.
  - The AvEH-side sum is `G(L,L;3,2;2)`.
  - Berkovich–Warnaar, TAMS 357 (2005), math/0302320, §9.1, give `G(L;a,b,K;1/q) = q^{-L^2} G(L;K-b,K-a,K;q)`,
    which is our `q -> 1/q` duality.
  - Both cases lie outside Bressoud's range `1 <= a+b <= 2K-1`. Berkovich–Dhar 2402.15886 does not cover them.
- **D2 class sums** are of the same ABBBFV/Bressoud type with K = 4 (`D_{4,1}`), per the subagent's checks for
  small `l`.
- **Slater's pairs.** McLaughlin–Sills–Zimmer, *Rogers–Ramanujan–Slater type identities*, EJC DS15, Tables 5 and 6:
  - `alpha_{2s} = (-1)^s q^{3s^2+s}`, `beta_n = 1/((q)_n(q;q^2)_n)` is Slater's C(1) (behind S61, Rogers mod 14). This
    is (B1) of `proof_n3.md`.
  - `alpha_{2s} = (-1)^s q^{s^2+s}`, `beta_n = q^{C(n,2)}/((q)_n(q;q^2)_n)` is C(5), the dual of C(1). This is (B1').
  - The D1 pair (`c = -1`) is the inverse of a full Bailey step from C(1). The subagent noted that substituting it
    into D1 diverges. **The proof in `RESULTS.md` avoids this:** it inverts only the half step (weight `q^{n^2/2}`)
    from C(5), which keeps the double sum absolutely convergent.
- **Sills**, *Finite Rogers–Ramanujan type identities*, EJC 10 (2003) #R13: Identity 3.39 (`sum q^{2j^2}[n;2j]`),
  single-sum finitizations only.
- **Checked, no D1/D2:**
  - Andrews–Warnaar (Bailey transform and false theta);
  - Warnaar, *Partial theta functions I*;
  - Andrews, *q-orthogonal polynomials*;
  - Andrews, *Bailey pairs with free parameters*;
  - Bressoud–Ismail–Stanton (change of base);
  - Schilling–Warnaar (conjugate Bailey pairs);
  - Berkovich–McCoy–Schilling (N=2 supersymmetry and Bailey pairs);
  - Lovejoy, *A Bailey lattice*;
  - Agarwal–Andrews–Bressoud (Bailey lattice);
  - Patkowski 2004.12044;
  - Chen–Yin 2610.00967;
  - Sun–Wang 2604.00847;
  - Wang–Zeng 2502.19309 (partial Nahm sums, including indefinite matrices). Their 14 lattices do not include the
    indefinite form `(1/8)[[1,3],[3,1]]` that D1 becomes in the variables `j = L-2s`, `k = L+2s`.
- **Not reached:** Storzer's thesis; Mizuno (symmetrizable matrices); the full KKMM texts; Andrews' Hecke-type papers
  beyond the local collection.

## 4a. Lovejoy, *Bailey pairs and indefinite quadratic forms* (read)

J. Lovejoy, J. Math. Anal. Appl. 410 (2014) 1002–1013. It is not on arXiv; the PDF is from the author's homepage, in
the author's homepage. The sequel, *... II. False indefinite theta functions*, Res. Number Theory
8:24 (2022), is in the same folder.

- **What it does.** Theorems 1.1–1.5 give Bailey pairs relative to `1` and to `q` with
  `alpha_n = q^{(K+1)n^2+(m+1)n} sum_{|j|<=n} (-1)^j q^{-((2k+1)j^2+(2l+1)j)/2}` (and three similar shapes),
  `K, k >= 1`. The `beta_n` are positive multisums.
- **How.** Bailey chain, then the dual pair (Lemma 2.5, `alpha_n -> a^n q^{n^2} alpha_n(1/a,1/q)`), which gives pairs
  (3.9) with *negative* quadratic `alpha_n = (-1)^n(q^{(-(2k-1)n^2-(2l+1)n)/2} + ...)`. Then Lemma 2.4 (b -> 0,
  relative to q) and more Bailey-lemma steps.
- **Identities.** Theorem 1.6 gives multisum = `f_{a,b,c}(x,y,q)/(q)_oo` (Hecke-type indefinite theta series, i.e.
  mock theta functions), all through specializations of (1.27).
- **Relation to D1.**
  - D1 is not there.
  - The D1 pair `alpha_{2s} = (-1)^s q^{-s^2+s}`, supported on even `r` with exponent `-r^2/4 + r/2`, is not one of
    his pairs: (3.9) has `-(2k-1)n^2/2` with `k >= 1` and full support.
  - D1's weight `q^{C(L+1,2)}` is not a (1.27) specialization.
  - D1 sums to a theta quotient, not a mock theta function.
- **Related method.** The D1 pair *is* a Lovejoy-style dual: it is the dual (Lemma 2.5) of the pair
  `alpha_{2s} = (-1)^s q^{5s^2-s}`, which is BIS (S3) applied to Slater's C(1). The D2 pair is the analogous dual
  relative to `a = q`. Part II (false indefinite theta functions, sign functions in place of `(-1)^j`) does not
  contain D1 or D2 either.

## 4b. Known Bailey machinery used by the proof

- **The half step** `rho_1 -> oo`, `rho_2 = -q^{1/2}` (a = 1) and `rho_2 = -sqrt(aq)` (a = q) is classical:
  Bressoud–Ismail–Stanton, *Change of base in Bailey pairs*, Ramanujan J. 4 (2000) 435–453, §2, (S3) and (S2)
  (Bressoud–Ismail–Stanton). BIS call (S2) "the square root of
  (S1)".
- **Inverse steps.**
  - BIS §2 notes that Bailey's lemma is its own inverse under `rho_i -> aq/rho_i`, so the inverse of (S3) is the
    Bailey lemma with `rho_1 -> 0`.
  - BIS Theorem 2.2 inverts their base-change Theorem 2.1.
  - Dousse–Jouhet–Konan, *Bilateral Bailey lattices and Andrews–Gordon type identities*, SIGMA 21 (2025) 032,
    arXiv:2307.02346, give bilateral Bailey lattices, including the inverses of Lovejoy's Bailey lattices.
- **Dual pairs:** Andrews, Pacific J. Math. 114 (1984); Lovejoy (2014) Lemma 2.5.

## 5. Fermionic forms of the Ising vacuum character

Known forms:

- `sum_{n even} q^{n^2/2}/(q)_n`;
- Jackson–Slater;
- the 8-fold E8 form (Kedem–Klassen–McCoy–Melzer, Warnaar–Pearce);
- AvEH's 2-fold sum.

None uses an indefinite form like `(j^2+6jk+k^2)/16`. The new forms from `RESULTS.md` are

    JS(q) = (q^{1/2};q)_oo/(-q^{1/2};q)_oo * sum_{n,k} Q^{(n+k)^2}/((Q;Q)_{2n}(Q;Q)_{2k})     (Q = q^{1/2})

and D1 itself.

## 6. Classical results used in the proofs (standard)

- **Bailey inversion:** Andrews, *Multiple series Rogers–Ramanujan type identities*, Pacific J. Math. 114 (1984).
- **Andrews' q-analogues of Gauss's second theorem and of Bailey's 2F1(1/2) sum:** G. E. Andrews, *On the q-analog of
  Kummer's theorem and applications*, Duke Math. J. 40 (1973) 525–528, (1.8) and (1.9) (copy in
  Andrews 1973). These are Gasper–Rahman, *Basic Hypergeometric Series*, (II.11) and (II.10).
  (II.11) is written with `a^2, b^2`, and we use `a^2 = q^{-n}`, `b^2 = q^n`. The two instances used are also
  re-proved by certificates in `certs.py`.
- **Euler's identities, the q-binomial theorem, Gauss's** `sum (-1)^a [2N;a] = (q;q^2)_N`**, the Jacobi triple
  product, and Cauchy's identity** `sum x^{m^2+mK}/((x)_m(x)_{m+K}) = 1/(x)_oo` (the q-Gauss sum with `a, b -> oo`).
