# Referee report: exact formula for $N(m,n)$ at fixed rank (`rank_exact_N6.md`)

*Note (on committing): the referee's own scripts and their `*_output.txt` files were kept out of the repository. Only the report is committed here.*

All code in this folder is mine. It was written from the statements in rank_exact_N6.md, and none of the author's scripts are imported. Run each script from this folder with `../../../../.venv/bin/python <script>`. Every script has a matching `*_output.txt`.

| item | verdict |
|---|---|
| 1. Decomposition | **correct** |
| 2. Lemma 2 (transformation at every cusp) | **correct**: re-derived by hand and confirmed to about $10^{-29}$ at 12 cusps |
| 3. Theorem 1 (principal part, Bessel evaluation, pole cancellation) | **correct** |
| 4. Convergence (Rademacher weight 0; Lemmas 4 and 5) | **correct**, apart from routine steps that are genuinely routine. Two **minor** wording issues. Corollary 3 for general $m$ is a small **gap**, but the result is already known. |
| 5. Numerics | **correct**: my independent implementation reproduces the author's tables digit for digit |
| 6. Novelty | **overstated.** The literature claims hold up. But the "trivial" formula is *also* a single absolutely convergent series in $k$, and it converges faster in practice. |

**Overall verdict.** The mathematics is correct. Theorems 1 and 2 hold, and the proof is complete apart from standard analytic bookkeeping. The result is new as stated. Its significance is modest: it is a technically clean extension of Cesana's theorem to $N=6$, one value in her excluded family. As a formula for $N(m,n)$ it adds little over substituting Rademacher's series into the finite pentagonal sum.

---

## 1. Decomposition: correct

`check_decomp.py` checks the following.
- The Atkin–Swinnerton-Dyer generating function matches brute-force rank counts for every partition with $n\le32$, for all $m$.
- I re-derived the decomposition: complete the square, write the partial theta as false theta plus full theta minus a finite sum, and use Euler to make the full theta a single monomial of exponent $\le0$. The Theorem 2 coefficient identity, with $a\in\{2m\mp1\}$, $s_a=\pm1$, $\psi^{(a)}$ and the shifted $p$-terms, holds in exact arithmetic for $0\le m\le15$ and $1\le n\le300$, with zero mismatches.
- The four displayed cases $N(0,\cdot)$, $N(1,\cdot)$, $N(2,\cdot)$, $N(5,\cdot)$ hold exactly. So does $\psi^{(a)}=c_a\psi_b$ for odd $a<120$.
- After cancellation, the number of surviving $p$-terms is $1,0,0,1,2,2,3$ for $m=0,\dots,6$ and $18$ for $m=30$, as claimed.

## 2. Lemma 2: correct

**Derivation.** I re-derived Lemma 2 by hand along the author's route.
- With $t=z/12k$, the Fourier transform of $\operatorname{sgn}(x)e^{-\pi tx^2}$ is $\frac{i}{\pi\sqrt t}\,\mathrm{PV}\!\int\frac{e^{-\pi x^2/t}}{x-\xi}dx$. This is the convolution of $\widehat{\operatorname{sgn}}=1/(\pi i\xi)$ with the Gaussian.
- The substitution $x=y/12k$ produces $\sqrt{12kz}$. Regrouping by classes mod $12k$ gives the cot form.
- For Lemma 3, I recomputed the Fourier series of $e^{i(\theta-\pi)y}$ on $(0,2\pi)$: its coefficients are $\sin(\pi y)/(\pi(y-\mu))$.
- Pairing $\nu\leftrightarrow 12k-\nu$ gives $-24ik\sum_{0<\nu<6k}\psi(\nu)e(h\nu^2/24k)\,\kappa_{k,\nu}$.
- With Apostol's $\eta$ transformation, $1/\eta=e(-h/24k)\,\omega_{h,k}\,z^{1/2}e^{\pi/12kz}F_p(q_1)$. The constant comes out as exactly $\omega_{h,k}e(-h/24k)/\sqrt{12k}$.

**Numerics** (`check_lemma2.py`, 30 digits). The PV is computed by folding about each integer, which leaves an analytic integrand.
- I compared $\Psi/\eta$ from the $q$-series with the right side of Lemma 2, for $\psi_1$ and $\psi_3$, at $h/k\in\{0/1,1/2,1/3,1/4,3/4,5/6,2/5,4/9,5/12,7/12,3/8,10/11\}$ with complex $z$. The largest relative error is $1.5\times10^{-29}$. These cusps include $k$ divisible by 4, 6, 8, 9 and 12, which the author did not test.
- Lemma 3 holds to $3\times10^{-29}$, and (4.1) to $7\times10^{-29}$.

The analytic steps in the derivation are routine:
- Poisson summation at a point where the periodised BV function is continuous;
- extending from $z>0$ to complex $z$ by analytic continuation, since both sides of the final cot form are holomorphic in $\operatorname{Re}z>0$;
- regrouping the $\mu$-sum. Its terms are $O(1/\mu)$, its coefficients are periodic with mean zero ($G(0)=0$ and $\sum_{\mu \bmod L}G=0$), and the regrouping is a finite rearrangement of symmetric partial sums.

## 3. Theorem 1: correct

- **Principal-part extraction.** On $K_k$ we have $\operatorname{Re}V=1$, so $|e^{\pi V(1-y^2)/12}|=e^{\pi(1-y^2)/12}$, which is bounded.
  - Only $\ell=0$ and $|y|<1$ give $c=(1-y^2)/24>0$.
  - The split $e^{\cdots}=(e^{\cdots}-1)\mathbf 1_{|y|\le1}+\phi_E$ is legitimate. $\phi_E$ is continuous at $|y|=1$: it equals 1 from both sides. So its PV against the simple poles of $\kappa$ at $\pm1$ exists. Those poles are genuine, because $\sin(\pi\nu/6k)\ne0$.
  - $(e^{\cdots}-1)$ vanishes linearly at $\pm1$, so $P$ is a proper integral.
- **Bessel evaluation.** I checked the full-circle integral independently of any residue argument (`check_bessel.py`). I mapped $K_k$ to $\operatorname{Re}w=k$ (clockwise on $K_k$ becomes upward on the line) and integrated numerically with `quadosc`. This confirmed
  $$\frac ik\oint\big(e^{2\pi c/(kz)}-1\big)e^{2\pi\hat nz/k}dz=\frac{2\pi}{k}\sqrt{c/\hat n}\,I_1\big(4\pi\sqrt{c\hat n}/k\big)$$
  to $10^{-31}$ in four cases, with the correct sign and orientation. The "$-1$" piece integrates to 0.
  - The $h$-sum gives $A_k(\hat n+(1-\nu^2)/24)$, and these arguments are integers.
  - The $k=1$ kernels $\cos(\pi y/3)/\cos(\pi y/2)$ and $1/(2\cos(\pi y/2))$ are right.
- **Pole cancellation.**
  - $\sqrt{1-y^2}\,I_1(c\sqrt{1-y^2})$ is a power series in $(1-y^2)$ with no constant term. So the integrand is analytic on $[-1,1]$.
  - Numerically, $\kappa B$ tends to the predicted limit $\sin(\pi\nu/6k)\,c_k/(\pi\sqrt{24\hat n})$ to 10 digits.
  - Sonine's integral (Corollary 3) checks to $10^{-26}$.

## 4. Convergence: correct; Lemma 4 correct

**Rademacher's weight-0 method** is applied correctly.
- The non-principal pieces vanish on the full circle: close $\operatorname{Re}w=k$ to the right, since $c\le0$.
- So long arc $=$ full circle $-$ short arc. The short-arc pieces are written in cot form, which moves all the $h$-dependence into $K_k(\lambda,\ell)$.
- The Farey-neighbour conditions are intervals in $\mp h' \bmod k$, which gives incomplete sums. Completing them costs a factor $\log k$.
- Lemma 5 gives $\sum_\lambda|Q_\lambda|\ll k\log(2+k+1/|z|)$, and the short arc contributes $(\log N)/N$.
- The assembly $R_N\ll\frac{\log N}{N}\sum_{k\le N}k_0\tau(k)\log k\,k^{-1/2}\ll N^{-1/2+\varepsilon}$ is correct, including the count $\sum k_0k^{-1/2+\varepsilon}\ll N^{1/2+\varepsilon}(\log N)^2$.
- The absolute-convergence bound $\mathfrak A_k\ll k_0k^{-3/2+\varepsilon}$ (§7.5) is also correct.
- I re-derived Lemma 5's proof (fold about $m$; split at $u=1/B$). It is correct, and the constant is harmless.

**Lemma 4** (`check_kloosterman.py`).
- *The CRT algebra.* I re-did it by hand. The phase splits as $e(X/24k)=e(uX/24k_0)\,e(wX/k_1)$. The $k_1$-part of $G$ is a quadratic Gauss sum $(\frac{wh_1}{k_1})\varepsilon\sqrt{k_1}\,e(-w(Dh_1+\lambda^2\bar h_1)/k_1)$. The multiplier $\omega_{h,k}$ contributes $(\frac{h_1}{k_1})\,e(-w(k^2-1)(h_1+\bar h_1)/k_1)$. The Jacobi symbols square to 1. The $h_1$-sum is the classical Kloosterman sum $S(A,B;k_1)$ with $A=-w(k^2+24\hat n)$ and $B=-w(\lambda^2+k^2-1+24\ell)$, so $(A,k_1)=(24\hat n,k_1)$.
  - Remark: $B$ does not depend on the class $a$. The subscript in $B_a$ is unnecessary but harmless.
- *A sharp numerical test of this structure.* The structure predicts that $K_k(\lambda,\ell)/S(A,B;k_1)$ depends only on $\lambda$ and $\ell \bmod k_0$. I tested this for 16 moduli, among them $k=5,7,11,13,25,35,49,77$ with $k_0=1$ and $k=10,15,20,21,28,40,45,63$ with $k_0>1$, for $\psi_1$ ($n=1,7$) and $\psi_3$ ($n=0,5$).
  - The variation is at most $8\times10^{-14}$ in units of $\sqrt{k_1}k_0$.
  - Directly, for prime $k$ the coefficients satisfy $c_h=R\cdot e((Ah+B_0\bar h)/k)$ *exactly*. With the extra factor $(\frac hk)$ the identity fails. So the cancellation of the Jacobi symbols against the Gauss sum is real: the sum is a Kloosterman sum, not a Salié sum. This also tests the even-$k$ branch of the $\omega$ formula.
- *The bound.* Weil's bound gives the stated inequality. The largest observed value of $|K|/\text{bound}$ is $1/3$ over 56 moduli up to 128, with all $\lambda,\ell$ for $k\le24$ and samples above that.
  - $|K|/k\le18$ throughout. For 6-smooth $k$ it is at most 11, so the factor $k_0$ is an artifact of the proof.
  - The maximum, 18.0 at $k=49$ for $\psi_1$ with $n=7$, matches the author's report.

**The listed "routine" steps.** None hides a real difficulty.
- *Poisson with a jump; the Hilbert transform; continuation to complex $t$.* These are standard. The cleanest route is to prove the identity for real $z$ and continue analytically.
- *Regrouping the conditionally convergent sum.* See §2 above.
- *Fubini with PV.* The folded integrands are bounded by $\min(1,|V|u)/u$, which gives $\ll\log(2+|V|)$. Since $|V|=1/(k|z|)$, this is integrable on the circle. The principal part is proper.
- *The constant in Lemma 5.* It is absolute, by the proof given.
- *Rademacher's explicit $\omega_{h,k}$ and the Ford-circle geometry.* Both are standard and correctly quoted. The CRT test above confirms the consequences that are actually used.

**Minor issues.**
- (a) §1 and §10 say Cesana excludes "precisely" or "exactly" this case. Her hypothesis $\sqrt{N/6}\notin\mathbb Z$ excludes the whole family $N=6j^2$ ($6, 24, 54,\dots$). The present work handles only $N=6$.
- (b) **Gap in Corollary 3.** For general $m$, the first-order coefficient $\pi/2$ is verified only for $m\le200$; the Abel-sum argument is only sketched. This does not matter much: the statement is the fixed-$m$ case of Dousse–Mertens and is not new.
- (c) The asymptotic content of $T_1$ is the same as that of the trivial formula's $k=1$ term (see §6).

## 5. Numerics: correct

`check_theorem.py` implements Theorem 1 independently.
- Dedekind sums are computed by reciprocity, which I cross-checked against the definition.
- Terms with $k\le6$ use mpmath at 40 digits. Terms with $k>6$ use double-precision Gauss–Legendre with my own nodes.

Results for $K\le200$:
- $\alpha_1$ and $\alpha_3$ at $n=1,7,60,150$, and Cesana's $a_{j,6}(50)$ for $j=1..5$: all converge, with $|S_{200}-\text{exact}|<0.013$.
- $N(m,n)$ for $m\in\{0,1,2,3,5,7\}$, $n\in\{1,5,20,80,200\}$, plus $(0,400)$ and $(4,300)$: all converge, with $|S_{200}-N|<0.008$ and a tail of about $0.6$–$1.3/K$.
- My partial sums agree with the author's table to the printed digits. For example, at $(m,n)=(0,200)$ both give $-3.79$, $-0.0103$, $-0.00299$, $0.000858$ at $K=3,10,50,100$.

## 6. Novelty and significance

**Literature.**
- Cesana's Theorem 1.1 (arXiv:2303.14025, p. 3; I checked the PDF in `papers/circle/`) assumes $\sqrt{N/6}\notin\mathbb Z$. Her Köln dissertation, Theorem I.2.3 / IV.1.1, has the same hypothesis; I downloaded and checked it. Her §4 locates the problem: a pole falls on the boundary of the principal interval.
- I searched the web for exact formulas for $N(m,n)$ at fixed $m$ and found none.
  - The closest results are for rank modulo $c$: Q. Sun (arXiv:2406.06294) and Bringmann–Ono.
  - For fixed $m$ there are only asymptotics: Dousse–Mertens.
- The author's claim that no exact fixed-rank formula is published appears accurate, as far as a web search can establish.

**The trivial formula.** Here the write-up's framing is overstated. It calls the trivial formula a "double series", but its inner sum is finite (about $2\sqrt{2n/3}$ terms). With $k$ outermost,
$$N(m,n)=\sum_{k\ge1}\ \sum_{j}\pm\,\mathfrak P_k(n-s_j)\qquad(\text{plus exact }p(0)\text{ terms})$$
is a *single* absolutely convergent series in $k$, and its terms are elementary ($I_{3/2}$). I implemented it next to Theorem 2 (`check_theorem_output.txt`):
- **The $k=1$ terms have the same accuracy.** For example, $126$ vs $126$ at $(0,80)$, and $3.49\times10^7$ in both at $(0,400)$. So the claim that the new $k=1$ term "carries the asymptotics with the cancellation built in" is not a distinction.
- **The trivial series converges faster.** At $K=200$ its error is typically $10^{-5}$–$4\times10^{-4}$, against $2\times10^{-3}$–$7\times10^{-3}$ for Theorem 2. For tiny $n$ it is exact, while Theorem 2 needs $K\approx200$ to reach $<0.01$ for $N(5,1)=0$.
- **What is genuinely different.** The $k$-th term of Theorem 2 has $O(k)$ inner terms and does not depend on the size of $n$, whereas the trivial formula has $O(\sqrt n)$. This is a structural difference, not a practical one.

**What is new and correct:**
1. Cesana's theorem in the boundary case $N=6$, with all $j$, proved by direct Poisson summation. The resulting main-term Kloosterman sums are Rademacher's $A_k$, and subtracting 1 neutralises the boundary poles. This is a clean device.
2. A short Weil-type bound (Lemma 4) by CRT, using classical Kloosterman sums rather than Malishev's bound for Salié-type sums.

**Significance.** The result is correct and modest. It is a reasonable short note, along the lines of "Cesana's exact formula in the case $N=6$, with an application to partitions of fixed rank". Two caveats:
- A referee would object to presenting it as "the first exact formula for $N(m,n)$" unless the trivial single series is stated up front and the paper explains what the new formula offers beyond it.
- The claim that the method gives Cesana's theorem for every $N$ (including $N=24,54,\dots$) is unverified. If it held, it would be the more valuable statement.
