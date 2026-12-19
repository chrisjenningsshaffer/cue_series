# Referee report: Cesana's exact formula on the excluded family $N=6M^2$ (`cesana_family.md`)

*Note (on committing): the referee's own scripts and their `*_output.txt` files were kept out of the repository. Only the report is committed here.*

All code in this folder is mine. It was written from the statements in cesana_family.md and from Cesana's paper (arXiv:2303.14025, `papers/circle/`). None of the author's scripts are imported. Where possible I chose deliberately different routes:
- $A_k$ from Dedekind sums (reciprocity), not Selberg's formula;
- $p(n)$ by the parts dynamic programme, not Euler's recurrence;
- Gauss–Legendre nodes by my own Newton iteration;
- principal values by symmetric folding about each pole, not pole subtraction.

Run each script from this folder with `../../../../../.venv/bin/python <script>`. Every script has a matching `*_output.txt`.

| item | verdict |
|---|---|
| 1. Where Cesana's hypothesis enters; is it avoided? | **correct**, with a **minor** imprecision: it enters in three places, not "one point only" |
| 2. Transformation law (Lemma 2′) | **correct**: re-derived by hand; 133 numerical cases ($N=24,54,150,10$) agree to 30 digits |
| 3. Principal values, boundary/interior poles, Fubini | **correct**: the interchange at interior poles is justified by the folded bound |
| 4. Lemma 4′ (CRT + Weil, general $N$) | **correct**: re-derived $A,B$; structure and bound confirmed, including $k_0$ with the primes 5 and 7 of $M$ |
| 5. Implementation and convergence | **correct**: my independent code reproduces the author's partial sums digit for digit; $|S_{300}-a|<0.0085$ in 136 cases |
| 6. Our $k$-th term equals Cesana's | **correct**, and now much better supported. The Kloosterman sums are *identical* to hers (7505 cases). All 45 Table 1 entries match at every printed $J$, including $J=20,25,50$. A full proof still needs one finite identity, which is not written out. |
| 7. $N_{27}$ decomposition and formula | **correct** (decomposition exact for $T=3,27,75$). The "trivial formula" caveat in §8 is **mis-stated**; see item 8. |
| 8. Novelty | literature claim **holds up**. The significance is **modest**: a trivial formula exists for $a_{j,N}(n)$ itself and for $N_{27}(m,n)$, and it converges faster. |

**Overall verdict.** The mathematics is correct. Theorem F holds for every $N\ge2$ and $\hat n>0$. In particular it gives Cesana's coefficients on the whole excluded family $N=6M^2$, and so answers her open question (1). The proof is complete to the same standard as the refereed $N=6$ note, and the one new analytic point (the interior poles) is handled correctly. For generic $N$, Theorem F *is* Cesana's Theorem 1.1, written in a cleaner form. What is new is the family $N=6M^2$, the case $n=0$ with $\hat n>0$, and a short Weil-based proof of the Kloosterman bound. The key device ("subtract 1", which makes both pieces continuous at $|y|=Y$) is simple; it could be inserted into Cesana's own proof. The result is a correct, modest, clean note.

---

## 1. Where Cesana's hypothesis enters: correct, with a minor imprecision

I read §2.3 and §4 of the PDF. The hypothesis $2\sqrt{dN}\notin\mathbb Z\setminus\{0\}$, which with $d=1/24$ becomes $\sqrt{N/6}\notin\mathbb Z$, is *introduced* in §2.3 (eqs. (2.16)–(2.17)). The split is at $|x|=\sqrt{d/N}$; the poles sit at $x\in\frac1{2N}(r+2N\mathbb Z)$; and the boundary is hit iff $r=2\sqrt{dN}$. It is then *used* in three places:
- (a) the well-definedness of $I^*$ and $\tilde I$ (§2.3);
- (b) the principal part in §4.1 (pp. 33–35 of the PDF). Poles with $r<\sqrt{N/6}$ are extracted by writing $R(x)-R(r/2N)$ plus $R(r/2N)\cdot\mathrm{PV}\!\int_{-a}^{a}\cot$. If $r=\sqrt{N/6}$, that PV has its pole at an endpoint and diverges logarithmically;
- (c) Lemma 4.1 (p. 46): "a pole in $u=0$ … cannot happen since … we assumed $2\sqrt{Nd}\notin\mathbb Z$".

So "it enters at one point only" is accurate about the origin (the choice of split), but not about where it is used. This is a minor point. Two further observations:
- Even for $N=6M^2$, only the classes $r\equiv\pm M$ are affected.
- Cesana's generic case already has interior poles ($r<\sqrt{N/6}$), so the author is right that interior poles are not a new phenomenon.

**Is the hypothesis really avoided?** Yes. Cesana's principal piece is $e^{\cdots}\mathbf 1_{|x|\le a}$, which equals $1$ at the boundary, and her complementary piece also equals $1$ there. Both therefore see a boundary pole with a jump. The author instead uses
- $\phi_P=(e^{2\pi cV}-1)\mathbf 1_{|y|\le Y}$, which vanishes linearly at $\pm Y$, and
- $\phi_E=\mathbf 1_{|y|<Y}+e^{2\pi cV}\mathbf 1_{|y|\ge Y}$, which is continuous at $\pm Y$.

So no integral ever has a pole at an endpoint of its range. The added constant has $c=0$, so it integrates to zero on the full circle ($e^{2\pi\hat nz/k}$ is entire), and the main term is unchanged.

## 2. Lemma 2′: correct

**By hand.** I re-derived the law with $t=z/2Nk$ and $L=2Nk$:
- The phase is $L$-periodic, since $L^2/4Nk=Nk$.
- Poisson summation gives $\hat f(\mu/L)$, with $L^2t=2Nkz$ and $L\sqrt t=\sqrt{2Nkz}$.
- Lemma 3 with general $L$, followed by pairing $\nu\leftrightarrow L-\nu$, gives $\sum_\lambda G\cot=-2iL\sum_{0<\nu<Nk}\psi(\nu)e(h\nu^2/4Nk)\kappa_\nu$. Here $\psi(Nk)=0$, because $Nk\equiv-Nk\pmod{2N}$ and $\psi$ is odd.
- So $\Psi=(2Nkz)^{-1/2}\sum\psi\,e(\cdot)\,\mathrm{PV}\!\int e^{-\pi y^2/2Nkz}\kappa$.
- With $\eta^{-1}=e(-h/24k)\,\omega_{h,k}\,z^{1/2}e^{\pi/12kz}F_p(q_1)$, the exponent becomes $\pi(1-6y^2/N)/12kz$.

This is exactly the boxed law.

**Numerics** (`check_transform.py`, 30 digits).
- The left side is computed directly from the $q$-series and the $\eta$ product, so no transformation law is used on that side. On the right side, $\omega_{h,k}$ comes from Dedekind sums, and the PV over $\mathbb R$ is computed by folding about every integer.
- Test cases:
  - $N=24$ ($j=1,2,5,12,23$) and $N=54$ ($j=1,3,27,40$), at $h/k\in\{0/1,1/2,1/3,1/4,3/4,1/6,5/6,3/8,2/9,7/12,2/5,3/7\}$, plus $4/9$ for $N=54$;
  - $N=150$ ($j=1,5,77$) at $\{0/1,1/5,2/5,3/10,7/15,1/6\}$;
  - the non-family control $N=10$;
  - two choices of $V=1/kz$: $1+0.6i$ and $0.5-0.8i$.
- Result, over 133 cases: relative error $\le4\times10^{-26}$ whenever $|{\rm LHS}|>10^{-4}$. The four larger relative errors (up to $2\times10^{-9}$) occur where $|{\rm LHS}|\le2\times10^{-7}$; their *absolute* errors are $\le6\times10^{-29}$.

## 3. Principal values: correct

- **Boundary poles $\pm M$.** $B_k(y)=\sqrt{c/\hat n}\,I_1(4\pi\sqrt{c\hat n}/k)$ is a power series in $c=(1-y^2/Y^2)/24$ with no constant term, so it is analytic and vanishes linearly at $\pm Y$. Hence $\kappa B_k$ is analytic at $\pm M$, and no PV is needed there. On the circle, $|\phi_P(Y-u)\kappa|\ll\min(|V|u,1)/u$, which is integrable in $u$, with integral $\ll\log(2+|V|)$.
- **Interior poles $1,\dots,M-1$.** These are genuine simple poles; in general $\sin(\pi m(1-\nu/Nk))\ne0$. Folding about $m$ gives the integrand $(\phi\kappa)(m+u)+(\phi\kappa)(m-u)$. Its singular part is $\propto(\phi(m+u)-\phi(m-u))/u$. Since $\phi_P$ is Lipschitz in $y$ with constant $\ll|V|$ (note $\operatorname{Re}V=1$, so $|e^{2\pi cV}|\le e^{\pi/12}$) and is bounded, the folded integrand is $\ll\min(|V|,1/u)$. This holds even when the fold reaches the kink at $Y$ (generic $Y$). Hence:
  - the double integral over $u\in(0,\tfrac12)$ and $z\in K_k$ is dominated by $\oint_{K_k}\log(2+|V|)\,|dz|<\infty$, since $|V|=1/(k|z|)$ has only a logarithmic singularity at $z=0$;
  - Fubini applies to the folded form, and after the $z$-integration the folded form reassembles into $\mathrm{PV}\!\int\kappa B_k$.

  **So the PV/Fubini interchange at the interior poles is justified.** It is the same estimate that the $N=6$ referee accepted for $E^{(0)}$.
- **Non-principal pieces.**
  - $\phi_E$ and $\phi_\ell$ are continuous and piecewise $C^1$, with Gaussian decay $e^{\pi/12}e^{-\pi y^2/2N}$ (since $\pi/(12Y^2)=\pi/2N$). So Lemma 5 applies with $L=2Nk$ and constants depending on $N$.
  - Their full-circle integrals vanish, since $c\le0$ for each fixed $y$. The $\ell\ge1$ terms have $c(y)-\ell<0$.
- **Implementation check.** My folding quadrature and the author's pole subtraction agree to every printed digit (§5). Doubling the nodes at $k=1$ changes a term of size $6.5\times10^{18}$ by $4\times10^{-22}$.

## 4. Lemma 4′: correct

**By hand.** On the class $\nu=j_i+2Ns$, $m_\nu=m_{j_i}-j_is-Ns^2$. Write $W=\overline{24k_0}\bmod k_1$, so that $\bar k_0=24W$.
- The $k_1$-Gauss sum has leading coefficient $24WNh$, which is invertible because $(k_1,6N)=1$.
- The $h$-dependent exponent is $-24W\,\overline{4N}(hj_i^2+\lambda^2\bar h)$. Combined with $-24Whm_{j_i}$, the class dependence cancels, because $m_{j_i}+j_i^2/4N=\hat n+1/24$.
- The multiplier contributes $(\tfrac{h}{k_1})\,e(W(h+\bar h)/k_1)$: we have $k^2-1\equiv-1$ and $Y\equiv h+\bar h\pmod{k_1}$. The Jacobi symbols cancel.
- The result is a classical Kloosterman sum $S(A,B;k_1)$ with
$$A\equiv-W\cdot(24Nn+6j^2-N)\bar N\ (=-W\cdot24\hat n),\qquad B\equiv W(1-24\ell-6\bar N\lambda^2).$$
  This agrees with the author's $A$ (using $k^2\equiv0$). The gcd is $(A,k_1)=(24\hat nN,k_1)$.
- Weil's bound, together with the trivial bound $\le C_\psi k_0\cdot\varphi(k_0)$ for the $k_0$-part, gives the stated inequality.

**Numerics** (`check_kloosterman.py`).
- (a) **Prime $k=p\nmid6N$**, for $N=24,54,150,294$: the summand equals $R\,e((Ah+B\bar h)/p)$ with my *predicted* $A,B$, to $5\times10^{-14}$, in 77 cases. Inserting an extra $(\tfrac hp)$ destroys the identity: the deviation is then $2.00$. So these are Kloosterman sums, not Salié sums.
- (b) **Composite $k=k_0k_1$ with $k_0>1$.** This includes $k_0$ divisible by $5$ ($N=150$) and by $2,3$ ($N=294$), and $k_0=9$. The ratio $K_k(\lambda,\ell+k_0t)/S(A,B_t;k_1)$ is independent of $t$ to $5\times10^{-14}$ over 19 moduli, all with $K\ne0$. This tests the $k_0\times k_1$ factorisation, including the $\omega_{h,k}$ factorisation that the author did not re-derive.
- (c) **Bound.** Over 50 moduli up to $125$ ($N=24,54,150,294$): $\max|K|/\text{bound}=0.93$, at the prime $k=101$, so Weil is nearly sharp; and $\max|K|/k=6.5$. As at $N=6$, the factor $k_0$ is an artifact of the proof.

**A remark on the test cases.** For $N=24$ and $54$ the primes of $6N$ are just $\{2,3\}$, so "$k_0$ with primes of $M$" first appears at $N=150$. The author tested $N=150$; I also tested $N=150$ and $294$.

## 5. Independent implementation: correct

`check_formula.py` covers 136 cases:
- $N=24$: $j\in\{1,2,3,5,7,11,12,13,17,23\}$ with $n\in\{1,30,150,400\}$, plus $n=0$ for every $j=3..23$;
- $N=54$: $j\in\{1,2,3,4,9,18,26,27,28,41,53\}$ with $n\in\{1,60,250,400\}$, plus five values with $n=0$;
- $N=96$ and $150$;
- the non-family controls $N=10$ and $35$.

Results:
- $\max|S_{300}-a|$: $0.0084$ ($N=24$), $0.0043$ ($N=54$), $0.0027$ ($N=96$), $0.0061$ ($N=150$), $\le0.0042$ for the controls.
- $n=0$, $j>M$: within $0.0065$ of $1$.
- My partial sums agree with the author's tables to all printed digits. For example, at $(24,1,400)$ both give $-76.5,\ 0.0234,\ 4.2\times10^{-4}$ at $K=3,10,50$; at $(54,27,200)$ both give $-5.35,\ 0.0738,\ 0.0154$.
- The tail behaves like $C/K$, as claimed.

**Side observations.**
- `check_n0_generic.py`: $n=0$ also works at *non-family* $N$ whenever $\hat n>0$ (e.g. $N=10,8,35$; within $0.003$ of $1$ at $K=300$). Cesana's Remark (1) ("does not hold for $n=0$") is therefore over-cautious, and the author's added case $n=0$, $\hat n>0$ is genuine.
- `check_trivial.py` (2): at the excluded $\hat n=0$ ($j=M$, $n=0$), the $\hat n\to0$ limit of the formula, $B_k\to2\pi c/k$, also *appears* to converge to $a=1$ ($0.997$ at $K=200$ for $N=6,24,54$), although the proof does not cover it. This could be mentioned as a remark.

## 6. Equality with Cesana's $k$-th term: correct, strongly supported

The author checked only $J=1,3$ for three entries. I did three things.

1. **All of Table 1.** All 9 entries at all 5 printed cutoffs $J=1,3,20,25,50$ agree to every printed digit: 45 out of 45. For example, $a_{1,3}(3)$ at $J=50$: mine $2.052693\ldots$, hers $2.0527$; $a_{5,8}(18)$ at $J=25$: $215.98934\ldots$, against her "$215,9893$" (a typo for $215.9893$).
2. **A reduction to a finite identity.** With $x=y/2N$:
   - her kernel $\cot\pi(-\frac xk+\frac\kappa k+\frac r{2Nk})$ is $-\cot\frac{\pi(y-\lambda)}{2Nk}$ with $\lambda=2N\kappa+r$, and her $\frac1{24}-Nx^2$ is our $c(y)$;
   - the cot form (4.1) of our $k$-th term is a sum over all $\lambda\bmod 2Nk$. The terms $\lambda$ and $-\lambda$ contribute equally;
   - $G_{h,k}(\lambda)=0$ for $\lambda\equiv0,N\pmod{2N}$. I checked this in 19364 cases ($\max|G|=2\times10^{-15}$).

   So our sum collapses to her range $1\le r\le N-1$, $0\le\kappa<k$, and the prefactors match exactly provided that
   $$\sum_h\omega_{h,k}\,e\big(-(\hat n+\tfrac1{24})h/k\big)\,G_{h,k}(2N\kappa+r)=\sqrt{2Nk}\;K_{k,j,N}(n,r,\kappa).$$
3. **That identity, numerically.** I implemented her $K_{k,j,N}$ literally from (1.4), (2.2), (2.3) and (2.6), with $\chi_{j,r}=\nu_\eta(M)\psi_{j,r}(N,M^{-1})$ and $M=M_{h,k}$. The ratio is exactly $1$ (to $9\times10^{-11}$) in all 7505 nonzero cases: $N\in\{3,8,10,24,54\}$, $k\le12$, all $r$ and $\kappa$.

The termwise equality is therefore reduced to a finite identity between two expressions for the same Weil-representation coefficient, and that identity is confirmed numerically. It should follow from comparing the two (both valid) transformation laws, but neither the author nor I wrote that proof. The author's "checked numerically, not proved" remains accurate; the evidence is now much stronger.

**Consequence for §5 of RESULTS.** For generic $N$, Theorem F is *the same series* as Cesana's Theorem 1.1. "Why the formula is simpler" is therefore a statement about the presentation: a sine kernel, Rademacher's $A_k$, and a Weil proof in place of Malishev. It is not a different formula. The write-up should say so.

## 7. $N_{27}$: correct; the caveat is mis-stated

- **Generating function.** It agrees with Waldherr (IJNT 2013, (1.1); in `papers/circle/`), with $T=2k-1$, so $T=27$ is Garvan's $k=14$. Completing the square gives $N=2T$, and $N=6M^2$ forces $T=3M^2$ with $M$ odd. This is correct.
- **Decomposition** (`check_higher_rank.py`). I re-derived it myself: partial theta $=$ false $+$ full $-$ finite, with the finite range $-c/2T<i\le0$. The identity holds in exact integers with 0 mismatches for $T=3,27,75$, $0\le m\le15$, $1\le n\le300$ (14400 cases).
- **Theta piece.** The Jacobi triple product computation is correct. The piece vanishes iff $c\equiv T\pmod{2T}$ (the $c=27$ row gives $10^{-18}$).
- **Theorem T** at $N=54$ (15 cases) converges, with $|S_{200}-\alpha|\le0.0042$ and imaginary parts $\le10^{-18}$. At $N=6$ it returns $0$.
- **Full $N_{27}(m,n)$ formula**, for $m\in\{0,1,3,13,14,26,40\}$ and $n\le300$: $\max|S_{200}-N_{27}|=0.0078$. My values match the author's; for example, at $N_{27}(0,300)$ both give $0.135$ at $K=10$ and $0.00129$ at $K=200$.

**Mis-statement in §8 ("Remains", last bullet).** RESULTS says that a trivial formula "would need the exact formula for the restricted-partition piece, plus finitely many $p$'s". That is wrong. Directly from Garvan's generating function,
$$N_T(m,n)=\sum_{k\ge1}(-1)^{k-1}\big[p(n-e_k)-p(n-e_k-k)\big],$$
a finite sum of about $2\sqrt{2n/T}$ partition numbers: 8 terms at $n=300$. The restricted-partition piece appears only in the author's decomposition. Inserting Rademacher's series gives a single series in $k$ (`check_trivial.py` (1b)). Its error at $K=200$ is $3\times10^{-6}$–$4\times10^{-4}$, against $\le7.8\times10^{-3}$ for the author's formula.

**A further minor point.** The §6 heading "Even $j$ at $M$ even" should read "$j\equiv0\pmod M$". The identity $F_{Mi,6M^2}=\Psi[\mathbf 1_{i\,(12M)}-\mathbf 1_{-i\,(12M)}]$ is correct, but "$j$ even" coincides with "$M\mid j$" only when $M=2$.

## 8. Novelty and significance

**Literature.**
- Semantic Scholar lists exactly the three citing papers the author names (2307.05120, 2505.15236, 2509.21202). None treats $N=6M^2$.
- My web searches (Dec 2026) for exact formulas for false-theta/$\eta$ quotients, singlet characters, and fixed-$m$ Garvan ranks found nothing new. The closest items are Sun's arXiv:2406.06294 (rank modulo $p$) and asymptotics for $k$-ranks at fixed $m$ (arXiv:2110.11174).
- The claim that nobody since Cesana has treated the excluded family appears accurate.

**The trivial formula.** It applies to the main theorem itself, not only to the applications. For every $N$,
$$a_{j,N}(n)=\sum_{\nu\ge1}\psi_j(\nu)\,p\big(n+\tfrac{j^2-\nu^2}{4N}\big)$$
is a finite sum (1 to 9 terms in my cases), so a single Rademacher-type series in $k$ exists trivially, and it converges faster (`check_trivial.py` (1a)). For example:
- $a_{27,54}(250)$: at $K=200$ the error is $1.1\times10^{-4}$, against $3.8\times10^{-3}$ for Theorem F;
- $a_{4,54}(1)$: $3\times10^{-5}$ against $2.9\times10^{-3}$.

This caveat applies equally to Cesana's paper. The value of Theorem F is structural, a circle-method formula for a mixed false modular form, not computational. RESULTS mentions the trivial formula only for $N_{27}$, and there incorrectly. It should state it up front for $a_{j,N}(n)$.

**What is new and correct:**
1. Cesana's exact formula on the whole excluded family $N=6M^2$, for every $j$ and every $\hat n>0$. This answers her open question (1). The answer is that nothing goes wrong once the split is made continuous ("subtract 1").
2. The case $n=0$ with $\hat n>0$, which her Remark (1) excludes, and which holds also at generic $N$.
3. A short CRT + Weil proof of the Kloosterman bound with classical Kloosterman sums, in place of Malishev's Salié-type bound.
4. A cleaner presentation of her series: a sine kernel and Rademacher's $A_k$. It is termwise equal to hers (item 6).

**Significance.** Correct and modest. As a short note ("Cesana's formula without the hypothesis $\sqrt{N/6}\notin\mathbb Z$"), it would be acceptable. Before circulating it:
- state that, for generic $N$, it reproduces Cesana's series;
- state the trivial finite-sum formula, and correct the §8 description of it;
- drop or downplay the $N_{27}$ "application", which adds nothing beyond the trivial formula;
- reword "enters at one point only".

## Files

| file | content |
|---|---|
| `ref_lib.py` | independent core: $p(n)$, Dedekind sums, $A_k$, exact coefficients, Theorem F/T terms with folded PV |
| `check_transform.py` → `_output.txt` | item 2: Lemma 2′ at 133 (cusp, $N$, $j$, $V$) cases |
| `check_kloosterman.py` → `_output.txt` | items 4, 6: $G$-vanishing, prime structure, $k_0\times k_1$ factorisation, bound, equality with Cesana's $K_{k,j,N}$ |
| `check_formula.py` → `_output.txt` | items 5, 6: 136 coefficients up to $K=300$; Cesana's Table 1 at all printed $J$ |
| `check_higher_rank.py` → `_output.txt` | item 7: decomposition ($T=3,27,75$), Theorem T, $N_{27}$ formula |
| `check_trivial.py` → `_output.txt` | item 8: trivial formulas for $a_{j,N}(n)$ and $N_{27}$; the $\hat n=0$ experiment |
| `check_n0_generic.py` → `_output.txt` | $n=0$, $\hat n>0$ at non-family $N$ |
