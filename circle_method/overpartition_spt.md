# Exact formulas for the overpartition smallest parts functions $\overline{\rm spt}$, $\overline{\rm spt}_1$, $\overline{\rm spt}_2$ and $\mathrm{M2spt}$

Survey target 5 (`survey.md`). Compiled 2026-12-18.

**Update after refereeing (2026-12-19).** The gaps (G1) and (G2) of §4 and §6 are closed in `overpartition_spt_gaps.md`, refereed in `referee_overpartition_spt_gaps.md`. Theorems 2–3 are now proved, modulo published results that are cited and not re-proved. Known remaining items, none a mathematical gap:
- (G1) for Theorem 2 cites Andersen–Anderson, Cor. 5.2, an arXiv preprint (2509.02777); Hejhal, App. E, should be cited alongside it.
- Lemma 4 below (the multiplier identity) is a classical Gauss-sum computation but is verified only numerically here.
- The boxed Bessel form of Theorem 3 still needs Lemma 5 (the $p_{\rm do}$ formula) written out; the sinh form does not.
- Small errors in `overpartition_spt_gaps.md`: the sign of $\lambda$ in Lemma 4 is fixed numerically, "$k=-\frac12\equiv\frac32$" is imprecise, and the coset-bijection sentence in §3.2 is garbled (see the referee report, §§1.3, 5).
- $\overline{\rm spt}_2=\overline p_o/4$ follows in two lines from Bringmann–Lovejoy–Osburn (IMRN 2010); it is new only as a stated identity. The answer to the question of 1402.5098 §1.2 covers $k=1$ only.
- Zapata Rolón's constant (§5.4) was checked against arXiv v3 only, not the published version.

**Status (as first written; items 2 and 4 are superseded by the update above).**

1. **The main finding is structural, and it makes target 5 much easier than the survey assumed.** For every overpartition spt function, and for $\mathrm{M2spt}$, the weight-3/2 mock modular form is a multiple of a **class-number generating function**, the Zagier–Eisenstein series in disguise. It is not a Poincaré-type form with a principal part. Consequences:
   - each function equals a finite combination of Hurwitz class numbers plus a finite divisor-sum convolution of $\overline p$ (or of $p_{\rm do}$, partitions without repeated odd parts);
   - so each has an absolutely convergent exact formula, through Zuckerman's series for $\overline p$ (Theorem 1);
   - for $\overline{\rm spt}_2$ the formula is a one-liner: $\overline{\rm spt}_2(n)=\overline p_o(n)/4$, where $\overline p_o(n)$ counts the overpartitions of $n$ with odd rank.

   The identities behind Theorem 1 are all in print (Bringmann–Lovejoy 2009; Bringmann–Lovejoy–Osburn 2010; Ahlgren–Bringmann–Lovejoy 2011), but as far as I can find nobody has assembled them into exact formulas (§1).
2. **The Ahlgren–Andersen analogue holds, verbatim in shape, for $\overline{\rm spt}_1$** (Theorem 2):
$$\overline{\rm spt}_1(n)=\frac{\pi}{4\sqrt2}\,n^{1/4}\sum_{k\ge1,\ k\ \rm odd}\frac{\overline K_k(n)}{k}\Big(I_{1/2}-I_{3/2}\Big)\Big(\frac{\pi\sqrt n}{k}\Big),$$
   with no class-number term at all. Here $\overline K_k(n)$ is exactly the Kloosterman sum of Zuckerman's formula for $\overline p(n)$. The class-number part of the mock form cancels exactly against the Eisenstein part of a weakly holomorphic form.
   - $\mathrm{M2spt}$ has the same shape plus one leftover term, $(-1)^nH(8n-1)/2$ (Theorem 3).
   - $\overline{\rm spt}$ and $\overline{\rm spt}_2$ follow by adding the elementary Theorem 1 pieces.
3. **The Kloosterman sums are Salié sums** (Lemma 4, proved modulo a classical evaluation and checked numerically): $\overline K_k(n)=\sqrt k\sum_{y\bmod k,\ 4y^2+n\equiv0\,(k)}e(y/k)$. So convergence at weight 3/2 reduces to equidistribution of the roots of the quadratic congruence $4y^2+n\equiv0 \pmod k$, which has negative discriminant. That is a classical, citable input (Hooley; Duke; Goldfeld–Sarnak as in Ahlgren–Andersen §6), not new spectral work.
4. **Proof status.**
   - Theorem 1 is proved: it follows from published identities, which I re-verified to $q^{1000}$, and every closed form is checked in exact arithmetic for $n\le1000$.
   - Theorems 2–3 are proved modulo two cited or routine inputs, (G1) and (G2) in §6. They are verified numerically for all $1\le n\le 600$, with truncation at $k\le 2\cdot10^5$: the max error is $0.013$ for $\overline{\rm spt}_1$ and $0.052$ for M2spt; see §5.
5. **ospt (Andrews–Chan–Kim) and the overpartition $\overline{\rm ospt}$ have no weight-3/2 mock form.** They involve false theta functions (overall weight 1/2, mixed), so they belong to survey item 7, not here. I did not attempt them (§1.3).
6. **A side finding on the literature.** Zapata Rolón's constant $\delta_r$ (arXiv:1402.0398, Thm 1.3(ii)) disagrees with the numerics by a factor $\approx 4.3$–$4.8$ for $r=2,4,6$. For $r=2$, Theorem 1 gives the true constant $1/(8\pi)$ unconditionally, against his $0.1905$ (§5.4).

**Normalization.** I follow Jennings-Shaffer's papers (1402.5098, 1311.3680): only overpartitions whose smallest part is **not** overlined are counted, so $\overline{\rm spt}(4)=13$, $\overline{\rm spt}_1(4)=10$ and $\overline{\rm spt}_2(4)=3$. Bringmann–Lovejoy–Osburn (JNT 2009) and ABL count both kinds and get exactly twice these values ($26, 20, 6$). Subscripts 1 and 2 mean smallest part odd or even, *not* the higher-order $\overline{\rm spt}_k$ of 1402.5098. The brute-force check is in `brute.py`, $n\le16$.

**Notation.**
- $\overline P(\tau)=\sum\overline p(n)q^n=\eta(2\tau)/\eta(\tau)^2$ and $p_{\rm do}$: $\sum p_{\rm do}(n)q^n=(-q;q^2)_\infty/(q^2;q^2)_\infty$.
- $\sigma(k)$ is the divisor sum, $A(q)=\sum_{n\ge1}\sigma(n)q^n=(1-E_2)/24$, $H(n)$ is the Hurwitz class number, and $r_3(n)=\#\{n=x^2+y^2+z^2\}$.
- $\overline f(q)=\sum\overline\alpha(n)q^n=\overline R(-1;q)=4\overline P\sum_{n\in\mathbb Z}\frac{(-1)^nq^{n^2+n}}{(1+q^n)^2}$, where $\overline\alpha(n)=\overline p_e(n)-\overline p_o(n)$ is the overpartition rank parity difference (Bringmann–Lovejoy).

---

## 1. Literature check and the mock modular forms (Step 0)

### 1.1 What is published

| object | mock form (weight 3/2) | shadow (∝) | level | exact formula published? | asymptotics published? |
|---|---|---|---|---|---|
| spt (Andrews) | $12\,\mathrm{spt}(n)+(24n-1)p(n)$ | $\eta(24\tau)$ | $\Gamma_0(576)$, $\chi_{12}$ | **yes**: Ahlgren–Andersen 2016, arXiv:1504.02500 [T] | Bringmann 2008 [S] |
| $\overline{\rm spt}$ | $\overline S-\tfrac1{24}\overline P(3-E_2+4E_2(2\tau))=-\tfrac14\overline f$ (this note, from BLO 2010 Thm 4.1) | $\eta(\tau)^2/\eta(2\tau)=\sum(-1)^nq^{n^2}$ | $\Gamma_0(16)$, or $\Gamma_0(2)$ with the multiplier of $\overline P$ | no [U] | leading term implicit in Zapata Rolón ($r=2$), but see §5.4 |
| $\overline{\rm spt}_1$ | $\overline S_1+\tfrac1{24}\overline P(E_2-4E_2(2\tau))=-\tfrac18\overline f$ (ABL 2011 Prop. 4.1) | same | same | implicitly yes: ABL (4.5) with $4M+\overline f=0$ is a class-number formula, never stated as such [T] | no [U] |
| $\overline{\rm spt}_2$ | $\overline S_2-\tfrac18\overline P=-\tfrac18\overline f$ (this note) | same | same | no [U] | no; 1402.5098 §1.2 says so [T] |
| M2spt (ABL) | $\sum(-1)^n\mathrm{M2spt}(n)q^{8n-1}+\tfrac1{24}\frac{\eta(8\tau)}{\eta(16\tau)^2}(E_2(16\tau)-E_2(8\tau))=\sum H(8n-1)q^{8n-1}$ (ABL (1.17), (5.5)) | $\eta(16\tau)^2/\eta(8\tau)=\sum_{n\ge0}q^{(2n+1)^2}$ | $\Gamma_0(16)$ | implicitly yes: ABL (5.5), a class-number formula [T] | no; 1402.5098 says so [T] |
| ospt (ACK), $\overline{\rm ospt}$ (ACKO) | none; false theta (Bringmann–Mahlburg; Zapata Rolón) | — | — | no [U] | leading terms: Bringmann–Mahlburg TAMS 2014 [S]; Zapata Rolón 1402.0398 [T] |

The shadows and levels come from Bringmann–Lovejoy (PNAS 2009) and ABL §4–5, which I read [T]:
- $\overline f-4N_H$ is harmonic on $\Gamma_0(16)$, with $N_H(\tau)=\frac1{2\sqrt2\pi i}\int_{-\bar\tau}^{i\infty}\frac{\eta(w)^2/\eta(2w)}{(-i(\tau+w))^{3/2}}dw$.
- Bringmann–Lovejoy prove $\overline f(-q)=-16\mathcal H(q)-\tfrac13\Theta(q)^3$, where $\mathcal H=-\tfrac1{12}+\sum H(n)q^n$. So $\overline f$ is the Zagier–Eisenstein series up to $q\mapsto-q$ and $\Theta^3$, and has **no principal part at any cusp**.
- The $\overline{\rm spt}$ and $\overline{\rm spt}_2$ rows follow from Lemmas 1–2 below.

**Searches.**
- Web: "exact formula overpartition smallest parts", "Rademacher-type … spt overpartitions", "ospt exact formula / asymptotic expansion". They found only the Chen survey (arXiv:1707.04369, which treats only the M2spt generating function), Zuckerman/Sills-type formulas for $\overline p$, and the Bringmann–Mahlburg and Zapata Rolón asymptotics.
- Collection (the local article collection, copied to `refs/`): BLO JNT 2009, BLO IMRN 2010, ABL 2011, Bringmann–Lovejoy PNAS, ACKO, Zapata Rolón, Ahlgren–Andersen (recurrences), Andersen (Hecke-type), Garvan–Jennings-Shaffer.
- None states an exact or Rademacher-type formula for any of the four functions.

### 1.2 What this means for the program

The survey (item 5) expected that "the Ahlgren–Andersen route … should adapt at level 2 and level 16". It does (Theorems 2–3), but with a twist. For spt the mock form has a principal part, so the I-Bessel series *is* the mock coefficient. Here the mock form has **no** principal part: it is Eisenstein, so its coefficients are class numbers. The I-Bessel series comes instead from the *weakly holomorphic* correction
$$\overline h(\tau):=(2E_2(2\tau)-E_2(\tau))\,\overline P(\tau)=12\,q\tfrac{d}{dq}\overline P+E_2(2\tau)\overline P,$$
which is $12$ times the level-2 Serre derivative of $\overline P$. For M2spt it comes from the ABL form $\overline g=E(8\tau)\eta(8\tau)/\eta(16\tau)^2=q^{-1}+O(q^7)$. Both are Zagier-type weakly holomorphic forms of weight 3/2, like Zagier's $g_1$ for traces of singular moduli. Their Poincaré-series expansions are sinh-series with Salié/Zagier sums.

### 1.3 ospt

$\sum\mathrm{ospt}(n)q^n=(q)_\infty^{-1}\sum_{n\ge1}(-1)^{n+1}\big(q^{n(n+1)/2}-q^{n(3n+1)/2}\big)/(1-q^n)$ (ACK). The ACKO overpartition version is $\overline P\big[\sum(-1)^{n+1}\frac{q^{n(n+1)/2}}{1-q^n}-2\sum(-1)^{n+1}\frac{q^{n^2+n}}{1-q^{2n}}\big]$ (ACKO Prop. 2.1 [T]).
- These are one-sided ("positive") Lambert sums. Bringmann–Mahlburg and Zapata Rolón both say false theta series appear [T, abstract/intro].
- They are not weight-3/2 mock forms, so neither Theorem 1 nor Theorem 2 applies. Exact formulas would need the mixed false machinery of survey items 3 and 7.
- I made no attempt; for a follow-up, ospt is the genuinely open object in this family.

---

## 2. Theorem 1: elementary exact formulas (proved)

**Lemma 1** (Lambert-series identity; BLO IMRN 2010, eq. (4.2), rewritten). Let $U=\sum_{n\ge1}\frac{(-1)^nq^{n^2+n}}{(1-q^n)^2}$ and $V=\sum_{n\in\mathbb Z}\frac{(-1)^nq^{n^2+n}}{(1+q^n)^2}$, so that $\overline f=4\overline PV$. Then
$$2U+V=\tfrac14-4\sum_{n\ge1}\frac{nq^{2n}}{1-q^{2n}}=\tfrac1{12}+\tfrac16E_2(2\tau).$$

**Lemma 2** (BLO IMRN 2010, §5: identity (5.1) plus the $_6\phi_5$ step). Let $U_2=\sum_{n\ge1}\frac{(-1)^nq^{n^2+2n}}{(1-q^{2n})^2}$. Then
$$2U_2+\tfrac12V=\tfrac18-\sum_{n\ge1}\frac{nq^{2n}}{1-q^{2n}}.$$

Both are pure $q$-series identities with no modularity involved. BLO obtain them by differentiating twice in $x$ a bilateral Lambert-series identity (their (4.1), "[16, (4.3), corrected]") and a $_6\phi_5$ summation. I checked both to $q^{1000}$ (`identities.py`).

**Generating functions** (1402.5098, Cor. 2.8–2.9 with $k=1$; also BLO 2009 (4.2)–(4.3)):
$$\sum\overline{\rm spt}(n)q^n=\overline P\big(A(q)+2U\big),\qquad\sum\overline{\rm spt}_2(n)q^n=\overline P\big(A(q^2)+2U_2\big),$$
checked to $q^{1000}$.

### Theorem 1

For $n\ge1$ put $\varepsilon(n):=(-1)^n\big(2H(n)+\tfrac1{24}r_3(n)\big)=-\tfrac18\overline\alpha(n)$. Then:

$$\boxed{\begin{aligned}
\overline{\rm spt}_2(n)&=\tfrac18\big(\overline p(n)-\overline\alpha(n)\big)=\tfrac14\,\overline p_o(n)=\tfrac18\overline p(n)+\varepsilon(n),\\[2pt]
\overline{\rm spt}_1(n)&=\varepsilon(n)+\Big(\frac n2+\frac18\Big)\overline p(n)-3\sum_{k\ge1}\sigma(k)\,\overline p(n-2k),\\[2pt]
\overline{\rm spt}(n)&=2\varepsilon(n)+\Big(\frac n2+\frac14\Big)\overline p(n)-3\sum_{k\ge1}\sigma(k)\,\overline p(n-2k),\\[2pt]
\mathrm{M2spt}(n)&=(-1)^nH(8n-1)+n\,p_{\rm do}(n)-3\sum_{k\ge1}\sigma(k)\,p_{\rm do}(n-2k).
\end{aligned}}$$

By Gauss, $r_3(n)$ is itself a class number: $12H(4n)$ for $n\equiv1,2\ (4)$, $24H(n)$ for $n\equiv3\ (8)$, $0$ for $n\equiv7\ (8)$, and $r_3(n/4)$ for $4\mid n$. Hence $\varepsilon(n)$ equals $\tfrac12(-1)^nH(4n)$, $-3H(n)$ or $-2H(n)$ in the respective classes, as in Bringmann–Lovejoy Cor. 1.2. All four formulas are verified in exact rational arithmetic for $1\le n\le1000$ (`identities.py`, output in `identities_output.md`).

*Proof.*
- $\overline{\rm spt}_2$: by Lemma 2, $\overline P(A(q^2)+2U_2)=\overline P(\tfrac18-\tfrac12V)=\tfrac18\overline P-\tfrac18\overline f$. Then $\overline p-\overline\alpha=(\overline p_e+\overline p_o)-(\overline p_e-\overline p_o)=2\overline p_o$.
- $\overline{\rm spt}$: by Lemma 1, $\overline P(A+2U)=\overline P\big(A+\tfrac14-4A(q^2)\big)-\tfrac14\overline f$. Then $[\overline PA]_n-4[\overline PA(q^2)]_n=\tfrac n2\overline p(n)-\tfrac18\overline p(n)-3\sum\sigma(k)\overline p(n-2k)$, which follows from $q\overline P'=\overline P\cdot2(A(q)-A(q^2))$.
- $\overline{\rm spt}_1=\overline{\rm spt}-\overline{\rm spt}_2$.
- $\overline\alpha$ via $H$ and $r_3$: Bringmann–Lovejoy Thm 1.1(i).
- M2spt: ABL (1.16), (1.17) and (5.5) give $(-1)^n\mathrm{M2spt}(n)=H(8n-1)-\frac1{24}[\,p_{\rm do}(-q)(E_2(q^2)-E_2(q))]_n$, which I checked to $n=1000$. Then use $q\frac{d}{dq}$ of $\eta(8\tau)/\eta(16\tau)^2$ (ABL §5) to rewrite the $E_2(q)$ part as $n\,p_{\rm do}(n)$. $\square$

**Remarks.**
1. $\overline{\rm spt}_2(n)=\overline p_o(n)/4$ is purely $q$-series (Lemma 2 only). I have not seen it stated. A bijective proof would be nice: four times the smallest-part count of the even-smallest-part overpartitions equals the number of odd-rank overpartitions. Corollaries:
   - $\overline p_o(n)\equiv0\pmod4$;
   - BLO's congruences $\overline{\rm spt}_2(3n),\overline{\rm spt}_2(3n+1)\equiv0\ (3)$ and $\overline{\rm spt}_2(5n+3)\equiv0\ (5)$ are equivalent to the same congruences for $\overline p_o$.
2. **Asymptotics, unconditionally.** $H(n),r_3(n)\ll n^{1/2+\varepsilon}$, and Zuckerman's series gives full expansions of $\overline p(n-2k)$. In particular
$$\overline{\rm spt}_2(n)=\tfrac18\overline p(n)+O(n^{1/2+\varepsilon}),\qquad \overline{\rm spt}_1(n)\sim\overline{\rm spt}(n)\sim\frac{\sqrt n}{\pi}\,\overline p(n)\sim\frac{e^{\pi\sqrt n}}{8\pi\sqrt n}.$$
   These answer the open question in 1402.5098 §1.2 for $k=1$: asymptotics of $\overline{M2}_2-\overline{N2}_2=2\,\overline{\rm spt}_2$. Compare $\mathrm{spt}(n)\sim\frac{\sqrt{6n}}{\pi}p(n)$. The leading constants are checked in §5.4. A full asymptotic expansion, with all exponentially growing terms $e^{\pi\sqrt n/k}$, $k$ odd, is the $k$-truncation of Theorem 2 below.
3. **Typo in ABL.** As printed (in the text extraction I used), ABL write $M2-S2=\frac1{16}(\overline g(8\tau)+qR')$. The correct identity has $\overline g(\tau)$: $\overline g(8\tau)$ is supported on exponents $\equiv 0\pmod 8$, while the other terms live on $q^{8n-1}$. The version with $\overline g(\tau)$ is verified to $n=1000$ (`m2spt_test.py`). Check against the published PDF before reporting it.

---

## 3. Theorems 2–3: Ahlgren–Andersen-type formulas

**Lemma 4** (Salié form of the overpartition Kloosterman sum). For odd $k$ and $(h,k)=1$, with $\omega_{h,k}=e^{\pi is(h,k)}$,
$$\frac{\omega_{h,k}^2}{\omega_{2h,k}}=\bar\varepsilon_k\Big(\frac hk\Big)e\Big(\frac{\overline{16}\,\bar h}{k}\Big),\qquad \varepsilon_k=\begin{cases}1&k\equiv1\ (4)\\ i&k\equiv3\ (4)\end{cases}$$
(bars denote inverses mod $k$). Consequently Zuckerman's sum
$$\overline K_k(n):=\sum_{h\bmod k}^{*}\frac{\omega_{h,k}^2}{\omega_{2h,k}}e\Big(-\frac{nh}k\Big)=\sqrt k\;S_n(k),\qquad S_n(k):=\sum_{\substack{y\bmod k\\4y^2+n\equiv0\ (k)}}e\Big(\frac yk\Big)\in\mathbb R .$$

*Proof sketch.*
- The first identity is the transformation law of $\overline P^{-1}=\theta(\tau+\tfrac12)$ at the cusp $h/k$ ($k$ odd). That is a quadratic Gauss sum; I checked it numerically for all odd $k<200$ (`multiplier_check.py`, error $2\cdot10^{-13}$).
- Then $\overline K_k(n)=\bar\varepsilon_k\sum_h^*(\frac hk)e((-nh+\overline{16}\bar h)/k)$ is a twisted Salié sum. Salié's evaluation (for example Iwaniec–Kowalski, Lemma 12.4, valid for odd $k$ and $(b,k)=1$; cited from memory) gives $\varepsilon_k\sqrt k\,(\frac{\overline{16}}k)\sum_{x^2\equiv-n\overline{16}}e(2x/k)$.
- Since $(\frac{\overline{16}}{k})=1$, putting $y=2x$ gives the claim.
- Numerically, $\max|\overline K_k(n)-\sqrt kS_n(k)|=2\cdot10^{-12}$ over odd $k<100$ and $0\le n<2k$ (`kloosterman_check.py`). $\square$

In Bessel form, Zuckerman's formula reads
$$\overline p(n)=\frac{\pi}{4\sqrt2}\,n^{-3/4}\sum_{k\ \rm odd}\frac{\overline K_k(n)}{k}\,I_{3/2}\Big(\frac{\pi\sqrt n}k\Big),$$
which is checked in `kloosterman_check.py` (2).

### Theorem 2 ($\overline{\rm spt}_1$, the exact analogue of Ahlgren–Andersen's Theorem 1)

For $n\ge1$,
$$\boxed{\ \overline{\rm spt}_1(n)=\frac14\sum_{k\ \rm odd}S_n(k)\sinh\Big(\frac{\pi\sqrt n}k\Big)-n\,\overline p(n)=\frac{\pi}{4\sqrt2}\,n^{1/4}\sum_{k\ge1\ \rm odd}\frac{\overline K_k(n)}{k}\Big(I_{1/2}-I_{3/2}\Big)\Big(\frac{\pi\sqrt n}{k}\Big)\ }$$
The series converges conditionally, as in Ahlgren–Andersen. Compare
$$\mathrm{spt}(n)=\frac{\pi}{6}(24n-1)^{1/4}\sum_{c\ge1}\frac{A_c(n)}{c}\big(I_{1/2}-I_{3/2}\big)\Big(\frac{\pi\sqrt{24n-1}}{6c}\Big).$$
In ABL/BLO normalization, $\overline{\rm spt}_1^{\rm BLO}=2\,\overline{\rm spt}_1$, so the constant becomes $\pi/(2\sqrt2)$.

Equivalently, this is the key identity: the coefficients $c(n)$ of $\overline h$ (§1.2) satisfy
$$c(n)=\overline\alpha(n)+2\sum_{k\ \rm odd}S_n(k)\sinh\Big(\frac{\pi\sqrt n}k\Big)\qquad(n\ge1).\tag{$*$}$$
Then use Theorem 1 in the form $\overline{\rm spt}_1(n)=-\tfrac18\overline\alpha(n)+\tfrac18c(n)-n\overline p(n)$, which is ABL (4.5). The class numbers cancel exactly: $\overline\alpha$ is the Eisenstein part of the Poincaré expansion of $\overline h$.

**Corollaries.** Adding the Theorem 1 pieces:
$$\overline{\rm spt}(n)=\frac{\pi}{4\sqrt2}n^{1/4}\sum_{k\ \rm odd}\frac{\overline K_k(n)}k\Big(I_{1/2}-\big(1-\tfrac1{8n}\big)I_{3/2}\Big)\Big(\frac{\pi\sqrt n}k\Big)+(-1)^n\Big(2H(n)+\frac{r_3(n)}{24}\Big),$$
$$\overline{\rm spt}_2(n)=\frac{\pi}{32\sqrt2}\,n^{-3/4}\sum_{k\ \rm odd}\frac{\overline K_k(n)}k I_{3/2}\Big(\frac{\pi\sqrt n}k\Big)+(-1)^n\Big(2H(n)+\frac{r_3(n)}{24}\Big)$$
(the second is absolutely convergent and unconditional).

### Theorem 3 (M2spt)

For $n\ge1$ let $D=8n-1$ and let $S_D(c)=\sum_{x\bmod c,\ x^2\equiv-D\,(c)}e(2x/c)$ be Zagier's sum. Then
$$\boxed{\ \mathrm{M2spt}(n)=(-1)^n\Big[\frac{H(8n-1)}2+\frac{\pi}{8\sqrt2}(8n-1)^{1/4}\sum_{c\equiv0\ (16)}\frac{S_D(c)}{\sqrt c}\Big(I_{1/2}-I_{3/2}\Big)\Big(\frac{4\pi\sqrt{8n-1}}{c}\Big)\Big]\ }$$
In sinh form:
$$\mathrm{M2spt}(n)=(-1)^n\Big[\tfrac12H(D)+\tfrac1{16}\sum_{16\mid c}S_D(c)\sinh\tfrac{4\pi\sqrt D}c\Big]-\tfrac1{16}D\,p_{\rm do}(n).$$
It rests on two identities:
- **($**$)** $[\overline g]_{q^{8n-1}}=8H(8n-1)-\sum_{16\mid c}S_D(c)\sinh(4\pi\sqrt D/c)$. This is an exact analogue of Zagier's $\mathrm{Tr}(d)=-24H(d)+\sum_{4\mid c}S_d(c)\sinh(4\pi\sqrt d/c)$.
- **Lemma 5** (Rademacher-type formula for $p_{\rm do}$): $(-1)^n(8n-1)p_{\rm do}(n)=\sum_{16\mid c}S_D(c)\sqrt{\pi x/2}\,I_{3/2}(x)$, with $x=4\pi\sqrt D/c$.

  This is the standard Rademacher–Zuckerman formula for $\eta(\tau)/\eta(2\tau)^2=\overline P|W_2$, whose only pole is at $\infty$, with its Kloosterman sum put in Salié form. It is checked numerically ($n\le12$, error $<5\cdot10^{-3}$ at $c\le3000$; `pdo_test.py`), not derived here. Whether this exact form is in print (for example in Sills 2010) is [U].

Here, unlike for $\overline{\rm spt}_1$, half the class number survives. The mock form $M2=\sum H(8n-1)q^{8n-1}$ enters with coefficient $1$, while $\overline g/16$ carries only $8/16$ of it.

---

## 4. Proof of Theorems 2–3 (with the gaps marked)

I give the argument for $(*)$; $(**)$ is identical, with the cusp $\infty$ of $\Gamma_0(16)$ in place of the cusp $0$.

1. **Modularity.**
   - $\overline P=\eta(2\tau)/\eta(\tau)^2$ is a weight $-\frac12$ eta-quotient on $\Gamma_0(2)$ with a multiplier $\nu$. Its only pole is at the cusp $0$, where $\overline P|_{-1/2}S=\frac1{\sqrt2}q^{-1/16}(1+\dots)$.
   - $E=2E_2(2\tau)-E_2(\tau)\in M_2(\Gamma_0(2))$ and $E|_2S=-\frac12E(\tau/2)$. So $\overline h=E\overline P$ is weakly holomorphic of weight $\frac32$ with multiplier $\nu$. Its principal part is at $0$ only, with coefficient $-\frac12\cdot\frac1{\sqrt2}$ in the normalization $(c\tau+d)^{3/2}$.
   - $\widehat{\overline f}=\overline f-4N_H$ is harmonic of weight $\frac32$ (Bringmann–Lovejoy) and has no principal part anywhere.
2. **Poincaré series.** Let $P(\tau,s)$ be the weight-$\frac32$ Maass–Poincaré series for $(\Gamma_0(2),\nu)$ attached to the cusp $0$ and index $-\frac1{16}$. Unfolding exactly as in Ahlgren–Andersen Prop. 5, its holomorphic Fourier coefficients at $\infty$ for $n>0$ are
$$\propto\sum_{k\ \rm odd}\frac{\overline K_k(n)}{k}\,I_{2s-1}\Big(\frac{\pi\sqrt n}{k}\Big).$$
   - The Kloosterman sums for the pair (cusp $0$, cusp $\infty$) of $(\Gamma_0(2),\nu)$ are Zuckerman's, because that is precisely the circle-method expansion of $\overline P$.
   - By Lemma 4 and $|S_n(k)|\le 2^{\omega(k)+O(1)}$, the series converges absolutely for $\operatorname{Re}s>\frac34$.
   - The harmonic point is $s=k/2=\frac34$, where $I_{2s-1}=I_{1/2}$. Normalized to match the principal part of $\overline h$, the coefficient becomes $2\sum_kS_n(k)\sinh(\pi\sqrt n/k)$; the constants were fixed numerically and agree with the Zuckerman normalization.
3. **(G1) Convergence at $s=\frac34$.** This needs $\sum_{k\le x,\ k\ \rm odd}S_n(k)\ll_n x^{1-\delta}$; partial summation as in Ahlgren–Andersen §5 then gives uniform convergence on $s\in[\frac34,1]$ and lets the limit be interchanged with the sum. This is a Weyl-sum bound for the roots $y/k$ of $4y^2+n\equiv0 \pmod k$ ($k$ odd), an irreducible quadratic of discriminant $-16n<0$. Sources (cited, **not re-proved here**):
   - Hooley 1964, roots of polynomial congruences, for general irreducible quadratics; Bringmann–Ono (Invent. 2006) adapted this for the level-2 sums of $f(q)$;
   - Duke 1988 (Invent.), weight-$\frac12$ Kloosterman sums $\sum_{c\le x}K(m,n,c)/\sqrt c\ll x^{5/6+\varepsilon}$, after matching $S_n(k)$ to his normalization;
   - Goldfeld–Sarnak/Pribitkin for $(\Gamma_0(2),\nu)$ in weight $\frac12$, as in Ahlgren–Andersen Prop. 7. The only pole at $s=\frac34$ comes from holomorphic weight-$\frac12$ forms, i.e. theta series. Its residue involves their coefficient at the negative index attached to $n\ge1$, which is $0$. Any exceptional $s_j<\frac34$ contributes $x^{2s_j-1}=o(x^{1/2})$.

   *Numerics:* $\sum_{k\le x}S_n(k)$ stays $O(\sqrt x)$ (indeed $|A|/\sqrt x\le0.3$ for $x\le2\cdot10^5$ and $n\in\{1,2,3,5,23,100\}$). The weighted sum $\sum_{k\le x}\overline K_k(n)/k$ settles to a limit, the analogue of Ahlgren–Andersen's Theorem 3. The Zagier sums for $D=7,15,23,79$ behave the same way (`kloosterman_output.md`).
4. **(G2) Identification.** Let $F:=\overline h-\widehat{\overline f}-P(\tau,\frac34)$. It is harmonic of weight $\frac32$ with no principal part at any cusp.
   - The holomorphic constant term of a weight-$\frac32$ Poincaré series at $s=\frac34$ vanishes: its $n=0$ term is a multiple of $y^{1-k}=y^{-1/2}$.
   - At $\infty$, the constant terms of $\overline h$ and $\overline f$ are both $1$.
   - Suppose the constant terms of $F^+$ also vanish at the other regular cusps. Then the Bruinier–Funke pairing gives $\|\xi F\|^2=\{F,\xi F\}=0$. So $F$ is a holomorphic cusp form of weight $\frac32$; such a form, multiplied by $\theta(\tau+\frac12)$, would lie in $S_2(\Gamma_0(2))=0$ (or argue with $S_{3/2}(\Gamma_0(16))=0$). Hence $F=0$, which is $(*)$.
   - **The step not done:** matching the constant terms of $\overline h$ and $\overline f$ at the cusps $\frac12,\frac14,\frac34,\frac18$ of $\Gamma_0(16)$. Equivalently, one must show $\widehat{\overline f}$ transforms under all of $\Gamma_0(2)$ with multiplier $\nu$, where cusp $0$ is irregular and only $\infty$ matters. This is a finite computation with the Bringmann–Lovejoy transformation laws.
   - *Numerically*, $(*)$ and $(**)$ hold to within $0.005$ (§5). That pins $F^+=0$ far beyond the dimension of the relevant (finite-dimensional) space, but it is not a proof.

So Theorems 2–3 are **conditional on (G1), which is citable, and (G2), which is routine but not carried out**. Theorem 1, and every asymptotic statement in Remark 2, is unconditional.

---

## 5. Numerical verification

### 5.1 Theorem 1
Exact rational arithmetic, all $1\le n\le1000$: all four boxed identities, the BL class-number formula for $\overline\alpha$, Lemmas 1–2, and the two generating functions. Every check is True (`identities_output.md`). The combinatorial definitions agree with brute force for $n\le16$ (`brute.py`).

### 5.2 Theorems 2–3 ($n=1,\dots,600$)
Setup (`verify.py 200000 1 600`, log `verify_200000_1_600.log`, data `verify_200000_1_600.json`):
- (B1) is the sinh form of Theorem 2, truncated at odd $k\le2\cdot10^5$;
- (B2) is the sinh form of Theorem 3, truncated at $c\le2\cdot10^5$, $16\mid c$;
- $n\,\overline p(n)$ and $D\,p_{\rm do}(n)$ are inserted as exact integers. Their Bessel series converge absolutely and were checked separately: `kloosterman_check.py` (2) and `pdo_test.py`.

| $n$ range | max error (B1), $\overline{\rm spt}_1$ | max error (B2), M2spt |
|---|---|---|
| 1–100 | 0.0042 | 0.014 |
| 101–200 | 0.0052 | 0.020 |
| 201–300 | 0.0084 | 0.024 |
| 301–400 | 0.0103 | 0.033 |
| 401–500 | 0.0115 | 0.043 |
| 501–600 | 0.0126 | 0.052 |

Every one of the 1200 values rounds to the correct integer. For example, $\overline{\rm spt}_1(600)=4275071232201437999466449860200$ is reproduced to within $0.003$, and $\mathrm{M2spt}(600)=691766698073596705143$ to within $0.011$. The errors grow roughly like $\sqrt n\,K^{-1/2}$, which is the expected truncation error of a conditionally convergent series whose root sums cancel to $O(\sqrt x)$.

### 5.3 Discovery runs
- `poincare_test.py`: $c(n)-2\sum S_n(k)\sinh$ converges to the integers $2,-4,8,-10,8,-8,16,-20,\dots=\overline\alpha(n)$.
- `m2spt_test.py`: $-[\overline g]-\sum S_D\sinh=-8H(8n-1)$ for $D=7,\dots,95$.

### 5.4 Leading constants, and Zapata Rolón's $\delta_r$
Zapata Rolón, Thm 1.3(ii), claims $\overline M_r^+(N)-\overline N_r^+(N)\sim\delta_rN^{r/2-3/2}e^{\pi\sqrt N}$ with $\delta_r=r!\pi^{1-r}2^{r-7/2}[\zeta(r-2)(1-2^{3-r})+\tfrac12\zeta(r-1)(1-2^{2-r})]$. For $r=2$ the left side is exactly $\overline{\rm spt}(N)$ (our normalization), so by Theorem 1 the true constant is $1/(8\pi)=0.03979$, while $\delta_2=(1+\log2)/(2\sqrt2\pi)=0.1905$.

| $r$ | numerical ratio at $N=500$ | at $N=1500$ | extrapolated | $\delta_r$ (ZR) |
|---|---|---|---|---|
| 2 | 0.04048 | 0.04019 | $1/(8\pi)=0.03979$ (proved) | 0.1905 |
| 4 | 0.3090 | 0.3130 | $\approx0.318$ | 1.394 |
| 6 | 3.968 | 4.170 | $\approx4.45$ | 19.07 |

His part (i) constants $\gamma_r$ agree with the numerics. The moment GFs are cross-checked against $\overline{\rm spt}$ for $r=2$. Script: `zapata_check.py`, output `zapata_output.md`. This should be checked against the published version (Ramanujan J.?) before it is reported as an erratum.

---

## 6. Gaps and caveats

- **(G1)** (Kloosterman/Salié cancellation at weight 3/2) is cited, not proved here. The cleanest fully citable route is probably Duke 1988 after rewriting $S_n(k)$ as a level-4 Salié sum, or Goldfeld–Sarnak as in Ahlgren–Andersen §6. The rewriting is not done.
- **(G2)** (constant terms at the other cusps, or the $\Gamma_0(2)$-modularity of $\widehat{\overline f}$) is not done; see §4.4.
- **Lemma 4**: the multiplier formula is verified numerically, not derived. Salié's evaluation is cited from memory.
- **Lemma 5** ($p_{\rm do}$ Rademacher formula in Zagier-sum form): numerical only.
- **Constants** in Theorems 2–3 were fixed by matching to Zuckerman's normalization and the numerics. They are consistent to $<10^{-2}$ for 600 values of $n$.
- **Not attempted:** an algebraic (CM-trace) formula, the analogue of Ahlgren–Andersen Thm 2. The sinh-series with Zagier sums strongly suggests Bruinier–Funke traces of a level-16 (resp. level-2) modular function over Heegner points of discriminant $-n$ (resp. $-(8n-1)$) [I].
- **Not attempted:** ospt and $\overline{\rm ospt}$ (false theta, §1.3), and the Andrews–Dixit–Yee spt functions.
- **The higher-order $\overline{\rm spt}_k$ ($k\ge2$)** of 1402.5098 are quasimock of higher depth. They are not covered by this note.

## 7. Files (`scripts/circle/overpartition_spt/`)

| file | content |
|---|---|
| `series.py` | exact integer $q$-series: $\overline p$, $p_{\rm do}$, $\overline{\rm spt}$, $\overline{\rm spt}_{1,2}$, M2spt, $H(n)$, $\overline\alpha(n)$ |
| `brute.py` | brute-force check of the combinatorial definitions, $n\le16$ |
| `identities.py`, `identities_output.md` | fitting and exact verification of Theorem 1, Lemmas 1–2, GFs, $n\le1000$ |
| `kloosterman.py` | Zuckerman's formula for $\overline p$ (direct Dedekind sums), search for the Salié form |
| `multiplier_check.py` | Lemma 4, multiplier formula |
| `kloosterman_check.py`, `kloosterman_output.md` | Lemma 4 (Salié form), Bessel form of Zuckerman, partial sums of $S_n(k)$ and $S_D(c)$ (G1 numerics) |
| `rootsums.py` | fast CRT evaluation of the root sums |
| `poincare_test.py`, `m2spt_test.py`, `pdo_test.py` | discovery of $(*)$, $(**)$ and Lemma 5 |
| `verify.py`, `verify_200000_1_600.{log,json}` | Theorems 2–3 for $n\le600$ |
| `zapata_check.py`, `zapata_output.md` | §5.4 |
| `refs/` | copies (read-only sources) and text extracts of BLO 2009, BLO 2010, ABL 2011, BL 2009, ACKO, Zapata Rolón, and others |
