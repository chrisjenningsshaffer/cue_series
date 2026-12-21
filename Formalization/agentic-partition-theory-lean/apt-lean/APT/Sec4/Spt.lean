/-
  Section 4.2 of the paper: the dissections of Andrews' spt function.

      (q;q)_∞ Σ a(n) q^n = 12 D(q) + 36 σ(q) - 1,      a(n) = 12 spt(n) + (24n-1) p(n),
      D(q) = Σ_{n≠0} (-1)^n q^{n(3n+1)/2}/(1-q^n)².

  Formalized here:
  * `a(n)`, `spt(n)` computed exactly from Andrews' identity (A);
  * Proposition 4.2's classification of the residues (proved by `decide`);
  * Theorems 4.3, 4.10 (ℓ = 5) and 4.12 (ℓ = 5, 7, 13) as q-series identities,
    verified through (at least) the number of coefficients the paper's valence
    arguments require;
  * Proposition 4.13 (Andrews' and Garvan's congruences), verified in a range.
  The analytic parts (Lemmas 4.4–4.7, 4.9, 4.14, 4.15 and the valence arguments on
  Γ₁(ℓ) and Γ₁(6ℓ²)) and Proposition 4.1 on Zwegers' μ̃ are not formalized.
-/
import APT.Series

namespace APT.Sec4

/-- `D(q)` modulo `q^M`. -/
def Dq (M : Nat) : PS := Id.run do
  let mut c := PS.zero M
  for n in [1:M] do
    -- n > 0 : (-1)^n q^{n(3n+1)/2} / (1-q^n)^2
    let e1 := n * (3 * n + 1) / 2
    -- n < 0 : (-1)^n q^{n(3n+3)/2} / (1-q^n)^2 after clearing q^{-n}
    let e2 := n * (3 * n + 3) / 2
    let s : Int := if n % 2 == 0 then 1 else -1
    for e in [e1, e2] do
      let mut k := 0
      while e + n * k < M do
        c := c.set! (e + n * k) (c[e + n * k]! + s * (k + 1))
        k := k + 1
  return c

def sigmaSeries (M : Nat) : PS := Id.run do
  let mut c := PS.zero M
  for n in [1:M] do c := c.set! n (sigma n)
  return c

/-- `a(n)` for `n < M`, from `(q;q)_∞ Σ a(n)q^n = 12D(q) + 36σ(q) - 1`. -/
def aSeries (M : Nat) : PS :=
  let num := (PS.add (PS.smul 12 (Dq M)) (PS.smul 36 (sigmaSeries M)) M).set! 0 (-1)
  PS.mul num (partitions M) M

/-- `spt(n)` for `n < M`. -/
def sptSeries (M : Nat) : PS :=
  let a := aSeries M
  let p := partitions M
  Id.run do
    let mut c := PS.zero M
    for n in [1:M] do c := c.set! n ((a[n]! - (24 * n - 1) * p[n]!) / 12)
    return c

/-- Andrews' spt: 1, 3, 5, 10, 14, 26, 35, 57, 80, 119, … -/
example : ((sptSeries 11).toList.drop 1) = [1, 3, 5, 10, 14, 26, 35, 57, 80, 119] := by
  native_decide

/-- `12 ∣ a(n) - (24n - 1)p(n)`, so `spt` is integral (checked for `n < 1200`). -/
example : (let a := aSeries 1200; let p := partitions 1200;
    (List.range 1200).all fun n => (a[n]! - (24 * n - 1) * p[n]!) % 12 == 0) = true := by
  native_decide

/-! ### Proposition 4.2: which classes are modular -/

def isSquareMod (x ℓ : Nat) : Bool := (List.range ℓ).any fun y => (y * y) % ℓ == x % ℓ

/-- `k` is a modular class iff `-(24k-1)` is a non-residue mod `ℓ`. -/
def modularClasses (ℓ : Nat) : List Nat :=
  (List.range ℓ).filter fun k => !isSquareMod ((-(24 * (k : Int) - 1)) % (ℓ : Int)).toNat ℓ

/-- Garvan's class `24k ≡ 1`. -/
def garvanClass (ℓ : Nat) : List Nat := (List.range ℓ).filter fun k => (24 * k) % ℓ == 1

/-- the mock classes: the rest -/
def mockClasses (ℓ : Nat) : List Nat :=
  (List.range ℓ).filter fun k => !(modularClasses ℓ).contains k && !(garvanClass ℓ).contains k

/-- **Proposition 4.2** (classification). -/
theorem proposition_4_2 :
    modularClasses 5 = [1, 2] ∧ modularClasses 7 = [1, 3, 4] ∧
    modularClasses 13 = [2, 3, 5, 7, 9, 10] ∧
    mockClasses 5 = [0, 3] ∧ mockClasses 7 = [0, 2, 6] ∧ mockClasses 13 = [0, 1, 4, 8, 11, 12] ∧
    garvanClass 5 = [4] ∧ garvanClass 7 = [5] ∧ garvanClass 13 = [6] := by decide

/-! ### Dissections -/

/-- `G_k(q) = Σ a(ℓn+k) q^n`, modulo `q^M`. -/
def Gk (ℓ k M : Nat) : PS :=
  let a := aSeries (ℓ * M + k + 1)
  Id.run do
    let mut c := PS.zero M
    for n in [0:M] do c := c.set! n a[ℓ * n + k]!
    return c

/-- `R^k` with `R = ⟨1⟩₅/⟨2⟩₅`. -/
def Rpow (k : Int) (M : Nat) : PS :=
  PS.prodExp (fun m => if m % 5 == 1 || m % 5 == 4 then k
                       else if m % 5 == 2 || m % 5 == 3 then -k else 0) M

/-- `J_d^e` -/
def Jpow (d : Nat) (e : Int) (M : Nat) : PS := PS.prodExp (fun m => if m % d == 0 then e else 0) M

/-- `Σ c_i q^{s_i} R^{k_i}` -/
def combR (l : List (Int × Nat × Int)) (M : Nat) : PS :=
  l.foldl (fun acc t => PS.add acc (PS.smul t.1 (PS.shiftUp (Rpow t.2.2 M) t.2.1 M)) M) (PS.zero M)

/-- the common factor `J₅¹⁰/J₁⁷` -/
def pre5 (M : Nat) : PS := PS.mul (Jpow 5 10 M) (Jpow 1 (-7) M) M

/-- **Theorem 4.3** (ℓ = 5), verified through `q^59` (the valence argument needs `q^3`). -/
theorem theorem_4_3_l5 :
    Gk 5 1 60 = PS.mul (pre5 60) (combR [(35, 0, -8), (1360, 1, -3), (-1105, 2, 2), (130, 3, 7)] 60) 60 ∧
    Gk 5 2 60 = PS.mul (pre5 60) (combR [(130, 0, -7), (1105, 1, -2), (1360, 2, 3), (-35, 3, 8)] 60) 60 := by
  native_decide

/-- The Appell-type sums `A_{b,c}(q) = Σ_m (-1)^m q^{ℓm(3m+1)/2 + bm}/(1 - q^{ℓm+c})²`,
`0 < c < ℓ`, modulo `q^M`. -/
def appellA (ℓ : Nat) (b : Int) (c : Nat) (M : Nat) : PS := Id.run do
  let mut acc := PS.zero M
  for j in [0:M] do
    -- m = j ≥ 0 : exponent ℓ j(3j+1)/2 + b j, denominator (1 - q^{ℓ j + c})²
    let e1 : Int := (ℓ * j * (3 * j + 1) / 2 : Nat) + b * j
    let r1 := ℓ * j + c
    -- m = -j < 0 (j ≥ 1): (-1)^j q^{ℓ j(3j-1)/2 - b j + 2(ℓ j - c)} / (1 - q^{ℓ j - c})²
    let e2 : Int := (ℓ * j * (3 * j - 1) / 2 : Nat) - b * j + 2 * ((ℓ * j : Nat) - (c : Int))
    let r2 := ℓ * j - c
    let s : Int := if j % 2 == 0 then 1 else -1
    let terms : List (Int × Nat) := if j == 0 then [(e1, r1)] else [(e1, r1), (e2, r2)]
    for (e, r) in terms do
      if 0 ≤ e && e < M then
        let mut k := 0
        while e + r * k < M do
          let idx := (e + r * k).toNat
          acc := acc.set! idx (acc[idx]! + s * (k + 1))
          k := k + 1
  return acc

/-- **Theorem 4.10** (ℓ = 5, the mock classes), verified through `q^59`. -/
theorem theorem_4_10_l5 :
    Gk 5 0 60 = PS.add
      (PS.mul (pre5 60) (combR [(-1, 0, -9), (909, 1, -4), (1373, 2, 1), (-273, 3, 6)] 60) 60)
      (PS.mul (Jpow 5 (-1) 60)
        (PS.shiftUp (PS.add (PS.smul 114 (appellA 5 5 1 60)) (PS.smul (-6) (appellA 5 5 4 60)) 60) 1 60) 60) 60 ∧
    Gk 5 3 60 = PS.add
      (PS.mul (pre5 60) (combR [(273, 0, -6), (1373, 1, -1), (-909, 2, 4), (-1, 3, 9)] 60) 60)
      (PS.mul (Jpow 5 (-1) 60)
        (PS.shiftUp (PS.add (PS.smul (-78) (appellA 5 5 2 60)) (PS.smul 42 (appellA 5 5 3 60)) 60) 1 60) 60) 60 := by
  native_decide

/-! ### Theorem 4.12 (Garvan's class) -/

def chi12 (n : Nat) : Int :=
  if n % 12 == 1 || n % 12 == 11 then 1 else if n % 12 == 5 || n % 12 == 7 then -1 else 0

def sigmaStar (ℓ n : Nat) : Int := Id.run do
  let mut s : Int := 0
  for d in [1:n + 1] do
    if n % d == 0 && d % ℓ != 0 then s := s + d
  return s

/-- `E_ℓ = 1 + (24/(ℓ-1)) Σ σ*_ℓ(n) q^n` -/
def Eell (ℓ M : Nat) : PS := Id.run do
  let mut c := PS.one M
  for n in [1:M] do c := c.set! n (((24 / (ℓ - 1) : Nat) : Int) * sigmaStar ℓ n)
  return c

/-- `X_ℓ = q J_ℓ^e / J₁^e`, `e = 24/(ℓ-1)` -/
def Xell (ℓ M : Nat) : PS :=
  let e : Int := (24 / (ℓ - 1) : Nat)
  PS.shiftUp (PS.mul (Jpow ℓ e M) (Jpow 1 (-e) M) M) 1 M

/-- `Φ_ℓ(X)` evaluated at a series -/
def evalPoly (coeffs : List Int) (x : PS) (M : Nat) : PS :=
  (coeffs.foldl (fun (acc : PS × PS) c =>
    (PS.add acc.1 (PS.smul c acc.2) M, PS.mul acc.2 x M)) (PS.zero M, PS.one M)).1

def Phi (ℓ : Nat) : List Int :=
  if ℓ == 5 then [-5, 5^4]
  else if ℓ == 7 then [-7, 3 * 7^3, 7^5]
  else [13, 11 * 13^2, 108 * 13^3, 190 * 13^4, 140 * 13^5, 54 * 13^6, 11 * 13^7, 13^8]

/-- left side `q G_k(q) - χ₁₂(ℓ) ℓ Σ a(n) q^{ℓn}` -/
def garvanLHS (ℓ k M : Nat) : PS :=
  let G := PS.shiftUp (Gk ℓ k M) 1 M
  let a := aSeries M
  Id.run do
    let mut c := G
    for n in [0:M] do
      if ℓ * n < M then c := c.set! (ℓ * n) (c[ℓ * n]! - chi12 ℓ * ℓ * a[n]!)
    return c

def garvanRHS (ℓ M : Nat) : PS :=
  PS.mul (PS.mul (Eell ℓ M) (Jpow ℓ (-1) M) M) (evalPoly (Phi ℓ) (Xell ℓ M) M) M

/-- **Theorem 4.12** (Garvan), verified through the number of coefficients the paper's
valence argument needs (it checks 35, 41 and 87 coefficients). -/
theorem theorem_4_12 :
    garvanLHS 5 4 36 = garvanRHS 5 36 ∧
    garvanLHS 7 5 42 = garvanRHS 7 42 ∧
    garvanLHS 13 6 88 = garvanRHS 13 88 := by native_decide

/-! ### Proposition 4.13 -/

def sptTab : PS := sptSeries 1200

/-- **Proposition 4.13**, Andrews' congruences, verified for all `n` with the argument
below 1200. -/
theorem proposition_4_13_andrews :
    (List.range 239).all (fun n => sptTab[5*n+4]! % 5 == 0) = true ∧
    (List.range 171).all (fun n => sptTab[7*n+5]! % 7 == 0) = true ∧
    (List.range 92).all (fun n => sptTab[13*n+6]! % 13 == 0) = true := by native_decide

/-- **Proposition 4.13**, Garvan's congruences modulo `ℓ²`, verified for `1 ≤ n` with
the argument below 1200. -/
theorem proposition_4_13_garvan :
    (List.range 48).all (fun n => (sptTab[25*(n+1)-1]! + 5 * sptTab[n+1]!) % 25 == 0) = true ∧
    (List.range 24).all (fun n => (sptTab[49*(n+1)-2]! + 7 * sptTab[n+1]!) % 49 == 0) = true ∧
    (List.range 7).all (fun n => (sptTab[169*(n+1)-7]! - 13 * sptTab[n+1]!) % 169 == 0) = true := by
  native_decide

end APT.Sec4
