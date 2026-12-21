import APT.Valence

namespace APT

-- Paper: the proof of every theorem of Section 2 — p. 1, lines 6–18; p. 1, lines 50–57.
--   Macro `modular_identity name : d bound B monomials m`: states the theorem as "every
--   coefficient of P(u, v) is 0" and proves it from the certificate with the printed bound B and
--   monomial count m.
/-- `modular_identity name : d bound B monomials m` proves `∀ n, d.qcoeff n = 0`
from the valence principle, after checking by evaluation that
* both building blocks are admissible eta quotients on Γ₁(level),
* the computed valence bound equals the paper's stated bound `B`,
* `P` has exactly the paper's stated number `m` of monomials,
* the q-expansion of `P(u, v)` vanishes from its lowest term through `q^B`. -/
macro doc?:(docComment)? "modular_identity " name:ident " : " d:term " bound " b:term
    " monomials " m:term : command =>
  `($[$doc?]? theorem $name : ∀ n : Int, ModId.qcoeff $d n = 0 :=
      ModId.of_certificate $d $b $m (by native_decide))

end APT

namespace APT
-- Paper: identities whose valence bound the paper does not print — p. 34, lines 4117–4139.
--   As `modular_identity`, with the bound computed rather than taken from the paper.
/-- As `modular_identity`, for identities whose valence bound the paper does not print. -/
macro doc?:(docComment)? "modular_identity_auto " name:ident " : " d:term
    " monomials " m:term : command =>
  `($[$doc?]? theorem $name : ∀ n : Int, ModId.qcoeff $d n = 0 :=
      ModId.of_certificateAuto $d $m (by native_decide))
end APT
