import APT.Valence

namespace APT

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
/-- As `modular_identity`, for identities whose valence bound the paper does not print. -/
macro doc?:(docComment)? "modular_identity_auto " name:ident " : " d:term
    " monomials " m:term : command =>
  `($[$doc?]? theorem $name : ∀ n : Int, ModId.qcoeff $d n = 0 :=
      ModId.of_certificateAuto $d $m (by native_decide))
end APT
