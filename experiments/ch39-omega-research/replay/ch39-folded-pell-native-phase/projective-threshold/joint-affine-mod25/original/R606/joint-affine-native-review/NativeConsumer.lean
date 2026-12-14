import JointAffine
import D5.S3.Quantum.AURICOmega.SheetBeat.PellLaboratoryDyadicThreshold

/-! Isolated integration with the native real-to-residue transfer. -/

set_option autoImplicit false
set_option warningAsError true

namespace PellJointAffine

open Polynomial
open D5.S3.Quantum.AURICOmega.SheetBeat.PellLaboratoryBellGap (score)
open private no_hit_of_side_certificate from
  D5.S3.Quantum.AURICOmega.SheetBeat.PellLaboratoryDyadicThreshold

/-- An algebraic threshold hit whose primitive relation has a specified point root modulo 25. -/
def HasHitAtRoot (r : Residue) : Prop :=
  ∃ (c : ℝ) (gs : List (Fin 64)) (Q : Polynomial ℤ),
    0 ≤ c ∧ c ≤ 1 ∧ gs ≠ [] ∧ Q.IsPrimitive ∧ Irreducible (Q.map (Int.castRingHom ℚ)) ∧
      Q.eval₂ (Int.castRingHom ℝ) ((1 - c) / 2) = 0 ∧
      Q.eval₂ (Int.castRingHom (ZMod 25)) r = 0 ∧ score c gs ^ 2 = 196 / 25

theorem no_hit_at_successful_point (r : Residue)
    (hr : r = 2 ∨ r = 7 ∨ r = 12 ∨ r = 17 ∨ r = 9 ∨ r = 14 ∨ r = 19 ∨ r = 24) :
    ¬ HasHitAtRoot r := by
  rintro ⟨c, gs, Q, hc, hc₁, hne, hprim, hirr, hroot, hmod, hit⟩
  exact no_hit_of_side_certificate r (side_for_successful_point r hr)
    hc hc₁ gs hne hprim hirr hroot hmod hit

#print axioms PellJointAffine.no_hit_at_successful_point

end PellJointAffine
