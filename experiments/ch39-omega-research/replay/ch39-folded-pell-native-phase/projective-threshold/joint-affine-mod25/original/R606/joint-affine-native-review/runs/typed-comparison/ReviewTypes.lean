import NativeConsumer
import D5.S3.Quantum.AURICOmega.SheetBeat.PellLaboratoryMod25Threshold
import Lean.Util.FoldConsts

set_option autoImplicit false
set_option warningAsError true

namespace JointAffineReview

open PellJointAffine
open D5.S3.Quantum.AURICOmega.SheetBeat.PellLaboratoryMod25Threshold
open D5.S3.Quantum.AURICOmega.SheetBeat.PellLaboratoryDyadicBlockTransport
open BlockCoordinates

def Certified (r : Residue) : Prop :=
  r = 2 ∨ r = 7 ∨ r = 12 ∨ r = 17 ∨ r = 9 ∨ r = 14 ∨ r = 19 ∨ r = 24

theorem domain (r : Residue) (h : r.val % 5 = 2 ∨ r.val % 5 = 4) :
    Certified r ∨ r = 22 ∨ r = 4 := by
  have check : (List.finRange 25).all (fun i =>
      decide ((i.val % 5 = 2 ∨ i.val % 5 = 4) →
        ((i.val : Residue) = 2 ∨ (i.val : Residue) = 7 ∨ (i.val : Residue) = 12 ∨
          (i.val : Residue) = 17 ∨ (i.val : Residue) = 9 ∨ (i.val : Residue) = 14 ∨
          (i.val : Residue) = 19 ∨ (i.val : Residue) = 24) ∨
          (i.val : Residue) = 22 ∨ (i.val : Residue) = 4)) = true := by decide +kernel
  have slice := of_decide_eq_true
    (List.all_eq_true.mp check ⟨r.val, r.val_lt⟩ (List.mem_finRange _))
  simpa only [Certified, ZMod.natCast_zmod_val] using slice h

theorem exact_side_domain (r : Residue) (h : r.val % 5 = 2 ∨ r.val % 5 = 4) :
    SideCertificate r ↔ Certified r := by
  constructor
  · intro cert
    rcases domain r h with good | h22 | h4
    · exact good
    · subst r
      exact False.elim (cert [2] 0 (Or.inl rfl) exceptions_word_31.1)
    · subst r
      exact False.elim (cert [2] 0 (Or.inl rfl) exceptions_word_31.2)
  · exact side_for_successful_point r

theorem old_condition_at_twelve : HasHitAtRoot 12 ↔ has_hit_at_mod25_root := Iff.rfl

theorem old_consequence_from_joint : ¬ has_hit_at_mod25_root :=
  fun hit => no_hit_at_successful_point 12 (Or.inr (Or.inr (Or.inl rfl)))
    (old_condition_at_twelve.mpr hit)

open private no_hit_of_side_certificate from
  D5.S3.Quantum.AURICOmega.SheetBeat.PellLaboratoryDyadicThreshold

open Lean in
run_cmd
  let env ← Lean.getEnv
  let checkDirect := fun (theoremName : Name) (expected : List Name) => do
    let some info := env.find? theoremName | throwError "Missing declaration {theoremName}"
    let some proof := info.value? (allowOpaque := true) | throwError "Missing value {theoremName}"
    let used := proof.getUsedConstants
    for dependency in expected do
      unless used.contains dependency do
        throwError "{theoremName} does not directly consume {dependency}"
      let some idx := env.getModuleIdxFor? dependency | throwError "Missing module for {dependency}"
      let moduleName := env.header.moduleNames[idx.toNat]!
      let path ← liftIO <| Lean.findOLean moduleName
      logInfo m!"{theoremName} consumes {dependency} from {path}"
  checkDirect ``no_hit_at_successful_point [``no_hit_of_side_certificate, ``side_for_successful_point]
  checkDirect ``no_hit_at_mod25_root [``no_hit_of_side_certificate]

#check side_for_successful_point
#check no_hit_at_successful_point
#check exact_side_domain
#print old_condition_at_twelve
#print axioms exact_side_domain
#print axioms old_consequence_from_joint

end JointAffineReview
