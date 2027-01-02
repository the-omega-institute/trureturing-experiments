import SharedAtomWire

set_option autoImplicit false
namespace D5.S0.Rewriting.P4SharedAtom
open Nat.Partrec (Code)
open TypedSK (Ty)
open TypedSKGoalCodec (encode decode)
open P4UnifiedDispatch
open private select select_negative select_positive from UnifiedDispatch
open private tagFlag flag_exact emit emit_exact from SharedAtomWire
open private comp_eval pair_eval left_eval from D5.S0.Rewriting.TypedSKRunCode

/-- The classified packet is reused in the recognized branch. All other
requests pass the unchanged original raw to the chosen fallback. -/
def withFallback (fallback : Code) : Code :=
  .comp (.comp (select emit (.comp fallback .left)) (.pair .id tagFlag)) packet

theorem with_atom (fallback : Code) (i : Nat) :
    (withFallback fallback).eval (encode [.atom i] (.atom i)) =
      code.eval (encode [.atom i] (.atom i)) := by
  rw [produces]
  simp only [withFallback, comp_eval, pair_eval, packet_atom, Part.bind_some, Code.eval_id,
    flag_exact, Nat.succ_ne_zero, ite_false, Part.map_some, select_positive,
    emit_exact, TypedSKProofWire.encode]

theorem with_outside (fallback : Code) (Γ : List Ty) (a : Ty)
    (outside : ∀ i, Γ ≠ [Ty.atom i] ∨ a ≠ .atom i) :
    (withFallback fallback).eval (encode Γ a) = fallback.eval (encode Γ a) := by
  simp only [withFallback, comp_eval, pair_eval, packet_on, tag_zero_outside Γ a outside,
    Part.bind_some, Code.eval_id, flag_exact, ite_true, Part.map_some, select_negative,
    left_eval, Nat.unpair_pair]

theorem with_bad (fallback : Code) (raw : Nat) (bad : decode raw = none) :
    (withFallback fallback).eval raw = fallback.eval raw := by
  simp only [withFallback, comp_eval, pair_eval, packet_bad raw bad, Part.bind_some, Code.eval_id,
    flag_exact, ite_true, Part.map_some, select_negative, left_eval, Nat.unpair_pair]

/-- Existing P4 negative and unknown handling remain the fallback. -/
def unified : Code := withFallback P4SufficientHypothesis.code

/-- The direct arm's variable is the one selected by the original report. -/
theorem original_hypothesis_rule (i : Nat) :
    ∃ r, P4FirstRule.reader.eval (encode [.atom i] (.atom i)) = Part.some (Nat.pair r 1) :=
  P4PositiveEndpoint.hyp_reader (.atom i)

#print axioms with_atom
#print axioms with_outside
#print axioms with_bad
#print axioms original_hypothesis_rule
end D5.S0.Rewriting.P4SharedAtom
