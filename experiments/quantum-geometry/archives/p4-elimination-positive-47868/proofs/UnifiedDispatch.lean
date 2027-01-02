import StreamingBody
import SharedSaturationIngress
import D5.S0.Rewriting.TypedSKProofWire
import D5.S0.Rewriting.TypedSKExecutableAcceptance

set_option autoImplicit false

namespace D5.S0.Rewriting.P4UnifiedDispatch
open Nat.Partrec (Code)
open TypedSK (Ty Term)
open TypedSKGoalCodec (encode decode)
open TypedSKProofSearch (search)
open TypedSKProofAcceptance (Evidence)
open TypedSKCountermodel (Model)
open private Scalar.code Scalar.correct choose snd lit positive
  comp_eval pair_eval left_eval right_eval zero_eval from D5.S0.Rewriting.TypedSKRunCode

/-- Input is the request and a 0/1 enable bit. The zero case has no producer. -/
private def once (producer : Code) : Code :=
  .prec .zero (.comp producer .left)

private theorem off (p : Code) (raw : Nat) :
    (once p).eval (Nat.pair raw 0) = Part.some 0 := by
  rw [once, Code.eval_prec_zero, zero_eval]

private theorem on (p : Code) (raw : Nat) :
    (once p).eval (Nat.pair raw 1) = p.eval raw := by
  rw [once, show 1 = 0+1 by rfl, Code.eval_prec_succ, Code.eval_prec_zero]
  simp [zero_eval, comp_eval, left_eval, Part.bind_eq_bind]

private def invertBit := choose snd (lit 1) (lit 0)

private theorem inverted (raw bit : Nat) :
    (Scalar.code invertBit).eval (Nat.pair raw bit) = Part.some (if bit = 0 then 1 else 0) := by
  rw [Scalar.correct]
  simp [invertBit, choose, snd, lit]

private def negativeAt (negative : Code) : Code :=
  .comp (once negative) (.pair .left (Scalar.code invertBit))

private theorem negative_when_zero (neg : Code) (raw : Nat) :
    (negativeAt neg).eval (Nat.pair raw 0) = neg.eval raw := by
  simp only [negativeAt, comp_eval, pair_eval, left_eval, Nat.unpair_pair,
    inverted, ite_true, Part.bind_some, Part.map_some, on]

private theorem negative_skipped (neg : Code) (raw : Nat) :
    (negativeAt neg).eval (Nat.pair raw 1) = Part.some 0 := by
  simp only [negativeAt, comp_eval, pair_eval, left_eval, Nat.unpair_pair,
    inverted, Nat.one_ne_zero, ite_false, Part.bind_some, Part.map_some, off]

/-- In the zero case only the negative base runs. For one, the base is
zero without executing the negative producer, and one successor runs the positive
producer. The selected wire returns directly, without pairing the two outputs. -/
private def select (pos neg : Code) : Code :=
  .comp (.prec (negativeAt neg) (.comp (.comp pos .left) .left)) (.pair .id .right)

private theorem select_negative (pos neg : Code) (raw : Nat) :
    (select pos neg).eval (Nat.pair raw 0) = neg.eval raw := by
  simp only [select, comp_eval, pair_eval, Code.eval_id, right_eval, Nat.unpair_pair,
    Part.bind_some, Part.map_some, Code.eval_prec_zero, negative_when_zero]

private theorem select_positive (pos neg : Code) (raw : Nat) :
    (select pos neg).eval (Nat.pair raw 1) = pos.eval raw := by
  simp only [select, comp_eval, pair_eval, Code.eval_id, right_eval, Nat.unpair_pair,
    Part.bind_some, Part.map_some]
  rw [show (1 : Nat) = 0+1 by rfl, Code.eval_prec_succ, Code.eval_prec_zero]
  simp only [Nat.zero_add, negative_skipped, Part.bind_some, comp_eval, left_eval, Nat.unpair_pair]
  simp [Part.bind_eq_bind]

private def afterValidation (pos neg : Code) : Code :=
  .comp (select pos neg) (.pair .id P4SharedSaturationIngress.decision)

private def validFlag : Code := .comp (Scalar.code positive) TypeFieldSequenceShell.reader

/-- Fixed producers are syntax parameters. At runtime the sole input is the
canonical original goal number. No term, model, evidence or routing bit is input. -/
def route (pos neg : Code) : Code :=
  .comp (once (afterValidation pos neg)) (.pair .id validFlag)

private theorem flag_of_packet (raw data : Nat)
    (parsed : TypeFieldSequenceShell.reader.eval raw = Part.some data) :
    validFlag.eval raw = Part.some (if data = 0 then 0 else 1) := by
  rw [validFlag, comp_eval, parsed, Part.bind_some, Scalar.correct]
  rfl

theorem malformed (pos neg : Code) (raw : Nat) (bad : decode raw = none) :
    (route pos neg).eval raw = Part.some 0 := by
  have flag := flag_of_packet raw 0 (P4NegativeIngress.reader_malformed raw bad)
  simp only [route, comp_eval, pair_eval, Code.eval_id, flag, ite_true,
    Part.bind_some, Part.map_some, off]

theorem on_request (pos neg : Code) (Γ : List Ty) (goal : Ty) :
    (route pos neg).eval (encode Γ goal) =
      if search Γ goal then pos.eval (encode Γ goal) else neg.eval (encode Γ goal) := by
  have flag := flag_of_packet _ _ (TypeFieldSequenceShell.reader_goal Γ goal)
  have valid := TypeFieldSequence.pack_nonempty goal Γ
  simp only [route, comp_eval, pair_eval, Code.eval_id, flag, valid, ite_false,
    Part.bind_some, Part.map_some, on, afterValidation, P4SharedSaturationIngress.exact]
  cases search Γ goal
  · exact select_negative _ _ _
  · exact select_positive _ _ _

/-- Completeness of the producers is an explicit obligation on the original
request. The router adds no assumptions about the opposite branch. -/
theorem positive_wire (pos neg : Code) (Γ : List Ty) (goal : Ty) (t : Term) (e : Evidence)
    (success : search Γ goal = true)
    (produced : pos.eval (encode Γ goal) = Part.some (TypedSKProofWire.encode Γ goal t e))
    (accepted : TypedSKExecutableAcceptance.accept Γ t goal e = .ok ()) :
    let output := TypedSKProofWire.encode Γ goal t e
    (route pos neg).eval (encode Γ goal) = Part.some output ∧
      TypedSKProofWire.decode Γ goal output = some (t,e) ∧
      TypedSKExecutableAcceptance.accept Γ t goal e = .ok () := by
  exact ⟨by simpa [on_request, success] using produced,
    (TypedSKProofWire.decode_exact _ _ _ _ _).2 rfl, accepted⟩

theorem negative_wire (pos neg : Code) (Γ : List Ty) (goal : Ty) (m : Model)
    (failed : search Γ goal = false)
    (produced : neg.eval (encode Γ goal) = Part.some (TypedSKNegativeProofWire.encodeNegative Γ goal m))
    (checked : TypedSKCountermodel.check Γ goal m = .ok ()) :
    let output := TypedSKNegativeProofWire.encodeNegative Γ goal m
    (route pos neg).eval (encode Γ goal) = Part.some output ∧
      TypedSKNegativeProofWire.verifyNegative Γ goal output = some (.ok ()) := by
  exact ⟨by simpa [on_request, failed] using produced, by
    rw [TypedSKNegativeProofWire.verifyNegative,
      (TypedSKNegativeProofWire.decodeNegative_exact _ _ _ _).2 rfl, Option.map_some, checked]⟩

#print axioms malformed
#print axioms on_request
#print axioms positive_wire
#print axioms negative_wire
end D5.S0.Rewriting.P4UnifiedDispatch
