import CompactFirstHalt
import Seam
import Batteries.Tactic.OpenPrivate

set_option autoImplicit false
namespace D5.S0.Rewriting.P4CompactReplay

open Nat.Partrec (Code)
open TypedSK (Ty Term)
open TypedSKCodec (encodeInput encodeResult)
open TypedSKValueCodec (bitCode packRun)
open TypedSKProofEvidence (extract extract_valid)
open TypedSKProofAcceptance (Evidence readRun)
open TypedSKExecutableAcceptance (checkingTarget normalizingTarget)
open private isFuel from FirstReplay
open private Scalar Scalar.code Scalar.value Scalar.correct comp_eval pair_eval left_eval right_eval
  from D5.S0.Rewriting.TypedSKRunCode
open P4PositiveEndpoint (assemble producer contextWidth prepared exact_positive)

/-- One numerical program from a term frame returns both least budgets
and both complete outputs of the unchanged source machines. -/
def compactBoth : Code := .pair (first checkingTarget) (first normalizingTarget)

theorem same_on_extract (Γ : List Ty) (a : Ty) (t : Term) (e : Evidence)
    (found : extract Γ a = some (t,e)) :
    compactBoth.eval (bitCode (encodeInput Γ t)) =
      P4FirstReplay.both.eval (bitCode (encodeInput Γ t)) := by
  obtain ⟨yes,checkEarly,normalEarly⟩ := extract_valid Γ a t e found
  obtain ⟨checked,normal⟩ :=
    (TypedSKProofAcceptance.replay_iff checkingTarget normalizingTarget Γ t a e).mp yes
  have checkDone : isFuel (readRun checkingTarget e.checkingFuel (encodeInput Γ t)) = false := by
    rw [checked]
    rfl
  have normDone : isFuel (readRun normalizingTarget e.evaluationFuel (encodeInput Γ t)) = false := by
    rw [normal]
    rfl
  rw [P4FirstReplay.extract_replay Γ a t e found]
  simp only [compactBoth, pair_eval, first_exact _ _ _ checkDone checkEarly,
    first_exact _ _ _ normDone normalEarly, checked, normal, Part.bind_some, Part.map_some]

/-- Accepts the original request and an already computed typed term frame.
Fuel and the normal frame are computed by the numerical program. -/
def compactPositive : Code := .comp (Scalar.code assemble)
  (.pair (.pair .left (.comp (Scalar.code contextWidth) .left))
    (.pair .right (.comp compactBoth .right)))

theorem positive_exact (Γ : List Ty) (a : Ty) (t : Term) (e : Evidence)
    (found : extract Γ a = some (t,e)) :
    compactPositive.eval (Nat.pair (TypedSKGoalCodec.encode Γ a) (bitCode (encodeInput Γ t))) =
      Part.some (TypedSKProofWire.encode Γ a t e) := by
  have old := exact_positive Γ a t e found
  simp only [producer, prepared, comp_eval, pair_eval, left_eval, right_eval,
    Nat.unpair_pair, Part.bind_some] at old
  simp only [compactPositive, comp_eval, pair_eval, left_eval, right_eval, Nat.unpair_pair,
    Part.bind_some, same_on_extract Γ a t e found]
  exact old

#print axioms positive_exact
end D5.S0.Rewriting.P4CompactReplay
