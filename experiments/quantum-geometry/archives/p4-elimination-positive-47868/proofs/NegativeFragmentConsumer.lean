import NegativeIngress
import D5.S0.Rewriting.TypedSKNegativeProofWire

set_option autoImplicit false
namespace D5.S0.Rewriting.P4NegativeFragmentConsumer

open Nat.Partrec (Code)
open TypedSK (Ty)
open TypedSKCountermodel (Model Failure)
open TypedSKGoalCodec (encode)
open P4NegativeConeCode (pack push packed_length)
open P4NegativeModelEndpoint (payload)
open private Scalar Scalar.code Scalar.value Scalar.correct
  comp fst snd pair lit dispatch dispatch_value from D5.S0.Rewriting.TypedSKRunCode
open private equalFlag equalFlag_value from PairBoundaryCode

private def enclosingRequest : Scalar := comp fst snd
private def enclosingTag : Scalar := comp fst (comp snd snd)
private def guardRequest : Scalar := comp equalFlag (pair fst enclosingRequest)
private def guardTag : Scalar := comp equalFlag (pair enclosingTag (lit 1))

/-- Fixed numerical check of the exact request and negative tag.
Input is (expected original request, produced fragment). -/
def requestMatches : Code := Scalar.code (dispatch guardRequest (lit 0) guardTag)

theorem matches_exact (raw fragment : Nat) :
    requestMatches.eval (Nat.pair raw fragment) =
      Part.some (if raw = fragment.unpair.1 ∧ fragment.unpair.2.unpair.1 = 1 then 1 else 0) := by
  rw [requestMatches, Scalar.correct]
  simp only [dispatch_value, guardRequest, guardTag, enclosingRequest, enclosingTag,
    pair, comp, fst, snd, equalFlag_value, Nat.unpair_pair, lit]
  split <;> rename_i h <;> simp [h]

private def readRows : Nat → Nat → Option (List (Nat × Nat))
  | 0, n => if n = 0 then some [] else none
  | count + 1, n => (readRows count n.unpair.2).map (n.unpair.1.unpair :: ·)

private def decodeRows (data : Nat) : Option (List (Nat × Nat)) :=
  readRows data.unpair.1 data.unpair.2

private theorem rows_round_trip (xs : List (Nat × Nat)) :
    decodeRows (pack (xs.map fun p => Nat.pair p.1 p.2)) = some xs := by
  induction xs with
  | nil => rfl
  | cons row rows ih =>
    obtain ⟨a,b⟩ := row
    simp only [List.map_cons, pack.eq_2, push, decodeRows, Nat.unpair_pair, readRows]
    exact congrArg (Option.map ((a,b) :: ·)) ih

def readModel (n : Nat) : Option Model := do
  let (sizeRoot, pairLists) := n.unpair
  let (edges, atoms) := pairLists.unpair
  let es ← decodeRows edges
  let vals ← decodeRows atoms
  pure ⟨sizeRoot.unpair.1, sizeRoot.unpair.2, es, vals⟩

theorem model_round_trip (m : Model) : readModel (payload m) = some m := by
  cases m
  simp [readModel, payload, rows_round_trip, pure]

def decode (Γ : List Ty) (goal : Ty) (fragment : Nat) : Option Model :=
  if encode Γ goal = fragment.unpair.1 ∧ fragment.unpair.2.unpair.1 = 1 then
    readModel fragment.unpair.2.unpair.2
  else none

def check (Γ : List Ty) (goal : Ty) (fragment : Nat) : Option (Except Failure Unit) :=
  (decode Γ goal fragment).map (TypedSKCountermodel.check Γ goal)

theorem other_request (Γ : List Ty) (goal : Ty) (fragment : Nat)
    (mismatch : encode Γ goal ≠ fragment.unpair.1) : check Γ goal fragment = none := by
  simp [check, decode, mismatch]

theorem decode_produced (Γ : List Ty) (goal : Ty) :
    (P4NegativeIngress.certificate.eval (encode Γ goal)).map (decode Γ goal) =
      Part.some (TypedSKCountermodel.extract Γ goal) := by
  rw [P4NegativeIngress.request_exact, Part.map_some]
  cases TypedSKCountermodel.extract Γ goal <;>
    simp [decode, model_round_trip, show (0 : Nat).unpair = (0, 0) from rfl]

theorem accepts_produced (Γ : List Ty) (goal : Ty) (out : Nat) (model : Model)
    (gives : P4NegativeIngress.certificate.eval (encode Γ goal) = Part.some out)
    (decoded : decode Γ goal out = some model) :
    check Γ goal out = some (.ok ()) := by
  have actual := decode_produced Γ goal
  rw [gives, Part.map_some, decoded, Part.some_inj] at actual
  simp only [check, decoded, Option.map_some]
  exact congrArg some (TypedSKCountermodel.extract_valid Γ goal model actual.symm).1

def canonicalWire (Γ : List Ty) (goal : Ty) (fragment : Nat) : Option Nat :=
  (decode Γ goal fragment).map (TypedSKNegativeProofWire.encodeNegative Γ goal)

theorem to_wire_checked (Γ : List Ty) (goal : Ty) (fragment wire : Nat)
    (gives : P4NegativeIngress.certificate.eval (encode Γ goal) = Part.some fragment)
    (serialized : canonicalWire Γ goal fragment = some wire) :
    TypedSKNegativeProofWire.verifyNegative Γ goal wire = some (.ok ()) := by
  obtain ⟨model, decoded, framed⟩ := Option.map_eq_some_iff.mp serialized
  have sound := accepts_produced Γ goal fragment model gives decoded
  simp only [check, decoded, Option.map_some] at sound
  exact (TypedSKNegativeProofWire.verifyNegative_exact _ _ _).mpr ⟨model, framed.symm, Option.some.inj sound⟩

#print axioms matches_exact
#print axioms accepts_produced
#print axioms to_wire_checked
end D5.S0.Rewriting.P4NegativeFragmentConsumer
