import ProofTermAST
import TypeFieldSequenceShell
import RootAddress
import Batteries.Tactic.OpenPrivate

set_option autoImplicit false
namespace D5.S0.Rewriting.P4ProofTermAST

open Nat.Partrec (Code)
open TypedSK (Ty Term HasType)
open TypedSKGoalCodec (encode)
open TypeFieldAST (ast)
open TypeFieldSequence (pack)
open private cons from TypeFieldSequence
open private equalFlag equalFlag_value from PairBoundaryCode
open private identityAST from ProofTermAST
open private Scalar Scalar.value Scalar.code Scalar.correct fst snd lit comp pair dispatch dispatch_value
  comp_eval pair_eval left_eval right_eval from D5.S0.Rewriting.TypedSKRunCode

private def payload : Scalar := comp snd fst
private def target : Scalar := comp fst payload
private def assumptions : Scalar := comp snd payload
private def hypPacket : Scalar := pair target (pair assumptions snd)

/-- Parse the original request to its ordered assumption table, then build
the annotated variable for its first matching position. -/
def preparedHypothesis : Code := .comp hypothesis (Scalar.code hypPacket)

def rootHypothesis : Code :=
  .comp preparedHypothesis (.pair TypeFieldSequenceShell.reader .left)

theorem original_hypothesis (Γ : List Ty) (goal : Ty) :
    rootHypothesis.eval (encode Γ goal) =
      Part.some (if goal ∈ Γ then Nat.pair 1 (term (.var (Γ.idxOf goal))) else 0) := by
  simp only [rootHypothesis, preparedHypothesis, comp_eval, pair_eval, TypeFieldSequenceShell.reader_goal,
    left_eval, right_eval, Part.bind_some, Part.map_some, hypPacket, target, assumptions, payload,
    comp, pair, fst, snd, pack, cons, Nat.unpair_pair]
  exact hypothesis_exact Γ goal _ (P4RootAddress.raw_loop_bounds Γ goal).1

private def headType : Scalar := comp fst snd
private def rest : Scalar := comp snd snd
private def typeTag : Scalar := comp fst headType
private def typeLeft : Scalar := comp fst (comp snd headType)
private def typeRight : Scalar := comp snd (comp snd headType)
private def one : Scalar := lit 1
private def zero : Scalar := lit 0
private def same : Scalar := comp equalFlag (pair typeLeft typeRight)
private def recognize : Scalar :=
  dispatch rest
    (dispatch typeTag zero
      (dispatch same zero (pair one (comp identityAST typeLeft))))
    zero

/-- A closed diagonal implication admits the annotated SK identity proof.
Use a separate existence tag, and reject all other shapes at this endpoint. -/
def preparedIdentity : Code := Scalar.code recognize

def rootIdentity : Code := .comp preparedIdentity TypeFieldSequenceShell.reader

private theorem closed_identity_payload (a b : Ty) :
    Scalar.value recognize (pack [.arr a b]) =
      if a = b then Nat.pair 1 (term (TypedSK.identity a)) else 0 := by
  have identityValue : Scalar.value identityAST (ast a) = term (TypedSK.identity a) := by
    have ev := identity_exact a
    rw [identity, Scalar.correct, Part.some_inj] at ev
    exact ev
  have comparison : (ast a = ast b) ↔ a = b :=
    ⟨fun eq => TypeFieldAST.ast_injective eq, fun same => congrArg ast same⟩
  change Scalar.value recognize (Nat.pair 1 (Nat.pair (Nat.pair 1 (Nat.pair (ast a) (ast b))) 0)) = _
  simp only [recognize, dispatch_value, rest, typeTag, headType, typeLeft, typeRight, same,
    comp, pair, fst, snd, Nat.unpair_pair, zero, one, lit, ite_true,
    Nat.one_ne_zero, ite_false, equalFlag_value, identityValue, comparison]
  split <;> simp_all

theorem original_identity (Γ : List Ty) (goal : Ty) :
    rootIdentity.eval (encode Γ goal) =
      Part.some (match Γ, goal with
        | [], .arr a b => if a = b then Nat.pair 1 (term (TypedSK.identity a)) else 0
        | _, _ => 0) := by
  simp only [rootIdentity, preparedIdentity, comp_eval, TypeFieldSequenceShell.reader_goal, Part.bind_some, Scalar.correct]
  cases Γ with
  | nil =>
    cases goal with
    | atom n =>
      change Part.some (Scalar.value recognize (Nat.pair 1 (Nat.pair (Nat.pair 0 n) 0))) = Part.some 0
      simp [recognize, dispatch_value, rest, typeTag, headType, comp, fst, snd, Nat.unpair_pair, zero, lit]
    | arr a b => rw [closed_identity_payload]
  | cons h r =>
    have present : pack (h :: r) ≠ 0 := TypeFieldSequence.pack_nonempty _ _
    rw [recognize, dispatch_value]
    have tail : Scalar.value rest (pack (goal :: h :: r)) = pack (h :: r) := by
      change Scalar.value rest (Nat.pair 1 (Nat.pair (ast goal) (pack (h :: r)))) = _
      simp only [rest, comp, snd, Nat.unpair_pair]
    rw [tail]

    simp [present, zero, lit]

#print axioms original_hypothesis
#print axioms original_identity
end D5.S0.Rewriting.P4ProofTermAST
