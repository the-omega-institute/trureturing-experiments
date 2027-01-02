import EvalLaws
import SmallSweep
import RootAddress
import TypeASTTableIndexed
import Batteries.Tactic.OpenPrivate

set_option autoImplicit false
namespace D5.S0.Rewriting.P4CompactSaturation

open Nat.Partrec (Code)
open TypedSK (Ty)
open TypedSKProofSearch (formulas trace search)
open TypedSKGoalCodec (encode)
open TypeFieldSequence (pack)
open P4WorldIndices (markedStates mask)
open private controls core from SmallSweep
open P4SmallSweep (source_round)
open private numericUpdate boundedRounds slotList describes getBit bit_value decideRoot rootInputs
  from BitmapRoundCode
open P4AddressCode (iterate_round_eval frozen_trace_bitmap frozen_root_decision getBit_eval)
open private formulas_closed from D5.S0.Rewriting.TypedSKProofSearch
open private deduplicated from WorldIndices
open private Scalar Scalar.code Scalar.value Scalar.correct
  arg lit fst snd comp pair repeatStep
  from D5.S0.Rewriting.TypedSKRunCode

private def carry (table m n marks : Nat) : Nat :=
  Nat.pair (Nat.pair (Nat.pair table m) n) marks

private def tabSize : Scalar := comp fst fst
private def nArg : Scalar := comp snd fst
private def iterate : Scalar :=
  pair fst (comp core (pair (pair tabSize snd) nArg))

private theorem round_step (u : List Ty) (marks : Nat) (unique : u.Nodup)
    (domains : ∀ a b, Ty.arr a b ∈ u → a ∈ u) :
    Scalar.value iterate (carry (pack u) u.length (2^u.length*u.length) marks) =
      carry (pack u) u.length (2^u.length*u.length) (numericUpdate u marks) := by
  have active := source_round u marks unique domains
  rw [P4SmallSweep.run, Scalar.correct, Part.some_inj] at active
  unfold numericUpdate
  simp only [iterate, pair, comp, fst, snd, carry, Nat.unpair_pair, tabSize, nArg]
  exact congrArg (Nat.pair _) active

private def begin : Scalar := pair fst (lit 0)
private def saturation : Scalar := comp snd (comp (repeatStep iterate) (pair begin snd))

/-- The encoded ordered formula table, its width and number of states are
ordinary input data. Each round starts with its retained incoming marks. -/
def settle : Code := Scalar.code saturation

private theorem iterate_exact (u : List Ty) (marks fuel : Nat) (unique : u.Nodup)
    (domains : ∀ a b, Ty.arr a b ∈ u → a ∈ u) :
    ((Scalar.value iterate)^[fuel]) (carry (pack u) u.length (2^u.length*u.length) marks) =
      carry (pack u) u.length (2^u.length*u.length) (((numericUpdate u)^[fuel]) marks) := by
  induction fuel with
  | zero => rfl
  | succ n ih => rw [Function.iterate_succ_apply', ih, round_step u _ unique domains,
                    Function.iterate_succ_apply']

theorem settle_exact (u : List Ty) (unique : u.Nodup)
    (domains : ∀ a b, Ty.arr a b ∈ u → a ∈ u) :
    settle.eval (Nat.pair (Nat.pair (Nat.pair (pack u) u.length) (2^u.length*u.length))
      (2^u.length*u.length)) =
      Part.some (((numericUpdate u)^[2^u.length*u.length]) 0) := by
  rw [settle, Scalar.correct]
  simp only [saturation, comp, repeatStep, pair, begin, fst, snd, Nat.unpair_pair, lit]
  rw [show Nat.pair (Nat.pair (Nat.pair (pack u) u.length) (2^u.length*u.length)) 0 =
    carry (pack u) u.length (2^u.length*u.length) 0 from rfl, iterate_exact u _ _ unique domains]
  simp only [carry, Nat.unpair_pair]

private def packSweep : Code :=
  .pair (.pair TypeASTTableIndexed.reader (.comp .left (.comp .left P4RootAddress.fastReader)))
    (.comp .right (.comp .left P4RootAddress.fastReader))

def bitmap : Code := .comp settle (.pair packSweep (.comp .right (.comp .left P4RootAddress.fastReader)))

private theorem columns_exact (Γ : List Ty) (goal : Ty) :
    P4RootAddress.fastReader.eval (encode Γ goal) =
      Part.some (Nat.pair (Nat.pair (formulas Γ goal).length
        (2^(formulas Γ goal).length * (formulas Γ goal).length))
        (mask (formulas Γ goal) Γ * (formulas Γ goal).length + (formulas Γ goal).idxOf goal)) := by
  rw [P4RootAddress.original_exact, Nat.mul_comm (formulas Γ goal).length]

/-- For the original request, build just the formulas and run the fixed sweep
until every original possible state has had its required number of rounds. -/
theorem original_bitmap (Γ : List Ty) (goal : Ty) :
    bitmap.eval (encode Γ goal) = Part.some (markedStates (formulas Γ goal) (trace Γ goal)) := by
  simp only [bitmap, packSweep, Roadmap45.EvalLaws.composition, Roadmap45.EvalLaws.pairing, columns_exact, Roadmap45.EvalLaws.firstProjection, Roadmap45.EvalLaws.secondProjection,
    Part.bind_some, Part.map_some, Nat.unpair_pair, TypeASTTableIndexed.reader_formulas]
  have distinct : (formulas Γ goal).Nodup := by unfold formulas; exact deduplicated _
  have domain (a b : Ty) : Ty.arr a b ∈ formulas Γ goal → a ∈ formulas Γ goal :=
    fun h => (formulas_closed Γ goal h).1
  rw [settle_exact _ distinct domain]
  have full := frozen_trace_bitmap Γ goal
  dsimp only at full
  rw [iterate_round_eval] at full
  exact full

def decision : Code := .comp (Scalar.code getBit) (.pair bitmap P4RootAddress.rootOnly)

theorem original_decision (Γ : List Ty) (goal : Ty) :
    decision.eval (encode Γ goal) = Part.some (if search Γ goal then 1 else 0) := by
  let u := formulas Γ goal
  let p := mask u Γ * u.length + u.idxOf goal
  have old := frozen_root_decision Γ goal
  have exposure : Scalar.code decideRoot =
      .comp (Scalar.code getBit) (.pair (.comp (Scalar.code boundedRounds) .left) .right) := rfl
  dsimp only at old
  rw [exposure] at old
  simp only [Roadmap45.EvalLaws.composition, Roadmap45.EvalLaws.pairing, Roadmap45.EvalLaws.firstProjection, Roadmap45.EvalLaws.secondProjection, Nat.unpair_pair, Part.bind_some, Part.map_some,
    frozen_trace_bitmap] at old
  simp only [decision, Roadmap45.EvalLaws.composition, Roadmap45.EvalLaws.pairing, original_bitmap, P4RootAddress.root_exact,
    Part.bind_some, Part.map_some]
  exact old

#print axioms original_bitmap
#print axioms original_decision
end D5.S0.Rewriting.P4CompactSaturation
