import EvalLaws
import CompactSaturation
import RootAddress
import Batteries.Tactic.OpenPrivate

set_option autoImplicit false
namespace D5.S0.Rewriting.P4SharedSaturationIngress

open Nat.Partrec (Code)
open TypedSK (Ty)
open TypedSKProofSearch (formulas trace search)
open TypedSKGoalCodec (encode)
open TypeFieldSequence (pack)
open P4WorldIndices (markedStates mask)
open TypeASTTableIndexed (reader_formulas)
open P4RootAddress (fastReader rootOnly root_exact)
open P4CompactSaturation (settle original_bitmap original_decision)
open P4RootAddress (fromFields)
open private withFormulas assemble measure from RootAddress
open private fromRequest from RootAddress
open private Scalar Scalar.code
  from D5.S0.Rewriting.TypedSKRunCode
open private getBit from BitmapRoundCode
open private packSweep columns_exact from CompactSaturation
open P4CompactSaturation (bitmap)

private def decoded : Code := .pair TypeFieldSequenceShell.reader .left
private def shared : Code := .comp withFormulas decoded
private def rootStats : Code := .comp (Scalar.code assemble) measure

/-- The raw bit parser and ordered formula-table generator each run once.
Both output branches consume the same actual decoded data. -/
def prepare : Code := .comp (.pair rootStats .left) shared

private theorem root_user (raw : Nat) :
    (.comp rootStats shared : Code).eval raw = fastReader.eval raw := by
  simp only [rootStats, shared, decoded, fastReader, fromRequest, fromFields, Roadmap45.EvalLaws.composition, Part.bind_assoc]

theorem prepares (Γ : List Ty) (goal : Ty) :
    prepare.eval (encode Γ goal) =
      Part.some (Nat.pair
        (Nat.pair
          (Nat.pair (formulas Γ goal).length (2^(formulas Γ goal).length*(formulas Γ goal).length))
          (mask (formulas Γ goal) Γ * (formulas Γ goal).length + (formulas Γ goal).idxOf goal))
        (pack (formulas Γ goal))) := by
  let raw := encode Γ goal
  let fields := Nat.pair (pack (goal :: Γ)) raw.unpair.1
  have framed : decoded.eval raw = Part.some fields := by
    simp only [decoded, raw, fields, Roadmap45.EvalLaws.pairing, TypeFieldSequenceShell.reader_goal, Roadmap45.EvalLaws.firstProjection,
      Part.bind_some, Part.map_some]
  have table := reader_formulas Γ goal
  change (Code.comp TypeASTTableIndexed.table decoded).eval raw = _ at table
  rw [Roadmap45.EvalLaws.composition, framed, Part.bind_some] at table
  have sharing : shared.eval raw = Part.some (Nat.pair (pack (formulas Γ goal)) fields) := by
    simp only [shared, withFormulas, Roadmap45.EvalLaws.composition, Roadmap45.EvalLaws.pairing, framed, table, Code.eval_id,
      Part.bind_some, Part.map_some]
  have root := root_user raw
  change (Code.comp rootStats shared).eval raw = fastReader.eval (encode Γ goal) at root
  rw [columns_exact, Roadmap45.EvalLaws.composition, sharing, Part.bind_some] at root
  change prepare.eval raw = _
  simp only [prepare, Roadmap45.EvalLaws.composition, sharing, Part.bind_some, Roadmap45.EvalLaws.pairing, root, Roadmap45.EvalLaws.firstProjection,
    Nat.unpair_pair, Part.map_some]

private def size : Code := .comp .left (.comp .left .left)
private def stateCount : Code := .comp .right (.comp .left .left)
private def rootPosition : Code := .comp .right .left
private def payload : Code := .pair (.pair (.pair .right size) stateCount) stateCount
private def use : Code := .comp (Scalar.code getBit) (.pair (.comp settle payload) rootPosition)

def decision : Code := .comp use prepare

theorem exact (Γ : List Ty) (goal : Ty) :
    decision.eval (encode Γ goal) = Part.some (if search Γ goal then 1 else 0) := by
  have old := original_decision Γ goal
  simp only [P4CompactSaturation.decision, bitmap, packSweep, P4RootAddress.rootOnly,
    Roadmap45.EvalLaws.composition, Roadmap45.EvalLaws.pairing, columns_exact, reader_formulas, Roadmap45.EvalLaws.firstProjection, Roadmap45.EvalLaws.secondProjection,
    Part.bind_some, Part.map_some, Nat.unpair_pair] at old
  simp only [decision, use, payload, rootPosition, size, stateCount, Roadmap45.EvalLaws.composition, Roadmap45.EvalLaws.pairing,
    prepares, Part.bind_some, Part.map_some, Roadmap45.EvalLaws.firstProjection, Roadmap45.EvalLaws.secondProjection, Nat.unpair_pair]
  exact old

#print axioms prepares
#print axioms exact
end D5.S0.Rewriting.P4SharedSaturationIngress
