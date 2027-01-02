import SharedSaturationIngress
import Batteries.Tactic.OpenPrivate

set_option autoImplicit false
namespace D5.S0.Rewriting.P4ModelObservation

open Nat.Partrec (Code)
open TypedSK (Ty)
open TypedSKGoalCodec (encode)
open TypedSKProofSearch (formulas trace search)
open TypeFieldSequence (pack)
open P4WorldIndices (mask markedStates)
open P4CompactSaturation (settle)
open P4FormulaDimensions (formula_width)
open P4FormulaContextMask (project_exact)
open private shared decoded from SharedSaturationIngress
open private withFormulas measure dimensionsArg maskArg originalWidth contextTail from RootAddress
open private cons from TypeFieldSequence
open private getBit bit_value multiply from BitmapRoundCode
open private Scalar Scalar.code Scalar.value Scalar.correct
  arg lit fst snd comp pair add add_value inc repeatStep dispatch dispatch_value
  comp_eval pair_eval left_eval right_eval from D5.S0.Rewriting.TypedSKRunCode
open private packSweep columns_exact from CompactSaturation
open private card card_value from FormulaDimensions

/-- The tagged root mask uses the original absolute world ordering. The
bitmap remains in the full, unfiltered world × formula domain. -/
def packet (m root bits : Nat) : Nat := Nat.pair m (Nat.pair root bits)

-- The shared source produces the table and the original predecoded frame.
private def countData : Scalar := pair (pair fst (comp card fst)) snd
private def prepared : Code := .comp (.pair (.comp (Scalar.code countData) (measure : Code)) .left) shared
-- Input is (((formula count, state count), root mask), table).
private def m : Code := .comp .left (.comp .left .left)
private def n : Code := .comp .right (.comp .left .left)
private def sweepArgs : Code := .pair (.pair (.pair .right m) n) n
private def packed : Code := .pair .left (.comp settle sweepArgs)

private def observationData : Scalar :=
  pair (comp fst (comp fst fst)) (pair (comp snd fst) snd)

/-- Return (formula count,(absolute root mask,original settled bitmap)). -/
def observation : Code := .comp (Scalar.code observationData) (.comp packed prepared)

private theorem prepared_exact (Γ : List Ty) (goal : Ty) :
    let u := formulas Γ goal
    prepared.eval (encode Γ goal) =
      Part.some (Nat.pair (Nat.pair (Nat.pair u.length (2 ^ u.length * u.length)) (mask u Γ))
        (pack u)) := by
  let u := formulas Γ goal
  let raw := encode Γ goal
  let fields := Nat.pair (pack (goal :: Γ)) raw.unpair.1
  have framed : decoded.eval raw = Part.some fields := by
    simp only [decoded, raw, fields, pair_eval, TypeFieldSequenceShell.reader_goal, left_eval,
      Part.bind_some, Part.map_some]
  have table := P4RawFormulaReader.reader_formulas Γ goal
  change (Code.comp TypeASTTableIndexed.table decoded).eval raw = _ at table
  rw [comp_eval, framed, Part.bind_some] at table
  have sharedExact : shared.eval raw = Part.some (Nat.pair (pack u) fields) := by
    simp only [shared, withFormulas, comp_eval, pair_eval, framed, table, Code.eval_id,
      Part.bind_some, Part.map_some, u]
  have bounds := P4RootAddress.raw_loop_bounds Γ goal
  change prepared.eval raw = _
  simp only [prepared, comp_eval, pair_eval, sharedExact, Part.bind_some, left_eval, Nat.unpair_pair]
  rw [show (measure : Code) = Code.pair (.comp P4FormulaDimensions.formulaWidth (Scalar.code dimensionsArg)) (.comp P4FormulaContextMask.projectMask (Scalar.code maskArg)) from rfl, pair_eval, comp_eval, comp_eval, Scalar.correct dimensionsArg, Scalar.correct maskArg]
  simp only [dimensionsArg, maskArg, originalWidth, contextTail, pair, comp, fst, snd, Nat.unpair_pair,
    Part.bind_some, fields, pack, cons]
  rw [formula_width _ _ bounds.2, project_exact _ _ _ _ bounds.1 bounds.2]
  simp only [Part.bind_some, Part.map_some, Scalar.correct]
  simp [countData, pair, comp, fst, snd, card_value, u]

/-- Read the actual original compact sweep without requiring caller-supplied
marks or a caller-supplied cone. -/
theorem observation_exact (Γ : List Ty) (goal : Ty) :
    observation.eval (encode Γ goal) =
      Part.some (packet (formulas Γ goal).length (mask (formulas Γ goal) Γ)
        (markedStates (formulas Γ goal) (trace Γ goal))) := by
  have source := P4CompactSaturation.original_bitmap Γ goal
  simp only [P4CompactSaturation.bitmap, packSweep,
    columns_exact, P4RawFormulaReader.reader_formulas, left_eval, right_eval,
    comp_eval, pair_eval, Nat.unpair_pair, Part.bind_some, Part.map_some] at source
  simp only [observation, comp_eval, packed, prepared_exact, pair_eval, left_eval, right_eval,
    sweepArgs, m, n, Nat.unpair_pair, Part.bind_some, Part.map_some, source]
  rw [Scalar.correct]
  simp [observationData, packet, comp, fst, snd, pair]

private def markAddress : Scalar := comp multiply (pair (comp fst snd) fst)
private def rootFlag : Scalar := comp getBit (pair (comp snd snd) markAddress)
private def negativePacket : Scalar := dispatch rootFlag (pair (lit 1) arg) (lit 0)

/-- Return zero on a positive root; on a negative root return the tagged
absolute root mask and actual settled bitmap. -/
def negative : Code := .comp (Scalar.code negativePacket) observation

theorem negative_exact (Γ : List Ty) (goal : Ty) :
    negative.eval (encode Γ goal) =
      Part.some (if search Γ goal then 0 else Nat.pair 1
        (packet (formulas Γ goal).length (mask (formulas Γ goal) Γ)
          (markedStates (formulas Γ goal) (trace Γ goal)))) := by
  have root := P4CompactSaturation.original_decision Γ goal
  simp only [P4CompactSaturation.decision, P4CompactSaturation.original_bitmap,
    P4RootAddress.root_exact, P4RootAddress.goal_index, Nat.add_zero, pair_eval, comp_eval,
    Part.bind_some, Part.map_some, Scalar.correct, bit_value, Part.some_inj] at root
  simp only [negative, comp_eval, observation_exact, Part.bind_some, Scalar.correct,
    negativePacket, dispatch_value, rootFlag, markAddress, multiply, bit_value, packet,
    fst, snd, comp, pair, Nat.unpair_pair, root, lit, arg]
  cases search Γ goal <;> rfl

/-- Read an absolute slot at that world and formula ordinal. Input is
((formula count, settled bits),(absolute world, formula ordinal)). -/
private def atomAddress : Scalar :=
  add (comp multiply (pair (comp fst snd) (comp fst fst))) (comp snd snd)

def atomAt : Code := Scalar.code (comp getBit (pair (comp snd fst) atomAddress))

theorem atom_at (m bits w ordinal : Nat) :
    atomAt.eval (Nat.pair (Nat.pair m bits) (Nat.pair w ordinal)) =
      Part.some (if bits.testBit (w * m + ordinal) then 1 else 0) := by
  rw [atomAt, Scalar.correct]
  simp [atomAddress, bit_value, multiply, comp, pair, fst, snd, add_value]

#print axioms observation_exact
#print axioms negative_exact
#print axioms atom_at
end D5.S0.Rewriting.P4ModelObservation
