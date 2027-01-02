import RawFormulaReader
import Batteries.Tactic.OpenPrivate

set_option autoImplicit false
namespace D5.S0.Rewriting.P4ReaderEquivalence

open Nat.Partrec (Code)
open TypedSKCodec (decodeResult)
open TypedSKValueCodec (bitCode bitDecode)
open private Scalar Scalar.code Scalar.value Scalar.correct
  arg lit inc fst snd comp pair repeatStep pred dispatch dispatch_value
  comp_eval pair_eval left_eval from D5.S0.Rewriting.TypedSKRunCode

/-- Both field consumers use the same decoded canonical type frame. -/
private def decodedField (raw : Nat) : Nat :=
  ((bitDecode raw).bind fun bits =>
    match decodeResult bits with
    | some (.accepted a) => some (TypeFieldAST.success a)
    | _ => none).getD 0

private def advance (n : Nat) : Nat :=
  if n.unpair.1 = 0 then 0 else
    let raw := n.unpair.2.unpair.1
    if raw = 0 then n else
      let fields := (raw - 1).unpair
      let recovered := decodedField fields.1
      if recovered = 0 then 0 else
        Nat.pair 1 (Nat.pair fields.2
          (Nat.pair 1 (Nat.pair recovered.unpair.2 n.unpair.2.unpair.2)))

private def final (n : Nat) : Nat :=
  if n.unpair.2.unpair.1 = 0 then n.unpair.2.unpair.2 else 0

private def fieldsValue (input : Nat) : Nat :=
  final ((advance^[input.unpair.2]) (Nat.pair 1 (Nat.pair input.unpair.1 0)))

namespace Original
open private step finish recover decoder popRaw consume rem acc result from TypeFieldSequence
private theorem advance_value (n : Nat) : Scalar.value step n = advance n := by
  simp only [step, advance, dispatch_value, lit, fst, snd, rem, arg, id_eq, consume,
    comp, pair, popRaw, pred, acc, decoder, result, decodedField, Nat.unpair_pair]
  rfl

private theorem final_value (n : Nat) : Scalar.value finish n = final n := by
  simp [finish, rem, acc, final, dispatch_value, comp, fst, snd, lit]

theorem fields_eq (input : Nat) : TypeFieldSequence.fields.eval input = Part.some (fieldsValue input) := by
  rw [TypeFieldSequence.fields, Scalar.correct]
  have stepSame : Scalar.value step = advance := funext advance_value
  simp only [recover, comp, repeatStep, pair, lit, fst, snd, Nat.unpair_pair,
    stepSame, final_value, fieldsValue]
end Original

namespace Optimized
open private step finish recover decoder popRaw consume rem acc result from TypeFieldSequenceShell
private theorem advance_value (n : Nat) : Scalar.value step n = advance n := by
  simp only [step, advance, dispatch_value, lit, fst, snd, rem, arg, id_eq, consume,
    comp, pair, popRaw, P4PairPredecessor.fast_value, acc, decoder, result, decodedField, Nat.unpair_pair]
  rfl

private theorem final_value (n : Nat) : Scalar.value finish n = final n := by
  simp [finish, rem, acc, final, dispatch_value, comp, fst, snd, lit]

theorem fields_eq (input : Nat) : TypeFieldSequenceShell.fields.eval input = Part.some (fieldsValue input) := by
  rw [TypeFieldSequenceShell.fields, Scalar.correct]
  have stepSame : Scalar.value step = advance := funext advance_value
  simp only [recover, comp, repeatStep, pair, lit, fst, snd, Nat.unpair_pair,
    stepSame, final_value, fieldsValue]
end Optimized

theorem framing_eval (input : Nat) :
    GoalFrameSequenceFast.reader.eval input = GoalFrameSequenceCode.reader.eval input := by
  by_cases canonical : ∃ p ps, input = bitCode (GoalFrameSequenceCode.frames (p :: ps))
  · obtain ⟨p,ps,actual⟩ := canonical
    have new := (GoalFrameSequenceFast.reader_success_iff input (p :: ps) (by simp)).mpr actual
    have old := (GoalFrameSequenceCode.reader_success_iff input (p :: ps) (by simp)).mpr actual
    rw [new, old, GoalFrameSequenceFast.pack_same]
  · have old := GoalFrameSequenceCode.reader_rejects input (fun p ps h => canonical ⟨p,ps,h⟩)
    have new := GoalFrameSequenceFast.reader_rejects input (fun p ps h => canonical ⟨p,ps,h⟩)
    exact new.trans old.symm

theorem fields_eval (input : Nat) :
    TypeFieldSequenceShell.fields.eval input = TypeFieldSequence.fields.eval input := by
  rw [Optimized.fields_eq, Original.fields_eq]

theorem sequence_eval (input : Nat) :
    TypeFieldSequenceShell.reader.eval input = TypeFieldSequence.reader.eval input := by
  rw [TypeFieldSequenceShell.reader, TypeFieldSequence.reader, comp_eval, comp_eval, pair_eval,
    pair_eval, framing_eval]
  simp only [fields_eval]

/-- Consumers may substitute the optimized reader at every numerical input.
This includes malformed framing and payloads, not just actual source requests. -/
theorem formulas_eval (input : Nat) :
    P4RawFormulaReader.reader.eval input = TypeASTTableIndexed.reader.eval input := by
  rw [P4RawFormulaReader.reader, TypeASTTableIndexed.reader, comp_eval, comp_eval, pair_eval,
    pair_eval, sequence_eval]

#print axioms formulas_eval

end D5.S0.Rewriting.P4ReaderEquivalence
