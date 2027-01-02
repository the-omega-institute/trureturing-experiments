import TraceDriverV3
import RootAddress

set_option autoImplicit false
namespace Roadmap45.Discovery

open D5.S0.Rewriting
open TypedSK (Ty)
open TypedSKProofSearch (formulas trace project)
open TypedSKGoalCodec (encode)
open TypeFieldSequence (pack)
open TypeFieldAST (ast)
open P4WorldIndices (mask world)
open Nat.Partrec (Code)
open private cons from TypeFieldSequence
open private maskArg originalWidth contextTail from RootAddress
open private comp_eval pair_eval left_eval right_eval Scalar Scalar.code Scalar.correct Scalar.value pair comp fst snd
  from D5.S0.Rewriting.TypedSKRunCode

private def readPair : Code := .pair P4RawFormulaReader.reader
  (.pair TypeFieldSequenceShell.reader .left)
private def readMask : Code := .comp P4FormulaContextMask.projectMask
  (.comp (Scalar.code maskArg) readPair)
private def numericalWorld : Code := .comp NumericWorld.read
  (.pair P4RawFormulaReader.reader (.pair (.comp .left P4FormulaDimensions.dimensions) readMask))
private def sourceGoal : Code := .comp (.comp .left .right) TypeFieldSequenceShell.reader
private def context : Code := .comp (.comp .right .right) TypeFieldSequenceShell.reader

private theorem mask_exact (Γ : List Ty) (a : Ty) :
    readMask.eval (encode Γ a) = Part.some (mask (formulas Γ a) Γ) := by
  have bounds := P4RootAddress.raw_loop_bounds Γ a
  rw [readMask, comp_eval, comp_eval, readPair, pair_eval, pair_eval,
    P4RawFormulaReader.reader_formulas, TypeFieldSequenceShell.reader_goal, left_eval,
    Part.bind_some, Part.bind_some, Part.map_some, Part.map_some, Part.bind_some, Scalar.correct, Part.bind_some]
  have shape : Scalar.value maskArg
      (Nat.pair (pack (formulas Γ a)) (Nat.pair (pack (a :: Γ)) (encode Γ a).unpair.1)) =
        Nat.pair (pack (formulas Γ a)) (Nat.pair (Nat.pair (pack Γ) (encode Γ a).unpair.1)
          (encode Γ a).unpair.1) := by
    simp [maskArg, originalWidth, contextTail, pair, comp, fst, snd, pack, cons]
  rw [shape]
  exact P4FormulaContextMask.project_exact _ _ _ _ bounds.1 bounds.2

theorem project_exact (Γ : List Ty) (a : Ty) :
    numericalWorld.eval (encode Γ a) = Part.some (pack (project (formulas Γ a) Γ)) := by
  simp only [numericalWorld, comp_eval, pair_eval, P4RawFormulaReader.reader_formulas,
    P4FormulaDimensions.original_dimensions, mask_exact, Part.bind_some, Part.map_some,
    left_eval, Nat.unpair_pair, NumericWorld.exact_world, P4WorldIndices.decode_mask]

private theorem target_exact (Γ : List Ty) (a : Ty) :
    sourceGoal.eval (encode Γ a) = Part.some (ast a) := by
  simp only [sourceGoal, comp_eval, TypeFieldSequenceShell.reader_goal, Part.bind_some,
    left_eval, right_eval, pack, cons, Nat.unpair_pair]

private theorem context_exact (Γ : List Ty) (a : Ty) :
    context.eval (encode Γ a) = Part.some (pack Γ) := by
  simp only [context, comp_eval, TypeFieldSequenceShell.reader_goal, Part.bind_some,
    right_eval, pack, cons, Nat.unpair_pair]

def prepared : Code := .pair (.pair fromRequest (.pair numericalWorld sourceGoal))
  (.pair Code.id (.pair numericalWorld context))

theorem prepared_exact (Γ : List Ty) (a : Ty) :
    prepared.eval (encode Γ a) = Part.some (TermTable.endpointInput Γ a (trace Γ a)) := by
  simp only [prepared, pair_eval, original_trace, project_exact, target_exact, context_exact,
    Code.eval_id, Part.bind_some, Part.map_some, TermTable.endpointInput, TermTable.key]

#print axioms prepared_exact
end Roadmap45.Discovery
