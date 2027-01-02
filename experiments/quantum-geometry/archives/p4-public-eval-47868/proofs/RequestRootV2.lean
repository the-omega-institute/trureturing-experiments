import EvalLaws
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
open P4WorldIndices (mask)
open Nat.Partrec (Code)
open private cons from TypeFieldSequence
open private withFormulas measure dimensionsArg maskArg originalWidth contextTail from RootAddress
open private Scalar Scalar.code Scalar.correct Scalar.value pair comp fst snd
  from D5.S0.Rewriting.TypedSKRunCode

/-- Keep the original goal and its parsed fields alongside a single ordered
formula table. The two measures read that table and the same width bound. -/
private def packet : Code := .pair Code.id
  (.comp withFormulas (.pair TypeFieldSequenceShell.reader .left))

private def counted : Code := .comp (.pair Code.id (.comp measure .right)) packet

private theorem packet_exact (Γ : List Ty) (a : Ty) :
    packet.eval (encode Γ a) =
      Part.some (Nat.pair (encode Γ a)
        (Nat.pair (pack (formulas Γ a)) (Nat.pair (pack (a :: Γ)) (encode Γ a).unpair.1))) := by
  have bounded := TypeASTTableIndexed.reader_formulas Γ a
  rw [TypeASTTableIndexed.reader, Roadmap45.EvalLaws.composition, Roadmap45.EvalLaws.pairing, TypeFieldSequenceShell.reader_goal,
    Roadmap45.EvalLaws.firstProjection, Part.bind_some, Part.map_some, Part.bind_some] at bounded
  simp only [packet, Roadmap45.EvalLaws.pairing, Code.eval_id, Roadmap45.EvalLaws.composition, Roadmap45.EvalLaws.pairing, TypeFieldSequenceShell.reader_goal,
    Roadmap45.EvalLaws.firstProjection, Part.bind_some, Part.map_some, Part.bind_some, withFormulas, Roadmap45.EvalLaws.pairing, Code.eval_id, bounded]

private theorem counted_exact (Γ : List Ty) (a : Ty) :
    let u := formulas Γ a
    counted.eval (encode Γ a) =
      Part.some (Nat.pair (Nat.pair (encode Γ a)
        (Nat.pair (pack u) (Nat.pair (pack (a :: Γ)) (encode Γ a).unpair.1)))
        (Nat.pair u.length (mask u Γ))) := by
  intro u
  have bounds := P4RootAddress.raw_loop_bounds Γ a
  have shape : (measure : Code) = .pair (.comp P4FormulaDimensions.formulaWidth (Scalar.code dimensionsArg))
      (.comp P4FormulaContextMask.projectMask (Scalar.code maskArg)) := rfl
  simp only [counted, Roadmap45.EvalLaws.composition, packet_exact, Part.bind_some, Roadmap45.EvalLaws.pairing, Code.eval_id,
    Roadmap45.EvalLaws.secondProjection, Nat.unpair_pair, shape, Scalar.correct dimensionsArg, Scalar.correct maskArg]
  simp only [dimensionsArg, maskArg, originalWidth, contextTail, pair, comp, fst, snd,
    Nat.unpair_pair, pack, cons]
  rw [P4FormulaDimensions.formula_width _ _ bounds.2,
    P4FormulaContextMask.project_exact _ _ _ _ bounds.1 bounds.2]
  simp only [Part.bind_some, Part.map_some, u]

private def tablePart : Code := .comp .left (.comp .right .left)
private def fieldsPart : Code := .comp .left (.comp .right (.comp .right .left))
private def computed : Code := .pair (.pair (.comp .left .left) fieldsPart)
  (.pair (.comp fromTable (.pair tablePart (.comp .left .right)))
    (.comp NumericWorld.read (.pair tablePart .right)))

private def finish : Code :=
  .pair (.pair (.comp .left .right)
    (.pair (.comp .right .right) (.comp .left (.comp .right (.comp .right .left)))))
    (.pair (.comp .left .left)
      (.pair (.comp .right .right) (.comp .right (.comp .right (.comp .right .left)))))

def prepared : Code := .comp finish (.comp computed counted)

theorem prepared_exact (Γ : List Ty) (a : Ty) :
    prepared.eval (encode Γ a) = Part.some (TermTable.endpointInput Γ a (trace Γ a)) := by
  simp only [prepared, Roadmap45.EvalLaws.composition, counted_exact, Part.bind_some, computed, Roadmap45.EvalLaws.pairing,
    tablePart, fieldsPart, Roadmap45.EvalLaws.firstProjection, Roadmap45.EvalLaws.secondProjection, Nat.unpair_pair, original_trace,
    NumericWorld.exact_world, P4WorldIndices.decode_mask, Part.map_some, finish,
    TermTable.endpointInput, TermTable.key, pack, cons]

#print axioms prepared_exact
end Roadmap45.Discovery
