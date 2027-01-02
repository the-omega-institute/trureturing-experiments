import ReportMask
import ContextWidthCapacity
import GuardFixedSpec
import Batteries.Tactic.OpenPrivate

set_option autoImplicit false
set_option exponentiation.threshold 4096

namespace Roadmap45.ReportRoute

open D5.S0.Rewriting
open P4Radix.LoadCheck (B Hit f s i chain both constHit idHit flagHit)
open P4PreparedEliminationRoot (raw rows Γ marks)
open TypeFieldSequence (pack)
open P4Radix.ImportWord (word)
open GuardBounds (cap subject reportArg)
open private Scalar Scalar.code Scalar.value fst snd lit arg pair comp
  from D5.S0.Rewriting.TypedSKRunCode
open private bitTree initialDigit hypDigit initialBitmap tree_value finishReport finish_value relativeRule
  from TwoRoundReport
open private selectAt from ContextWidthCapacity
open private branch from AtomSingleTest
open private select from UnifiedDispatch
open private positive from D5.S0.Rewriting.TypedSKRunCode
open private getBit numericUpdate from BitmapRoundCode
open private evaln_comp_at evaln_pair_at left_at right_at from GuardBounds
open private arranger from RawTwoRoundReport
open private id_at from LoadedCap

private theorem digit_hit (i : Nat) : Hit cap (hypDigit i) 4 := by
  have full : 4 < cap := by decide +kernel
  unfold hypDigit
  split
  · rename_i present
    apply chain (both (constHit full (show i/3 < cap by unfold cap; omega))
      (constHit full (show 2-i%3 < cap by unfold cap; omega)))
    simp only [pair, lit]
    exact bit_hit (by unfold cap; omega) (by omega) (by omega)
  · exact constHit full (by unfold cap; omega)

private theorem tree_hit (d pos : Nat) : Hit cap (bitTree pos d) 4 := by
  induction d generalizing pos with
  | zero => exact digit_hit pos
  | succ d ih => exact both (ih pos) (ih (pos+2^d))

theorem initial_tree : (Scalar.code (bitTree 0 5)).evaln cap 4 = some (word 5 marks) := by
  have result := tree_hit 5 0
  simp only [Hit, tree_value, Nat.zero_add] at result
  have equal : P4Radix.Digits.block 5 initialDigit = word 5 marks := by decide +kernel
  rw [equal] at result
  exact result

theorem finished
    (convert : (Scalar.code (P4WideNumeral.assemble 5)).evaln cap (word 5 marks) = some marks) :
    (Scalar.code finishReport).evaln cap 4 = some digit := by
  have x : 4 < cap := by decide +kernel
  have argHit : Hit cap arg 4 := idHit x
  have tagged : Hit cap (pair (pair (lit 2) initialBitmap) arg) 4 := by
    refine both (both (constHit x (by decide +kernel)) ?_) argHit
    apply chain (tree_hit 5 0)
    have same : Scalar.value (bitTree 0 5) 4 = word 5 marks := by
      rw [tree_value]
      simp only [Nat.zero_add]
      decide +kernel
    rw [same, Hit, P4WideNumeral.assemble_value _ _ (by decide +kernel)]
    exact convert
  have flag : (Scalar.code positive).evaln cap 4 = some 1 :=
    flagHit (by decide +kernel) (by unfold B; decide)
  have ready := evaln_pair_at _ _ _ _ _ (id_at _ x) (evaln_comp_at _ _ _ _ _ (id_at _ x) flag)
  change (Nat.Partrec.Code.comp
    (select (Scalar.code (pair (pair (lit 2) initialBitmap) arg)) (Scalar.code (lit 0)))
    (.pair .id (.comp (Scalar.code positive) .id))).evaln cap 4 = _
  rw [P4Radix.Checker.Wide.evaln_comp_frame, ready, Option.bind_some,
    selectAt (by unfold B; decide : B 768 4) (by decide : 1 ≤ 1), ite_eq_right one_ne_zero]
  simp only [Hit, pair, lit, arg, id_eq, P4TwoRoundReport.bitmap_is_original,
    P4PreparedEliminationRoot.round_facts.1] at tagged
  exact tagged

theorem table_at_cap
    (fields : P4BoundedOrderedFields.reader.evaln cap raw = some P4OrderedASTTable.observed)
    (asts : P4OrderedASTTable.produce.evaln cap P4OrderedASTTable.observed =
      some (Nat.pair (pack rows) (pack Γ))) :
    P4RawTwoRoundReport.prepare.evaln cap raw = some original := by
  let table := Nat.pair (pack rows) (pack Γ)
  let bundle := Nat.pair table raw
  have inBound : bundle < cap := by decide +kernel
  have head := left_at table raw inBound
  have source := right_at table raw inBound
  have size : table < cap := by decide +kernel
  have formulas := evaln_comp_at _ _ _ _ _ head (left_at (pack rows) (pack Γ) size)
  have context := evaln_comp_at _ _ _ _ _ head (right_at (pack rows) (pack Γ) size)
  have packed : arranger.evaln cap bundle = some original :=
    evaln_pair_at _ _ _ _ _ formulas (evaln_pair_at _ _ _ _ _ context source)
  have parsed : P4RawTwoRoundReport.readTable.evaln cap raw = some table :=
    evaln_comp_at _ _ _ _ _ fields asts
  exact evaln_comp_at _ _ _ _ _ (evaln_pair_at _ _ _ _ _ parsed (id_at _ (by decide +kernel))) packed

#print axioms initial_tree
#print axioms finished
#print axioms table_at_cap
end Roadmap45.ReportRoute
