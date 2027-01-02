import RelativeJoin

set_option autoImplicit false
set_option exponentiation.threshold 4096
set_option maxRecDepth 8192
namespace Roadmap45.RelativeRuleBudget

open Nat.Partrec (Code)
open D5.S0.Rewriting
open P4PreparedEliminationRoot (rows A C)
open TypeFieldSequence (pack)
open TypeFieldAST (ast)
open GuardBounds (cap)
open P4Radix.LoadCheck (B Hit f s i both chain constHit idHit widen)
open private Scalar Scalar.code Scalar.value fst snd comp pair lit arg repeatStep choose dispatch dispatch_value
  from D5.S0.Rewriting.TypedSKRunCode
open private left_at right_at evaln_pair_at evaln_comp_at from GuardBounds
open private pickScalar headTag dropOne got from FormulaTableReads
open private widthState widthStep listTail length_cons width from FormulaDimensions
open private wideChoose from NormalReadoutBudget
open private prepare finish produce selected selectedBranch goalWidth from ShallowRuleRow

def rowPrepared := Nat.pair table (Nat.pair (got (some A)) 3)
def rowScanArgs := Nat.pair table (Nat.pair (ast A) 3)

private theorem pick_at_cap :
    P4FormulaTableReads.pick.evaln cap (Nat.pair table 0) = some (got (some A)) := by
  have fit : Nat.pair table 0 < cap := by decide +kernel
  have seed : B 900 table := by unfold B; decide +kernel
  have run := ReportRoute.loop_at table 0 cap (2^4095) dropOne seed (by decide) le_rfl
    (by unfold cap; decide +kernel) (fun j h => False.elim (Nat.not_lt_zero _ h))
    (fun j h => False.elim (Nat.not_lt_zero _ h))
  have readTable : (Scalar.code (repeatStep dropOne)).evaln cap (Nat.pair table 0) = some table :=
    eval_hit run (by simp only [repeatStep, Nat.unpair_pair, Function.iterate_zero_apply])
  have tableFit : table < cap := by decide +kernel
  have size : B 2048 table := by unfold B; decide +kernel
  have flag : B 512 (Scalar.value fst table) := by unfold B; decide +kernel
  have readAst : Hit cap (comp fst snd) table := (Read.hit (Read.along Read.left Read.right) tableFit).1
  have tag := both (constHit tableFit (by decide +kernel : 1 < cap)) readAst
  have chosen : Hit cap headTag table := by
    unfold headTag
    exact wideChoose size (by decide +kernel) (f tableFit) flag (fun _ => tag)
  have value : (Scalar.code headTag).evaln cap table = some (got (some A)) := by
    apply eval_hit chosen
    decide +kernel
  exact evaln_comp_at _ _ _ _ _ readTable value

private def stage (j : Nat) : Nat := widthState (rows.drop j) j

private theorem stage_size (j : Nat) (h : j ≤ 3) : B 900 (stage j) := by
  interval_cases j <;> unfold B <;> decide +kernel

private theorem step_value (j : Nat) (h : j < 3) :
    Scalar.value widthStep (stage j) = stage (j+1) := by
  interval_cases j <;> simp only [stage, List.drop_zero] <;> decide +kernel

private theorem steps_value (j : Nat) (h : j ≤ 3) :
    ((Scalar.value widthStep)^[j]) (stage 0) = stage j := by
  induction j with
  | zero => rfl
  | succ j ih => rw [Function.iterate_succ_apply', ih (by omega), step_value j (by omega)]

private theorem width_step_hit (j : Nat) (h : j < 3) : Hit (2^4095) widthStep (stage j) := by
  let k := 2^4095
  let x := stage j
  have size := stage_size j (by omega)
  have fit : B 1024 x := P4Radix.LoadCheck.grow size (by decide)
  have full : x < k := P4Radix.LoadCheck.ok size (by decide +kernel)
  have flag : B 512 (Scalar.value fst x) := by
    dsimp only [x]
    interval_cases j <;> unfold B <;> decide +kernel
  have nonzero : Scalar.value fst x ≠ 0 := by
    dsimp only [x]
    interval_cases j <;> decide +kernel
  have next : Hit k (comp listTail fst) x := by
    apply chain (f full)
    have small : Scalar.value fst x < k := (Nat.unpair_left_le _).trans_lt full
    exact chain (chain (idHit small) (s small)) (s ((Nat.unpair_right_le _).trans_lt small))
  have increment := chain (s full) (i ((Nat.unpair_right_le _).trans_lt full))
  apply ReportRoute.dispatch_at le_rfl fit (f full) flag
  · exact fun no => False.elim (nonzero no)
  · intro yes
    refine ⟨both next increment, ?_⟩
    have eq := step_value j h
    change Scalar.value widthStep x = stage (j+1) at eq
    rw [widthStep, dispatch_value, ite_eq_right yes] at eq
    rw [eq]
    exact stage_size (j+1) (by omega)

theorem width_at_cap : P4FormulaDimensions.formulaWidth.evaln cap (Nat.pair table 3) = some 3 := by
  have fit : Nat.pair table 3 < cap := by decide +kernel
  have base := left_at table 3 fit
  have fuel := right_at table 3 fit
  have zero : Code.zero.evaln cap (Nat.pair table 3) = some 0 := constHit fit (Nat.two_pow_pos _)
  have ready : (Code.pair (.pair .left .zero) .right).evaln cap (Nat.pair table 3) =
      some (Nat.pair (stage 0) 3) :=
    evaln_pair_at _ _ _ _ _ (evaln_pair_at _ _ _ _ _ base zero) fuel
  have loop := ReportRoute.loop_at (stage 0) 3 cap (2^4095) widthStep (stage_size 0 (by decide))
    (by decide) le_rfl (by unfold cap; decide +kernel)
    (fun j h => by rw [steps_value j (by omega)]; exact width_step_hit j h)
    (fun j h => by rw [steps_value j (by omega)]; exact stage_size j (by omega))
  have result : (Scalar.code (repeatStep widthStep)).evaln cap (Nat.pair (stage 0) 3) =
      some (stage 3) := eval_hit loop (by simp only [repeatStep, Nat.unpair_pair, steps_value 3 (by decide)])
  have last : Code.right.evaln cap (stage 3) = some 3 := right_at 0 3 (by decide +kernel)
  exact evaln_comp_at _ _ _ _ _ (evaln_comp_at _ _ _ _ _ ready result) last

theorem row_prepare_at_cap : prepare.evaln cap rowArgs = some rowPrepared := by
  have fit : rowArgs < cap := by decide +kernel
  have inner : Nat.pair table 0 < cap := by decide +kernel
  have left := left_at (Nat.pair table 0) 3 fit
  have right := right_at (Nat.pair table 0) 3 fit
  have read := evaln_comp_at _ _ _ _ _ left (left_at table 0 inner)
  have tag := evaln_comp_at _ _ _ _ _ left pick_at_cap
  have dim := evaln_pair_at _ _ _ _ _ read right
  have count := evaln_comp_at _ _ _ _ _ dim width_at_cap
  exact evaln_pair_at _ _ _ _ _ read (evaln_pair_at _ _ _ _ _ tag count)

theorem row_of_produce
    (scan : (Scalar.code produce).evaln cap rowScanArgs = some rowWire) :
    P4ShallowRuleRow.fromTable.evaln cap rowArgs = some rowWire := by
  have fit : rowPrepared < cap := by decide +kernel
  have flagHit : Hit cap selected rowPrepared := (Read.hit (Read.along Read.left Read.right) fit).1
  have value : Scalar.value selected rowPrepared = 2 := by decide +kernel
  have branchHit : Hit cap selectedBranch rowPrepared :=
    (Read.hit (Read.along Read.right (Read.along Read.left Read.right)) fit).1
  have widthHit : Hit cap goalWidth rowPrepared := (Read.hit (Read.along Read.right Read.right) fit).1
  have ready : (Scalar.code (pair fst (pair selectedBranch goalWidth))).evaln cap rowPrepared =
      some rowScanArgs := eval_hit (both (f fit) (both branchHit widthHit)) (by
    simp only [rowPrepared, rowScanArgs, selectedBranch, selected, goalWidth, pair, comp, fst, snd, got, Nat.unpair_pair])
  have arm : (Scalar.code (comp produce (pair fst (pair selectedBranch goalWidth)))).evaln
      cap rowPrepared = some rowWire := evaln_comp_at _ _ _ _ _ ready scan
  obtain ⟨armHit, armValue⟩ := hit_value_of_eq arm
  have result : Hit cap finish rowPrepared :=
    ReportRoute.dispatch_at (by unfold cap; decide +kernel) (by unfold B; decide +kernel)
      flagHit (by rw [value]; unfold B; decide)
      (fun absent => False.elim (by omega))
      (fun _ => ⟨armHit, by rw [armValue]; unfold B; decide +kernel⟩)
  have done : (Scalar.code finish).evaln cap rowPrepared = some rowWire := eval_hit result (by simp only [finish, dispatch_value, value, Nat.succ_ne_zero, ite_false, armValue])
  exact evaln_comp_at _ _ _ _ _ row_prepare_at_cap done

#print axioms width_at_cap
#print axioms row_prepare_at_cap
#print axioms row_of_produce
end Roadmap45.RelativeRuleBudget
