import SmallBit
import Batteries.Tactic.OpenPrivate

set_option autoImplicit false
set_option exponentiation.threshold 4096

namespace Roadmap45.ReportRoute

open Nat.Partrec (Code)
open D5.S0.Rewriting
open P4PreparedEliminationRoot (raw rows Γ)
open TypeFieldSequence (pack)
open P4TwoRoundReport (input produce fromWorld)
open GuardBounds (cap)
open private cap_split left_at right_at evaln_pair_at evaln_comp_at from GuardBounds
open private worldArgs worldOf hyp relativeRule finishReport second from TwoRoundReport
open private select negativeAt invertBit once from UnifiedDispatch
open P4Radix.LoadCheck (Hit B constHit idHit chain both s)
open IndexedWindow.Bounded (enough big tinyChoice)
open private Scalar.code Scalar.value fst snd lit arg pair comp choose from D5.S0.Rewriting.TypedSKRunCode
open private bit_value from BitmapRoundCode
open private id_at from LoadedCap
open private wideChoose from NormalReadoutBudget

def original := input rows Γ raw
def rootWorld := Nat.pair (pack rows) 3
def projected := Nat.pair (pack rows) (Nat.pair (Nat.pair (pack Γ) raw.unpair.1) 3)
def digit := 59798117134137131615447479306

private theorem inputs :
    worldArgs.evaln cap original = some projected ∧
    Code.left.evaln cap original = some (pack rows) ∧
    Code.id.evaln cap rootWorld = some rootWorld ∧
    Code.right.evaln cap rootWorld = some 3 := by
  have h : original < cap := by decide +kernel
  have source : Code.left.evaln cap original = some (pack rows) := left_at (pack rows) (Nat.pair (pack Γ) raw) h
  have ctx := right_at (pack rows) (Nat.pair (pack Γ) raw) h
  have smaller : Nat.pair (pack Γ) raw < cap := (Nat.right_le_pair (pack rows) _).trans_lt h
  have getCtx := evaln_comp_at _ _ _ _ _ ctx (left_at (pack Γ) raw smaller)
  have getRaw := evaln_comp_at _ _ _ _ _ ctx (right_at (pack Γ) raw smaller)
  have key : Code.left.evaln cap raw = some raw.unpair.1 := by
    conv_lhs => rw [← Nat.pair_unpair raw]
    exact left_at raw.unpair.1 raw.unpair.2 (by decide +kernel)
  have third : (Code.const 3).evaln cap original = some 3 :=
    constHit (n:=3) h (by decide +kernel)
  have argPair := evaln_pair_at _ _ _ _ _ getCtx (evaln_comp_at _ _ _ _ _ getRaw key)
  exact ⟨evaln_pair_at _ _ _ _ _ source (evaln_pair_at _ _ _ _ _ argPair third),
    source, id_at _ (by decide +kernel), right_at _ _ (by decide +kernel)⟩

private theorem root_flag : (Scalar.code hyp).evaln cap 3 = some 0 := by
  have fit : 3 < cap := by decide +kernel
  have hit : Hit cap hyp 3 := chain (both (idHit fit) (constHit fit (by decide +kernel)))
    (bit_hit (k:=cap) (x:=3) (j:=2) (by decide +kernel) (by decide) (by decide))
  simp only [Hit, hyp, comp, pair, lit, arg, id_eq, bit_value] at hit
  exact hit

private theorem invert : (Scalar.code invertBit).evaln cap (Nat.pair rootWorld 0) = some 1 := by
  have fit : B 2048 (Nat.pair rootWorld 0) := by unfold B; decide +kernel
  have high : Nat.pair rootWorld 0 < cap := by decide +kernel
  have hit : Hit cap invertBit (Nat.pair rootWorld 0) :=
    wideChoose fit le_rfl (s high) (by simp only [snd, Nat.unpair_pair, B]; decide)
      (fun _ => constHit high (by decide +kernel))
  simp only [Hit, invertBit, choose, snd, lit, Nat.unpair_pair, ite_true] at hit
  exact hit

private theorem select_zero (pos neg : Code) :
    (select pos neg).evaln cap (Nat.pair rootWorld 0) = neg.evaln cap rootWorld := by
  let x := Nat.pair rootWorld 0
  have id : Code.id.evaln cap x = some x := id_at _ (by decide +kernel)
  have r : Code.right.evaln cap x = some 0 := right_at _ _ (by decide +kernel)
  have args := evaln_pair_at _ _ _ _ _ id r
  have l := left_at rootWorld 0 (by decide +kernel)
  have enable := evaln_pair_at _ _ _ _ _ l invert
  have run := GuardBounds.guarded_prec_one rootWorld neg (by decide +kernel) (by decide +kernel)
  have caseZero :
      (Code.prec (negativeAt neg) (.comp (.comp pos .left) .left)).evaln cap (Nat.pair x 0) =
        (negativeAt neg).evaln cap x := by
    have outer : Nat.pair x 0 ≤ cap-1 := by decide +kernel
    rw [← cap_split, Code.evaln.eq_8]
    simp [outer, Nat.unpaired, Nat.unpair_pair, cap_split]
  change (select pos neg).evaln cap x = _
  rw [select, P4Radix.Checker.Wide.evaln_comp_frame, args, Option.bind_some, caseZero]
  unfold x
  rw [negativeAt, P4Radix.Checker.Wide.evaln_comp_frame, enable, Option.bind_some, once, run]

theorem original_report_at_cap
    (world : P4FormulaContextMask.projectMask.evaln cap projected = some 3)
    (rule : relativeRule.evaln cap rootWorld = some 4)
    (finish : (Scalar.code finishReport).evaln cap 4 = some digit) :
    produce.evaln cap original = some digit := by
  obtain ⟨inWorld, table, id, right⟩ := inputs
  have mask : worldOf.evaln cap original = some 3 :=
    evaln_comp_at _ _ _ _ _ inWorld world
  have packed : (Code.pair .left worldOf).evaln cap original = some rootWorld :=
    evaln_pair_at _ _ _ _ _ table mask
  have projectedRoot := evaln_comp_at _ _ _ _ _ right root_flag
  have rootPacket := evaln_pair_at _ _ _ _ _ id projectedRoot
  have chosen := select_zero (Code.const (Nat.pair (Nat.pair 1 0) 1)) second
  rw [second, P4Radix.Checker.Wide.evaln_comp_frame, rule, Option.bind_some, finish] at chosen
  exact evaln_comp_at _ _ _ _ _ packed (evaln_comp_at _ _ _ _ _ rootPacket chosen)

#print axioms original_report_at_cap
end Roadmap45.ReportRoute
