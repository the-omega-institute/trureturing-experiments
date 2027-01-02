import ClaimCapacity
import Batteries.Tactic.OpenPrivate

set_option autoImplicit false
set_option exponentiation.threshold 4096

namespace Roadmap45.ReportRoute

open D5.S0.Rewriting
open Nat.Partrec (Code)
open P4Radix.LoadCheck (B Hit f s chain both constHit idHit subHit)
open P4PreparedEliminationRoot (A C Γ rows raw)
open TypeFieldSequence (pack)
open TypeFieldAST (ast)
open GuardBounds (cap reportArg)
open private Scalar Scalar.code Scalar.value fst snd arg comp pair lit sub sub_value repeatStep
  from D5.S0.Rewriting.TypedSKRunCode
open private takeReport ordinal row types from PreparedEliminationRoot
open private pickScalar headTag dropOne got dropOne_exact tag_exact from FormulaTableReads
open private evaln_pair_at evaln_comp_at left_at right_at from GuardBounds
open private wideChoose from NormalReadoutBudget
open private id_at from LoadedCap

local notation "V" => P4PreparedEliminationRoot.B
def fields := Nat.pair (pack Γ) 75
def requestArgs := Nat.pair (pack rows) (Nat.pair fields 4)

theorem take_report_at : takeReport.evaln cap reportArg = some requestArgs := by
  let r := Nat.pair (pack Γ) digit
  let t := Nat.pair (pack rows) r
  have same : reportArg = Nat.pair raw t := by decide +kernel
  rw [same]
  have r1 := right_at raw t (by decide +kernel)
  have t0 := left_at (pack rows) r (by decide +kernel)
  have t1 := right_at (pack rows) r (by decide +kernel)
  have r0 := left_at (pack Γ) digit (by decide +kernel)
  have r2 := right_at (pack Γ) digit (by decide +kernel)
  have width := left_at 75 raw.unpair.2 (by decide +kernel)
  have orig := left_at raw t (by decide +kernel)
  have rawEq : raw = Nat.pair 75 raw.unpair.2 := by decide +kernel
  have e : Code.left.evaln cap raw = some 75 := by rw [rawEq]; exact width
  have code : Code.right.evaln cap digit = some 4 := by
    have eq : digit = Nat.pair (Nat.pair 2 P4PreparedEliminationRoot.marks) 4 := by decide +kernel
    rw [eq]
    exact right_at _ _ (by decide +kernel : Nat.pair (Nat.pair 2 P4PreparedEliminationRoot.marks) 4 < cap)
  have tail := evaln_comp_at _ _ _ _ _ r1 t1
  have read := evaln_comp_at _ _ _ _ _ tail r2
  exact evaln_pair_at _ _ _ _ _ (evaln_comp_at _ _ _ _ _ r1 t0)
    (evaln_pair_at _ _ _ _ _
      (evaln_pair_at _ _ _ _ _ (evaln_comp_at _ _ _ _ _ tail r0) (evaln_comp_at _ _ _ _ _ orig e))
      (evaln_comp_at _ _ _ _ _ read code))

private theorem tag_at (a : TypedSK.Ty) (tail : List TypedSK.Ty)
    (size : B 512 (pack (a :: tail))) :
    (Scalar.code headTag).evaln cap (pack (a :: tail)) = some (got (some a)) := by
  have full : pack (a :: tail) < cap := size.trans_le (by decide +kernel)
  have flag : B 512 (Scalar.value fst (pack (a :: tail))) := (Nat.unpair_left_le _).trans_lt size
  have found : Hit cap (comp fst snd) (pack (a :: tail)) :=
    chain (s full) (f ((Nat.unpair_right_le _).trans_lt full))
  have tagged : Hit cap headTag (pack (a :: tail)) :=
    wideChoose (P4Radix.LoadCheck.grow size (by decide)) (by decide) (f full) flag
      (fun _ => both (constHit full (by decide +kernel)) found)
  have result := tag_exact (a :: tail)
  rw [Hit, result] at tagged
  exact tagged

private theorem pick_0 : P4FormulaTableReads.pick.evaln cap (Nat.pair (pack rows) 0) =
    some (got (some A)) := by
  have seed : B 900 (pack rows) := by unfold B; decide +kernel
  have run := loop_at _ 0 cap (2^4095) dropOne seed (by decide) le_rfl (by decide +kernel)
    (fun j h => False.elim (Nat.not_lt_zero _ h)) (fun j h => False.elim (Nat.not_lt_zero _ h))
  have step : (Scalar.code (repeatStep dropOne)).evaln cap (Nat.pair (pack rows) 0) = some (pack rows) := by
    simp only [Hit, repeatStep, Nat.unpair_pair, Function.iterate_zero_apply] at run
    exact run
  exact evaln_comp_at _ _ _ _ _ step (tag_at A [V,C] (by unfold B; decide +kernel))

private theorem pick_1 : P4FormulaTableReads.pick.evaln cap (Nat.pair (pack rows) 1) =
    some (got (some V)) := by
  have seed : B 900 (pack rows) := by unfold B; decide +kernel
  have step : Hit (2^4095) dropOne (pack rows) := by
    have fit : pack rows < 2^4095 := by decide +kernel
    exact chain (s fit) (s ((Nat.unpair_right_le _).trans_lt fit))
  have run := loop_at _ 1 cap (2^4095) dropOne seed (by decide) le_rfl (by decide +kernel)
    (fun j h => by interval_cases j; exact step) (fun j h => by interval_cases j; exact seed)
  have read : (Scalar.code (repeatStep dropOne)).evaln cap (Nat.pair (pack rows) 1) =
      some (pack [V,C]) := by
    simp only [Hit, repeatStep, Nat.unpair_pair, Function.iterate_one, dropOne_exact] at run
    exact run
  exact evaln_comp_at _ _ _ _ _ read (tag_at V [C] (by unfold B; decide +kernel))

private theorem ordinal_at : ordinal.evaln cap requestArgs = some 1 := by
  have right := right_at (pack rows) (Nat.pair fields 4) (by decide +kernel)
  have full : Nat.pair fields 4 < cap := by decide +kernel
  have read : Hit cap (sub snd (lit 3)) (Nat.pair fields 4) :=
    subHit (by decide +kernel) (s full) (constHit full (by decide +kernel))
      (by simp only [snd, Nat.unpair_pair]; decide) (by simp only [lit]; decide)
  simp only [Hit, sub_value, snd, lit, Nat.unpair_pair] at read
  exact evaln_comp_at _ _ _ _ _ right read

private theorem row_at (ix : Code) (j n : Nat)
    (pos : ix.evaln cap requestArgs = some j)
    (picked : P4FormulaTableReads.pick.evaln cap (Nat.pair (pack rows) j) = some (Nat.pair 1 n))
    (fits : Nat.pair 1 n < cap) : (row ix).evaln cap requestArgs = some n := by
  have table := left_at (pack rows) (Nat.pair fields 4) (by decide +kernel)
  have args := evaln_pair_at _ _ _ _ _ table pos
  exact evaln_comp_at _ _ _ _ _ (evaln_comp_at _ _ _ _ _ args picked) (right_at _ _ fits)

theorem types_at_cap : types.evaln cap requestArgs = some (Nat.pair (ast C) (ast V)) := by
  have full : requestArgs < cap := by decide +kernel
  have getB := row_at _ 1 (ast V) ordinal_at pick_1 (by decide +kernel)
  have getA := row_at (Code.const 0) 0 (ast A) (constHit (n:=0) full (by decide +kernel)) pick_0 (by decide +kernel)
  have bothTypes := evaln_pair_at _ _ _ _ _ getB getA
  have fit : Nat.pair (ast V) (ast A) < cap := by decide +kernel
  have arrow := evaln_pair_at _ _ _ _ _ (constHit (n:=1) fit (by decide +kernel)) (id_at _ fit)
  exact evaln_pair_at _ _ _ _ _ (evaln_comp_at _ _ _ _ _ bothTypes arrow) getB

#print axioms take_report_at
#print axioms types_at_cap
end Roadmap45.ReportRoute
