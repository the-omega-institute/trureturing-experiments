import EvalLaws
import FirstMark
import Batteries.Tactic.OpenPrivate

set_option autoImplicit false
namespace D5.S0.Rewriting.P4FirstMark

open TypedSK (Ty)
open TypedSKProofSearch (formulas search)
open P4WorldIndices (mask mask_fits numberedRule)
open P4AddressCode (all_rows_read iterate_round_eval frozen_root_decision)
open private numericUpdate describes slotList boundedRounds decideRoot getBit bit_value
  from BitmapRoundCode
open private firstFrom positive_report from FirstMark
open private Scalar Scalar.code Scalar.value Scalar.correct comp pair fst snd
  from D5.S0.Rewriting.TypedSKRunCode
open private input_mem from D5.S0.Rewriting.TypedSKProofSearch
open private deduplicated from WorldIndices

private theorem live_preserved (u : List Ty) (distinct : u.Nodup) (marks pos : Nat)
    (found : marks.testBit pos = true) : (numericUpdate u marks).testBit pos = true := by
  unfold numericUpdate
  rw [all_rows_read u distinct, found]
  rfl

private theorem live_iterates (u : List Ty) (distinct : u.Nodup) (marks pos fuel : Nat)
    (found : marks.testBit pos = true) :
    (((numericUpdate u)^[fuel]) marks).testBit pos = true := by
  induction fuel with
  | zero => exact found
  | succ n ih =>
    rw [Function.iterate_succ_apply']
    exact live_preserved u distinct _ pos ih

private theorem report_iff_final (u : List Ty) (distinct : u.Nodup) (pos fuel marks r : Nat) (unmarked : marks.testBit pos = false) :
    firstFrom u pos fuel marks r ≠ 0 ↔
      (((numericUpdate u)^[fuel]) marks).testBit pos = true := by
  induction fuel generalizing marks r with
  | zero => simp [firstFrom, unmarked]
  | succ n ih =>
    rw [firstFrom, Function.iterate_succ_apply]
    cases got : (numericUpdate u marks).testBit pos with
    | false => simpa only [got, Bool.false_eq_true, ite_false] using ih _ _ got
    | true =>
      simp only [ite_true]
      exact iff_of_true (positive_report _ _) (live_iterates _ distinct _ _ _ got)

/-- The numerical report supplies the first successful round, and a snapshot
identical at every bit to the whole preceding search state. -/
theorem first_snapshot (u : List Ty) (pos fuel marks r : Nat)
    (reported : firstFrom u pos fuel marks r ≠ 0) :
    ∃ before < fuel,
      firstFrom u pos fuel marks r = Nat.pair (r+before+1) (((numericUpdate u)^[before]) marks) ∧
      (((numericUpdate u)^[before+1]) marks).testBit pos = true ∧
      ∀ earlier < before, (((numericUpdate u)^[earlier+1]) marks).testBit pos = false := by
  induction fuel generalizing marks r with
  | zero => exact (reported rfl).elim
  | succ n ih =>
    rw [firstFrom] at reported ⊢
    cases got : (numericUpdate u marks).testBit pos with
    | true =>
      simp only [ite_true]
      refine ⟨0, Nat.zero_lt_succ _, ?_, ?_, ?_⟩
      · simp
      · exact got
      · intro earlier h
        omega
    | false =>
      simp only [got, Bool.false_eq_true, ite_false] at reported ⊢
      obtain ⟨k, room, exactReport, hit, misses⟩ := ih _ _ reported
      refine ⟨k+1, Nat.succ_lt_succ room, ?_, ?_, ?_⟩
      · rw [exactReport, Function.iterate_succ_apply]
        congr 1
        omega
      · rw [show k+1+1 = (k+1).succ from rfl, Function.iterate_succ_apply]
        exact hit
      · intro earlier limit
        cases earlier with
        | zero => exact got
        | succ j =>
          rw [show j+1+1 = (j+1).succ from rfl, Function.iterate_succ_apply]
          exact misses j (by omega)

private theorem root_final_exact (Γ : List Ty) (goal : Ty) :
    let u := formulas Γ goal
    let p := mask u Γ * u.length + u.idxOf goal
    (((numericUpdate u)^[2^u.length*u.length]) 0).testBit p = search Γ goal := by
  intro u p
  have compiled := frozen_root_decision Γ goal
  dsimp only at compiled
  have shape : Scalar.code decideRoot =
      .comp (Scalar.code getBit) (.pair (.comp (Scalar.code boundedRounds) .left) .right) := rfl
  rw [shape] at compiled
  simp only [Roadmap45.EvalLaws.composition, Roadmap45.EvalLaws.pairing, Roadmap45.EvalLaws.firstProjection,
    Roadmap45.EvalLaws.secondProjection, Nat.unpair_pair, iterate_round_eval, Part.bind_some, Part.map_some,
    P4AddressCode.getBit_eval, Part.some_inj] at compiled
  cases final : (((numericUpdate u)^[2^u.length*u.length]) 0).testBit p <;>
    cases value : search Γ goal <;> simp_all [u, p]

/-- With no initial marks, the actual original request reports a first
enablement exactly when the frozen complete proof search succeeds. -/
theorem original_report_iff (Γ : List Ty) (goal : Ty) :
    let u := formulas Γ goal
    let p := mask u Γ * u.length + u.idxOf goal
    firstFrom u p (2^u.length*u.length) 0 0 ≠ 0 ↔ search Γ goal = true := by
  intro u p
  have distinct : u.Nodup := by
    unfold u formulas
    exact deduplicated _
  rw [report_iff_final u distinct p _ 0 0 (Nat.zero_testBit p), root_final_exact Γ goal]

/-- The retained bitmap serves as input for the original rule selector.
Every positive report witnesses an enabled rule at its actual root position. -/
theorem original_report_rule (Γ : List Ty) (goal : Ty)
    (positive : search Γ goal = true) :
    let u := formulas Γ goal
    ∃ before < 2^u.length*u.length, ∃ rule,
      original.eval (TypedSKGoalCodec.encode Γ goal) =
        Part.some (Nat.pair (before+1) (((numericUpdate u)^[before]) 0)) ∧
      numberedRule u (((numericUpdate u)^[before]) 0) (mask u Γ) goal = some rule := by
  intro u
  let p := mask u Γ * u.length + u.idxOf goal
  have distinct : u.Nodup := by
    unfold u formulas
    exact deduplicated _
  obtain ⟨before, room, report, hit, misses⟩ :=
    first_snapshot u p _ 0 0 ((original_report_iff Γ goal).mpr positive)
  let marks := ((numericUpdate u)^[before]) 0
  have wasMissing : marks.testBit p = false := by
    cases before with
    | zero => exact Nat.zero_testBit p
    | succ k => exact misses k (Nat.lt_succ_self _)
  have member : goal ∈ u := input_mem List.mem_cons_self
  have j : u.idxOf goal < u.length := List.idxOf_lt_length_of_mem member
  have inside : p < 2^u.length*u.length := by
    dsimp only [p]
    have base := Nat.mul_le_mul_right u.length (Nat.succ_le_of_lt (mask_fits u Γ))
    rw [Nat.succ_mul] at base
    omega
  have world : p/u.length = mask u Γ := by
    dsimp only [p]
    rw [Nat.mul_comm (mask u Γ), Nat.mul_add_div (Nat.zero_lt_of_lt j), Nat.div_eq_of_lt j, Nat.add_zero]
  have sub : p%u.length = u.idxOf goal := by
    dsimp only [p]
    rw [Nat.mul_comm (mask u Γ), Nat.mul_add_mod, Nat.mod_eq_of_lt j]
  have formula : u[p%u.length]?.getD (.atom 0) = goal := by
    rw [sub, List.getElem?_eq_getElem j, List.getElem_idxOf j]
    rfl
  rw [Function.iterate_succ_apply'] at hit
  change (numericUpdate u marks).testBit p = true at hit
  unfold numericUpdate at hit
  rw [all_rows_read u distinct, wasMissing, Bool.false_or, ite_eq_left inside, world, formula] at hit
  cases h : numberedRule u marks (mask u Γ) goal with
  | none => simp [h] at hit
  | some rule =>
    refine ⟨before, room, rule, ?_, h⟩
    rw [original_first, report, Nat.zero_add]

#print axioms first_snapshot
#print axioms original_report_iff
#print axioms original_report_rule
end D5.S0.Rewriting.P4FirstMark
