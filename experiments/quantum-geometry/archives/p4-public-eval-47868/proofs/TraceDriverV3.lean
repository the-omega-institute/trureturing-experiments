import EvalLaws
import BitmapOutputV3
import FormulaDimensions

set_option autoImplicit false
namespace Roadmap45.Discovery

open D5.S0.Rewriting
open TypedSK (Ty)
open TypedSKProofSearch (Entry State Rule formulas trace)
open P4WorldIndices (markedStates)
open Roadmap45.TermTable (queue)
open Nat.Partrec (Code)
open TypeFieldSequence (pack)
open private states state_count state_formula marked marked_iff marked_append rule? sift sift_mem discard
  saturate formulas_closed from D5.S0.Rewriting.TypedSKProofSearch
open private deduplicated from WorldIndices
open private markedStates_outside from BitmapRoundCode
open private discovered from RoundJobsV3
open private card card_value from FormulaDimensions
open private Scalar.code Scalar.correct from D5.S0.Rewriting.TypedSKRunCode
open private newEntries from WholeRoundV2

private def pending (u : List Ty) (old : List Entry) := (states u).filter (fun s => !marked old s)

private theorem fresh_eq (u : List Ty) (old : List Entry) :
    newEntries u old = sift u old (pending u old) := by
  unfold newEntries sift pending
  rw [List.filterMap_filter]
  apply List.filterMap_congr
  intro s _
  cases h : marked old s <;> simp [discovered,h]

private theorem keep (u : List Ty) (old fresh : List Entry) :
    discard fresh (pending u old) = pending u (fresh ++ old) := by
  unfold pending
  change ((states u).filter (fun s => !marked old s)).filter (fun s => !marked fresh s) = _
  rw [List.filter_filter]
  apply List.filter_congr
  intro s _
  have mark : marked (fresh ++ old) s = (marked fresh s || marked old s) := by
    simp [marked, List.any_append]
  rw [mark]
  cases marked fresh s <;> cases marked old s <;> rfl

private def marks : Code := .comp .left .right
private def jobs : Code := .comp .right .right
private def header : Code := .left
private def freshQueue : Code := .comp singleRound
  (.pair (.pair header marks) .zero)
private def updated : Code := .comp bitmap (.pair header marks)
private def appendJobs : Code := .comp concatenate (.pair jobs freshQueue)
private def nextRound : Code := .pair header (.pair updated appendJobs)

private def state (u : List Ty) (es : List Entry) : Nat :=
  Nat.pair (Nat.pair (pack u) u.length) (Nat.pair (markedStates u es) (queue u es))

private theorem next_exact (u : List Ty) (es : List Entry) (nd : u.Nodup)
    (closed : ∀ a b, Ty.arr a b ∈ u → a ∈ u) (members : ∀ e ∈ es, e.1.2 ∈ u) :
    nextRound.eval (state u es) = Part.some (state u (newEntries u es ++ es)) := by
  simp only [nextRound, Roadmap45.EvalLaws.composition, Roadmap45.EvalLaws.pairing, header, marks, jobs, state, Roadmap45.EvalLaws.firstProjection,
    Roadmap45.EvalLaws.secondProjection, Nat.unpair_pair, Part.bind_some, Part.map_some, updated, appendJobs, freshQueue,
    Roadmap45.EvalLaws.zeroValue, bitmap_exact u es nd closed members]
  have fresh := round_exact u es nd closed members
  unfold roundInput at fresh
  rw [fresh, Part.map_some, Part.bind_some, concatenate_exact, Part.map_some, Part.map_some]

private def iterate : Code := .prec Code.id (.comp nextRound (.comp .right .right))

private theorem loop (u : List Ty) (es : List Entry) (nd : u.Nodup)
    (closed : ∀ a b, Ty.arr a b ∈ u → a ∈ u) (members : ∀ e ∈ es, e.1.2 ∈ u)
    (fuel : Nat) :
    iterate.eval (Nat.pair (state u es) fuel) =
      Part.some (state u (saturate u fuel (pending u es) es)) := by
  have natCode (v n : Nat) :
      iterate.eval (Nat.pair v (n+1)) =
        (iterate.eval (Nat.pair v n)).bind (fun value => nextRound.eval value) := by
    rw [iterate, Code.eval_prec_succ, Part.bind_eq_bind]
    congr 1
    funext m
    simp [Part.bind_some, Nat.unpair_pair]
  induction fuel generalizing es with
  | zero => simp [iterate, Code.eval_prec_zero, Code.eval_id, saturate]
  | succ n ih =>
    have first := next_exact u es nd closed members
    have rest : ∀ e ∈ newEntries u es ++ es, e.1.2 ∈ u := by
      intro e he
      rcases List.mem_append.mp he with ha | hb
      · rw [fresh_eq] at ha
        exact state_formula (List.mem_filter.mp (sift_mem ha).1).1
      · exact members e hb
    have commute (k : Nat) :
        iterate.eval (Nat.pair (state u es) (k+1)) =
        ((nextRound.eval (state u es)).bind fun ans =>
          iterate.eval (Nat.pair ans k)) := by
      induction k with
      | zero =>
        rw [natCode, iterate, Code.eval_prec_zero, Code.eval_id, Part.bind_some, first,
          Part.bind_some, Code.eval_prec_zero, Code.eval_id]
      | succ k ik =>
        rw [natCode, ik, first, Part.bind_some, Part.bind_some, natCode]
    rw [commute n, first, Part.bind_some, ih _ rest, saturate]
    have eq := fresh_eq u es
    cases found : sift u es (pending u es) with
    | nil =>
      rw [eq, found, List.nil_append]
      have same (k : Nat) : saturate u k (pending u es) es = es := by
        cases k with
        | zero => rfl
        | succ k => rw [saturate, found]
      rw [same]
    | cons e fresh =>
      rw [eq, found]
      simp only [keep]

private theorem emptyMarks (u : List Ty) : markedStates u [] = 0 := by
  apply Nat.eq_of_testBit_eq
  intro p
  by_cases h : p < (states u).length
  · let i : Fin (states u).length := ⟨p,h⟩
    rw [show p = i.val from rfl, P4WorldIndices.markedStates_reads]
    simp [marked]
  · rw [markedStates_outside _ _ _ (Nat.le_of_not_gt h), Nat.zero_testBit]

private def assembled : Code := .pair (.pair .left .right) (.pair .zero .zero)
private def traceArgs : Code := .pair assembled (.comp (Scalar.code card) .right)

def fromTable : Code := .comp jobs (.comp iterate traceArgs)

theorem original_trace (Γ : List Ty) (a : Ty) :
    fromTable.eval (Nat.pair (pack (formulas Γ a)) (formulas Γ a).length) =
      Part.some (queue (formulas Γ a) (trace Γ a)) := by
  let u := formulas Γ a
  have fresh : pending u [] = states u := by
    simp [pending, marked]
  have unique : u.Nodup := by unfold u formulas; exact deduplicated _
  have closed : ∀ x y, Ty.arr x y ∈ u → x ∈ u := fun x y h =>
    (formulas_closed Γ a h).1
  have argsExact : traceArgs.eval (Nat.pair (pack u) u.length) =
      Part.some (Nat.pair (state u []) (2 ^ u.length * u.length)) := by
    rw [traceArgs, Roadmap45.EvalLaws.pairing, Roadmap45.EvalLaws.composition, Roadmap45.EvalLaws.secondProjection, Part.bind_some, Scalar.correct, card_value]
    simp only [assembled, Roadmap45.EvalLaws.pairing, Part.bind_some, Part.map_some, Roadmap45.EvalLaws.firstProjection, Roadmap45.EvalLaws.secondProjection,
      Nat.unpair_pair, Roadmap45.EvalLaws.zeroValue, state, emptyMarks, queue, List.foldl_nil]
  rw [fromTable, Roadmap45.EvalLaws.composition, Roadmap45.EvalLaws.composition, argsExact, Part.bind_some,
    loop u [] unique closed (by simp), Part.bind_some, fresh]
  simp only [jobs, Roadmap45.EvalLaws.composition, Roadmap45.EvalLaws.secondProjection, state, Part.bind_some, Nat.unpair_pair, trace, u]

#print axioms original_trace
end Roadmap45.Discovery
