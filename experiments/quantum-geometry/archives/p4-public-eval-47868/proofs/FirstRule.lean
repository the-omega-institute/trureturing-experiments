import EvalLaws
import FirstMarkSemantics
import Batteries.Tactic.OpenPrivate

set_option autoImplicit false
namespace D5.S0.Rewriting.P4FirstRule

open Nat.Partrec (Code)
open TypedSK (Ty)
open TypedSKProofSearch (formulas search)
open TypedSKGoalCodec (encode)
open TypeFieldSequence (pack)
open P4WorldIndices (mask mask_fits numberedRule)
open P4RootAddress (goal_index raw_loop_bounds)
open P4FirstMark (locateFirst prepared_first original_report_iff)
open P4FormulaDimensions (formula_width)
open P4FormulaContextMask (project_exact)

open private numericUpdate ruleNumber multiply from BitmapRoundCode
open private card card_value from FormulaDimensions
open private firstFrom data positive_report from FirstMark
open private assemble dimensionsArg originalWidth maskArg contextTail withFormulas from RootAddress
open private decoded shared size stateCount rootPosition from SharedSaturationIngress
open private cons from TypeFieldSequence
open private controls cur state observe observe_exact from SmallSweep
open private formulas_closed input_mem from D5.S0.Rewriting.TypedSKProofSearch
open private deduplicated from WorldIndices
open private Scalar Scalar.code Scalar.value Scalar.correct
  fst snd pair comp lit dispatch dispatch_value
  from D5.S0.Rewriting.TypedSKRunCode

private theorem shared_world (Γ : List Ty) (goal : Ty) :
    shared.eval (encode Γ goal) =
      Part.some (Nat.pair (pack (formulas Γ goal)) (Nat.pair (pack (goal :: Γ)) (encode Γ goal).unpair.1)) := by
  have framed : decoded.eval (encode Γ goal) =
      Part.some (Nat.pair (pack (goal :: Γ)) (encode Γ goal).unpair.1) := by
    simp only [decoded, Roadmap45.EvalLaws.pairing, TypeFieldSequenceShell.reader_goal, Roadmap45.EvalLaws.firstProjection,
      Part.bind_some, Part.map_some]
  have table := TypeASTTableIndexed.reader_formulas Γ goal
  change (Code.comp TypeASTTableIndexed.table decoded).eval (encode Γ goal) = _ at table
  rw [Roadmap45.EvalLaws.composition, framed, Part.bind_some] at table
  simp only [shared, withFormulas, Roadmap45.EvalLaws.composition, Roadmap45.EvalLaws.pairing, framed, table, Code.eval_id,
    Part.bind_some, Part.map_some]

private def measureCode : Code :=
  .pair (.comp P4FormulaDimensions.formulaWidth (Scalar.code dimensionsArg))
    (.comp P4FormulaContextMask.projectMask (Scalar.code maskArg))

private theorem measure_exact (u Γ : List Ty) (goal : Ty) (width : Nat)
    (context : Γ.length ≤ width) (formulae : u.length ≤ width) :
    measureCode.eval (Nat.pair (pack u) (Nat.pair (pack (goal :: Γ)) width)) =
      Part.some (Nat.pair u.length (mask u Γ)) := by
  rw [measureCode, Roadmap45.EvalLaws.pairing, Roadmap45.EvalLaws.composition, Roadmap45.EvalLaws.composition, Scalar.correct dimensionsArg, Scalar.correct maskArg]
  simp only [dimensionsArg, maskArg, originalWidth, contextTail, pair, comp, fst, snd,
    Nat.unpair_pair, Part.bind_some, pack, cons]
  rw [formula_width _ _ formulae, project_exact _ _ _ _ context formulae]
  simp only [Part.bind_some, Part.map_some]

/-- Keep the ordered table and the separate world coordinate. The original
frame is parsed once. The goal has ordinal zero by the table's real order. -/
private def prepare : Code := .comp (.pair .left measureCode) shared

private theorem prepares (Γ : List Ty) (goal : Ty) :
    let u := formulas Γ goal
    prepare.eval (encode Γ goal) = Part.some (Nat.pair (pack u) (Nat.pair u.length (mask u Γ))) := by
  intro u
  have b := raw_loop_bounds Γ goal
  have measured := measure_exact (formulas Γ goal) Γ goal _ b.1 b.2
  simp only [prepare, Roadmap45.EvalLaws.composition, shared_world, Part.bind_some, Roadmap45.EvalLaws.pairing, Roadmap45.EvalLaws.firstProjection,
    Nat.unpair_pair, measured, Part.map_some, u]

private def reportForPacket : Code :=
  .comp locateFirst (.comp data (.pair (.comp (Scalar.code assemble) .right) .left))

private theorem report_exact (Γ : List Ty) (goal : Ty) :
    let u := formulas Γ goal
    reportForPacket.eval (Nat.pair (pack u) (Nat.pair u.length (mask u Γ))) = Part.some
      (firstFrom u (mask u Γ * u.length + u.idxOf goal) (2^u.length*u.length) 0 0) := by
  intro u
  have distinct : u.Nodup := by unfold u formulas; exact deduplicated _
  have domain (a b : Ty) (has : Ty.arr a b ∈ u) : a ∈ u := (formulas_closed Γ goal has).1
  have result := prepared_first u (mask u Γ * u.length + u.idxOf goal) (2^u.length*u.length) distinct domain
  simp only [reportForPacket, Roadmap45.EvalLaws.composition, Roadmap45.EvalLaws.pairing, Roadmap45.EvalLaws.firstProjection, Roadmap45.EvalLaws.secondProjection, Nat.unpair_pair,
    Scalar.correct, Part.bind_some, Part.map_some]
  simp only [assemble, pair, comp, fst, snd, card_value, multiply, Nat.unpair_pair]
  have ix : u.idxOf goal = 0 := goal_index Γ goal
  simp only [data, size, stateCount,
    rootPosition, Roadmap45.EvalLaws.pairing, Roadmap45.EvalLaws.composition, Roadmap45.EvalLaws.firstProjection, Roadmap45.EvalLaws.secondProjection, Nat.unpair_pair,
    Part.bind_some, Part.map_some]
  simpa only [ix, Nat.add_zero] using result

-- Consumer input: (report, (ordered table, (formula count, root world))).
private def consumeSnapshot : Scalar :=
  pair (pair (pair (comp fst snd) (comp fst (comp snd snd))) (comp snd fst))
    (pair (pair (pair (comp snd (comp snd snd)) (lit 0)) (lit 0)) (lit 0))

private def useReport : Scalar := dispatch fst (lit 0) (pair fst (comp observe consumeSnapshot))

private theorem use_exact (u : List Ty) (w r : Nat)
    (positiveWidth : 0 < u.length) (distinct : u.Nodup) (bound : w < 2^u.length)
    (domains : ∀ a b, Ty.arr a b ∈ u → a ∈ u) :
    Scalar.value useReport (Nat.pair r (Nat.pair (pack u) (Nat.pair u.length w))) =
      if r = 0 then 0 else Nat.pair r (ruleNumber u (numberedRule u r.unpair.2 w u[0])) := by
  simp only [useReport, dispatch_value, fst, Nat.unpair_pair, lit, pair, comp]
  split
  · rfl
  · have packet : Scalar.value consumeSnapshot (Nat.pair r (Nat.pair (pack u) (Nat.pair u.length w))) =
        state (controls (pack u) u.length r.unpair.2) (cur w 0 0) 0 := by
      simp only [consumeSnapshot, state, controls, cur, pair, comp, fst, snd, lit, Nat.unpair_pair]
    rw [packet, observe_exact u _ w 0 0 0 positiveWidth distinct bound domains]


/-- Zero means no proof rule became available. A positive result pairs the
first-round report with its actual numeric rule number. -/
def reader : Code := .comp (Scalar.code useReport) (.comp (.pair reportForPacket Code.id) prepare)


theorem negative (Γ : List Ty) (goal : Ty) (absent : search Γ goal = false) :
    reader.eval (encode Γ goal) = Part.some 0 := by
  let u := formulas Γ goal
  have atZero : firstFrom u (mask u Γ * u.length + u.idxOf goal) (2^u.length*u.length) 0 0 = 0 := by
    by_contra no
    have yes := (original_report_iff Γ goal).mp no
    rw [absent] at yes
    contradiction
  simp [reader, Roadmap45.EvalLaws.pairing, prepares, report_exact, atZero, u, Code.eval_id, Part.bind_some,
    Part.map_some, Scalar.correct, useReport, dispatch_value, fst, Nat.unpair_pair, lit]

/-- The shared-ingress executable returns the actual first report paired
with the numeric identifier of the proof rule at its root. -/
theorem positive (Γ : List Ty) (goal : Ty) (found : search Γ goal = true) :
    let u := formulas Γ goal
    ∃ before < 2^u.length*u.length, ∃ rule,
      numberedRule u (((numericUpdate u)^[before]) 0) (mask u Γ) goal = some rule ∧
      reader.eval (encode Γ goal) =
        Part.some (Nat.pair (Nat.pair (before+1) (((numericUpdate u)^[before]) 0))
          (ruleNumber u (some rule))) := by
  intro u
  obtain ⟨before, room, rule, recorded, chosen⟩ := P4FirstMark.original_report_rule Γ goal found
  rw [P4FirstMark.original_first, Part.some_inj] at recorded
  let reported := Nat.pair (before + 1) (((numericUpdate u)^[before]) 0)
  have nonzero : reported ≠ 0 := by
    exact positive_report _ _
  have distinct : u.Nodup := by unfold u formulas; exact deduplicated _
  have root : goal ∈ u := input_mem List.mem_cons_self
  have width : 0 < u.length := by
    have bound := List.idxOf_lt_length_of_mem root
    omega
  have first : u[0] = goal := by
    have read := P4RootAddress.first_formula Γ goal
    change u[0]? = some goal at read
    rw [List.getElem?_eq_getElem width, Option.some.injEq] at read
    exact read
  have domains (a b : Ty) (h : Ty.arr a b ∈ u) : a ∈ u := (formulas_closed Γ goal h).1
  refine ⟨before, room, rule, chosen, ?_⟩
  rw [reader, Roadmap45.EvalLaws.composition, Roadmap45.EvalLaws.composition, prepares, Part.bind_some, Roadmap45.EvalLaws.pairing, report_exact, Code.eval_id,
    Part.bind_some, Part.map_some]
  rw [show firstFrom u (mask u Γ * u.length + u.idxOf goal) (2^u.length*u.length) 0 0 = reported
    from recorded]
  rw [Part.bind_some, Scalar.correct, use_exact u _ _ width distinct (mask_fits u Γ) domains]
  simp only [nonzero, ite_false, reported, Nat.unpair_pair, first]
  change numberedRule u (((numericUpdate u)^[before]) 0) (mask u Γ) goal = some rule at chosen
  rw [chosen]

def preparedReader : Code := .comp (Scalar.code useReport) (.pair reportForPacket Code.id)

#print axioms negative
#print axioms positive
end D5.S0.Rewriting.P4FirstRule
