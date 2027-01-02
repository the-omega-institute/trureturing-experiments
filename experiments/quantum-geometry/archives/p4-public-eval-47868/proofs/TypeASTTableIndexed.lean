import EvalLaws
import TypeFieldSequenceShell
import DynamicFormulaIndex
import D5.S0.Rewriting.TypedSKProofSearch
import Batteries.Tactic.OpenPrivate

set_option autoImplicit false
namespace D5.S0.Rewriting.TypeASTTableIndexed

open Nat.Partrec (Code)
open TypedSK (Ty)
open TypeFieldAST (ast)
open TypeFieldSequence (pack)
open private Scalar Scalar.code Scalar.value Scalar.correct
  arg lit inc fst snd comp pair repeatStep dispatch dispatch_value
  from D5.S0.Rewriting.TypedSKRunCode
open private cons from TypeFieldSequence
open private chain find from DynamicFormulaIndex
open private subformulas from D5.S0.Rewriting.TypedSKProofSearch
open private field typeField contextFields rest_lt_field from D5.S0.Rewriting.TypedSKGoalCodec
open TypedSKCodec (encodeResult putTokens tyTokens)
open private length_putTokens from D5.S0.Rewriting.TypedSKCodec
open TypedSKValueCodec (bitCode)

private def push (value tail : Scalar) : Scalar :=
  pair (lit 1) (pair value tail)

private def head (s : Scalar) : Scalar := comp fst (comp snd s)
private def tail (s : Scalar) : Scalar := comp snd (comp snd s)

private def indexPack (xs : List Ty) : Nat := P4FormulaIndex.pack (xs.map ast)

private def member (query list : Scalar) : Scalar := comp find (pair query list)

private theorem member_zero (query list : Scalar) (input : Nat) (xs : List Ty) (a : Ty)
    (queried : Scalar.value query input = ast a) (listed : Scalar.value list input = indexPack xs) :
    Scalar.value (member query list) input = 0 ↔ a ∉ xs := by
  have actual := P4FormulaIndex.search_first (ast a) (xs.map ast)
  rw [P4FormulaIndex.search, Scalar.correct] at actual
  simp only [member, comp, pair, queried, listed, indexPack, Part.some_inj.mp actual]
  cases h : (xs.map ast).findIdx? (· == ast a) with
  | none =>
    have absent := List.findIdx?_eq_none_iff.mp h
    simp only [Option.map_none, Option.getD_none, eq_self, true_iff]
    intro ha
    have wrong := absent (ast a) (List.mem_map.mpr ⟨a, ha, rfl⟩)
    simp at wrong
  | some i =>
    have witness : ∃ x ∈ xs.map ast, (x == ast a) = true := by
      by_contra denied
      have miss : (xs.map ast).findIdx? (· == ast a) = none := List.findIdx?_eq_none_iff.mpr
        (by intro x hx; exact Bool.eq_false_iff.mpr fun eq => denied ⟨x, hx, eq⟩)
      rw [miss] at h
      contradiction
    obtain ⟨hit, inList, equal⟩ := witness
    have present : a ∈ xs := by
      obtain ⟨y, hy, rfl⟩ := List.mem_map.mp inList
      have : y = a := TypeFieldAST.ast_injective (beq_iff_eq.mp equal)
      simpa [this] using hy
    simp [present]

private def visitState (work seen : List Ty) (budget : Nat) : Nat :=
  Nat.pair (pack work) (Nat.pair (indexPack seen) budget)

private def seen : Scalar := comp fst snd
private def budget : Scalar := comp snd snd
private def top : Scalar := head fst
private def rest : Scalar := tail fst

private def children : Scalar :=
  let inner := comp snd top
  dispatch (comp fst top) rest (push (comp fst inner) (push (comp snd inner) rest))

private def addSeen : Scalar :=
  pair (comp inc (comp fst seen)) (pair top (comp snd seen))

private def visit : Scalar :=
  dispatch fst arg (pair children
    (pair (dispatch (member top seen) addSeen seen) budget))

private def afterRoot (root : Ty) (work : List Ty) : List Ty :=
  match root with
  | .atom _ => work
  | .arr a b => a :: b :: work

private def insert (seen : List Ty) (root : Ty) : List Ty :=
  if root ∈ seen then seen else root :: seen

private theorem visit_empty (seen : List Ty) (budget : Nat) :
    Scalar.value visit (visitState [] seen budget) = visitState [] seen budget := by
  simp [visit, visitState, pack, dispatch_value, fst, arg]

private theorem visit_root (root : Ty) (work acc : List Ty) (bound : Nat) :
    Scalar.value visit (visitState (root :: work) acc bound) =
      visitState (afterRoot root work) (insert acc root) bound := by
  have seen_eq : Scalar.value seen (visitState (root :: work) acc bound) = indexPack acc := by
    simp [seen, visitState, comp, fst, snd]
  have top_eq : Scalar.value top (visitState (root :: work) acc bound) = ast root := by
    simp [top, head, visitState, pack, comp, fst, snd, cons]
  have budget_eq : Scalar.value budget (visitState (root :: work) acc bound) = bound := by
    simp [budget, visitState, comp, snd]
  have flag := member_zero top seen _ acc root top_eq seen_eq
  have child_eq : Scalar.value children (visitState (root :: work) acc bound) =
      pack (afterRoot root work) := by
    cases root <;> simp [children, afterRoot, top, rest, head, tail, push, dispatch_value,
      visitState, comp, fst, snd, pair, lit, pack, cons, ast]
  have nonempty : Scalar.value fst (visitState (root :: work) acc bound) ≠ 0 := by
    simpa [fst, visitState] using TypeFieldSequence.pack_nonempty root work
  simp only [visit, dispatch_value, nonempty, ite_false, pair]
  rw [child_eq, budget_eq]
  by_cases h : root ∈ acc
  · rw [ite_eq_right (fun zero => (flag.mp zero) h)]
    rw [seen_eq]
    simp only [insert, h, ite_true]
    rfl
  · rw [ite_eq_left (flag.mpr h)]
    simp only [addSeen, comp, inc, fst, snd, pair, top_eq, seen_eq, insert, h, ite_false]
    simp only [visitState, indexPack, P4FormulaIndex.pack, chain, List.map_cons, List.length_map,
      List.length_cons, Nat.unpair_pair]

def forest (roots : List Ty) : List Ty := roots.flatMap subformulas

private theorem forest_root (root : Ty) (work : List Ty) :
    forest (root :: work) = root :: forest (afterRoot root work) := by
  cases root <;> simp [forest, subformulas, afterRoot, List.append_assoc]

private def reverseStep : Scalar := pair (comp snd fst) (push (comp fst fst) snd)

private def reverseOut : Scalar :=
  comp snd (comp (repeatStep reverseStep) (pair (pair (comp snd seen) (lit 0)) (comp fst seen)))

private theorem reverse_scan (xs acc : List Ty) :
    (((Scalar.value reverseStep)^[xs.length])
      (Nat.pair (chain (xs.map ast)) (pack acc))).unpair.2 = pack (xs.reverse ++ acc) := by
  induction xs generalizing acc with
  | nil => simp [chain]
  | cons x xs ih =>
    rw [List.length_cons, Function.iterate_succ_apply]
    have step : Scalar.value reverseStep (Nat.pair (chain ((x :: xs).map ast)) (pack acc)) =
        Nat.pair (chain (xs.map ast)) (pack (x :: acc)) := by
      simp [reverseStep, push, chain, comp, fst, snd, pair, lit, pack, cons]
    rw [step, ih (x :: acc)]
    simp [List.reverse_cons, List.append_assoc]

private theorem scan (work already : List Ty) (ticks bound : Nat)
    (enough : (forest work).length ≤ ticks) :
    Scalar.value reverseOut (((Scalar.value visit)^[ticks]) (visitState work already bound)) =
      pack (List.eraseDupsBy.loop (· == ·) (forest work) already) := by
  induction ticks generalizing work already with
  | zero =>
    have empty : forest work = [] := List.length_eq_zero_iff.mp (by omega)
    cases work with
    | nil =>
      simp only [Function.iterate_zero_apply, reverseOut, comp, repeatStep, pair, lit, snd,
        seen, fst, visitState, Nat.unpair_pair, forest, List.flatMap_nil,
        List.eraseDupsBy.loop, indexPack, P4FormulaIndex.pack, List.length_map]
      simpa [pack] using reverse_scan already []
    | cons a work => rw [forest_root] at empty; contradiction
  | succ ticks ih =>
    cases work with
    | nil =>
      rw [Function.iterate_fixed (visit_empty already bound)]
      simp only [reverseOut, comp, repeatStep, pair, lit, snd, seen, fst, visitState,
        Nat.unpair_pair, forest, List.flatMap_nil, List.eraseDupsBy.loop, indexPack,
        P4FormulaIndex.pack, List.length_map]
      simpa [pack] using reverse_scan already []
    | cons root rest =>
      have equation := forest_root root rest
      rw [equation] at enough
      have smaller : (forest (afterRoot root rest)).length ≤ ticks := by
        simpa using enough
      rw [Function.iterate_succ_apply, visit_root _ _ _ _, ih _ _ smaller, equation]
      simp only [List.eraseDupsBy.loop, insert]
      rw [List.any_beq]
      by_cases h : root ∈ already <;> simp [h]

private def collect : Scalar :=
  let start := pair fst (pair (lit 0) snd)
  comp reverseOut (comp (repeatStep visit) (pair start snd))

/-- Given an original ordered AST list and a bound on node occurrences, return
the preorder list after retaining only each formula's first occurrence. -/
def table : Code := Scalar.code collect

theorem table_exact (roots : List Ty) (bound : Nat) (enough : (forest roots).length ≤ bound) :
    table.eval (Nat.pair (pack roots) bound) = Part.some (pack (forest roots).eraseDups) := by
  rw [table, Scalar.correct]
  apply congrArg Part.some
  simp only [collect, comp, repeatStep, pair, lit, fst, snd, Nat.unpair_pair]
  simpa only [show Nat.pair 0 0 = 0 from rfl, visitState, indexPack, P4FormulaIndex.pack, List.map_nil, chain, pack, List.length_nil, Nat.zero_add, List.eraseDups, List.eraseDupsBy]
    using scan roots [] bound bound enough

private theorem token_count (a : Ty) : (subformulas a).length = (tyTokens a).length := by
  induction a <;> simp [subformulas, tyTokens, *]; omega

private theorem type_width (a : Ty) :
    (subformulas a).length ≤ (encodeResult (.accepted a)).length := by
  rw [token_count]
  exact Nat.le_trans (length_putTokens _) (Nat.le_succ _)

private theorem field_width (bits rest : TypedSKCodec.Bits) :
    bits.length + rest.length ≤ (field bits rest).length := by
  induction bits with
  | nil => simp [field]
  | cons b bits ih => simp only [field, List.length_cons]; omega

private theorem context_width (Γ : List Ty) :
    (forest Γ).length ≤ (contextFields Γ).length := by
  induction Γ with
  | nil => simp [forest]
  | cons a Γ ih =>
    have payload := type_width a
    have frame := field_width (encodeResult (.accepted a)) (contextFields Γ)
    change (subformulas a ++ forest Γ).length ≤
      (field (encodeResult (.accepted a)) (contextFields Γ)).length
    simp only [List.length_append]
    omega

/-- Full object composition over the existing request. The original frame
width supplies both finite bounds without an extra external field. -/
def reader : Code := .comp table (.pair TypeFieldSequenceShell.reader .left)

theorem reader_formulas (Γ : List Ty) (goal : Ty) :
    reader.eval (TypedSKGoalCodec.encode Γ goal) =
      Part.some (pack (TypedSKProofSearch.formulas Γ goal)) := by
  rw [reader, Roadmap45.EvalLaws.composition, Roadmap45.EvalLaws.pairing, TypeFieldSequenceShell.reader_goal, Roadmap45.EvalLaws.firstProjection]
  simp only [Part.map_some, Part.bind_some]
  have enough : (forest (goal :: Γ)).length ≤ (TypedSKGoalCodec.encode Γ goal).unpair.1 := by
    have root := type_width goal
    have rest := context_width Γ
    have frame := field_width (encodeResult (.accepted goal)) (contextFields Γ)
    change (subformulas goal ++ forest Γ).length ≤
      (bitCode (field (encodeResult (.accepted goal)) (contextFields Γ))).unpair.1
    simp only [List.length_append, bitCode, Nat.unpair_pair]
    omega
  exact table_exact _ _ enough

#print axioms table_exact
#print axioms reader_formulas

end D5.S0.Rewriting.TypeASTTableIndexed
