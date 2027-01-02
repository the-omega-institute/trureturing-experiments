import DiscoveryV2
import CompactRule
import RuleRowProducer

set_option autoImplicit false
namespace Roadmap45.Discovery
open D5.S0.Rewriting
open TypedSK (Ty)
open TypedSKProofSearch (Entry State Rule project)
open P4WorldIndices (world numberedRule)
open Roadmap45.TermTable (job)
open Roadmap45.NumericJobs (prepare input)
open Nat.Partrec (Code)
open TypeFieldSequence (pack)
open TypeFieldAST (ast)
open P4CompactRowRead (wire)
open private ruleNumber getBit bit_value from BitmapRoundCode
open private request ordered from CompactRule
open private produce produce_value from RuleRowProducer
open private emitJob from NumericJobsV2
open private got pickScalar from FormulaTableReads
open private Scalar Scalar.code Scalar.value Scalar.correct arg lit fst snd comp pair
  dispatch dispatch_value pred sub sub_value from D5.S0.Rewriting.TypedSKRunCode

def slot (u : List Ty) (old n j : Nat) :=
  Nat.pair (Nat.pair (pack u) u.length) (Nat.pair old (Nat.pair n j))
private def f (x : Scalar) := comp fst x
private def s (x : Scalar) := comp snd x
private def table := f fst
private def width := s fst
private def prior := f snd
private def worldId := f (s snd)
private def column := s (s snd)
private def goal := s (comp pickScalar (pair table column))
private def row := comp produce (pair table (pair goal width))
private def address := sub (comp pred width) column
private def rules := comp ordered (pair (pair worldId address) (pair prior row))
private def arguments := pair table (pair width (pair worldId goal))
private def build := dispatch rules (lit 0) (comp emitJob (pair arguments rules))

def emitSlot : Code := Scalar.code build

private theorem joined (a b : Scalar) (n : Nat) :
    Scalar.value (pair a b) n = Nat.pair (Scalar.value a n) (Scalar.value b n) := rfl
private theorem applied (a b : Scalar) (n : Nat) :
    Scalar.value (comp a b) n = Scalar.value a (Scalar.value b n) := rfl

private theorem slot_fields (u : List Ty) (marks n j : Nat) (b : Ty)
    (found : u[j]? = some b) :
    Scalar.value goal (slot u marks n j) = ast b := by
  have read := P4FormulaTableReads.pick_at u j
  rw [P4FormulaTableReads.pick, Scalar.correct, Part.some_inj, found, got] at read
  simp only [goal, s, comp, snd, pair, table, column, f, fst, slot, Nat.unpair_pair, read]

private theorem selected (u : List Ty) (marks n : Nat) (b : Ty)
    (nd : u.Nodup) (closed : ∀ a c, Ty.arr a c ∈ u → a ∈ u)
    (bound : n < 2 ^ u.length) (found : b ∈ u) :
    Scalar.value rules (slot u marks n (u.idxOf b)) = ruleNumber u (numberedRule u marks n b) := by
  have hx : u[u.idxOf b]? = some b := by
    rw [List.getElem?_eq_getElem (List.idxOf_lt_length_of_mem found), List.getElem_idxOf]
  have read := slot_fields u marks n _ b hx
  have rule := P4CompactRule.source_rule u n marks b nd bound found
    (fun a c h => closed a c (h ▸ found))
  rw [P4CompactRule.nextRule, Scalar.correct, Part.some_inj] at rule
  have r : Scalar.value row (slot u marks n (u.idxOf b)) = wire u b := by
    rw [row, applied, joined, joined, read]
    have t : Scalar.value table (slot u marks n (u.idxOf b)) = pack u := by
      simp [table, f, comp, fst, slot]
    have w : Scalar.value width (slot u marks n (u.idxOf b)) = u.length := by
      simp [width, s, comp, fst, snd, slot]
    rw [t,w]
    exact produce_value u b
  have c : Scalar.value worldId (slot u marks n (u.idxOf b)) = n := by
    simp [worldId, f, s, comp, fst, snd, slot]
  have i : Scalar.value address (slot u marks n (u.idxOf b)) = u.length - 1 - u.idxOf b := by
    simp [address, sub_value, pred, width, column, f, s, comp, fst, snd, slot]
  have m : Scalar.value prior (slot u marks n (u.idxOf b)) = marks := by
    simp [prior, f, comp, fst, snd, slot]
  rw [rules, applied, joined, joined, joined, r, m, c, i]
  exact rule

def maybeJob (u : List Ty) (s : State) : Option Rule → Nat
  | none => 0
  | some r => job u (s,r)

theorem emit_exact (u : List Ty) (marks n : Nat) (b : Ty)
    (nd : u.Nodup) (closed : ∀ a c, Ty.arr a c ∈ u → a ∈ u)
    (bound : n < 2 ^ u.length) (found : b ∈ u) :
    emitSlot.eval (slot u marks n (u.idxOf b)) =
      Part.some (maybeJob u (world u n,b) (numberedRule u marks n b)) := by
  have hx : u[u.idxOf b]? = some b := by
    rw [List.getElem?_eq_getElem (List.idxOf_lt_length_of_mem found), List.getElem_idxOf]
  have read := slot_fields u marks n _ b hx
  have select := selected u marks n b nd closed bound found
  rw [emitSlot, Scalar.correct, build, dispatch_value, select]
  cases h : numberedRule u marks n b with
  | none => simp [ruleNumber, lit, maybeJob]
  | some r =>
    have live : ruleNumber u (some r) ≠ 0 := by cases r <;> simp [ruleNumber]
    have ready := numbered_job u marks n b r nd closed bound found h
    rw [prepare, Scalar.correct] at ready
    rw [ite_eq_right live, maybeJob]
    rw [applied, joined, select, h, arguments, joined, joined, joined, read]
    simp only [table, width, worldId, f, s, comp, fst, snd, slot, Nat.unpair_pair]
    exact ready

#print axioms emit_exact
end Roadmap45.Discovery
