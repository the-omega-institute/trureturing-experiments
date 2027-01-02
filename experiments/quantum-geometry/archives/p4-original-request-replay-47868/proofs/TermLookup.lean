import ContextRouteV4
import PairBoundaryCode

set_option autoImplicit false
namespace Roadmap45.TermTable

open D5.S0.Rewriting
open TypedSK (Term)
open TypedSKProofSearch (State)
open P4ProofTermAST (term)
open P4Reindex (result)
open Nat.Partrec (Code)
open private lookup from D5.S0.Rewriting.TypedSKProofEvidence
open private equalFlag equalFlag_value from PairBoundaryCode
open private Scalar Scalar.code Scalar.value Scalar.correct arg lit fst snd comp pair
  dispatch dispatch_value repeatStep from D5.S0.Rewriting.TypedSKRunCode

abbrev Table := List (State × Term)

def key (s : State) : Nat :=
  Nat.pair (TypeFieldSequence.pack s.1) (TypeFieldAST.ast s.2)

private theorem key_injective : Function.Injective key := by
  intro a b h
  obtain ⟨ctx, goal⟩ := Nat.pair_eq_pair.mp h
  exact Prod.ext (TypeFieldSequence.pack_injective ctx) (TypeFieldAST.ast_injective goal)

def pack : Table → Nat
  | [] => 0
  | (s, t) :: tail => Nat.pair 1 (Nat.pair (Nat.pair (key s) (term t)) (pack tail))

private def cursor (rows wanted hit : Nat) : Nat := Nat.pair rows (Nat.pair wanted hit)
private def pending : Scalar := fst
private def wanted : Scalar := comp fst snd
private def hit : Scalar := comp snd snd
private def row : Scalar := comp fst (comp snd pending)
private def tail : Scalar := comp snd (comp snd pending)

private def step : Scalar :=
  dispatch hit
    (dispatch pending arg
      (dispatch (comp equalFlag (pair (comp fst row) wanted))
        (pair tail (pair wanted (lit 0)))
        (pair pending (pair wanted (pair (lit 1) (comp snd row))))))
    arg

private theorem empty (needle : Nat) :
    Scalar.value step (cursor 0 needle 0) = cursor 0 needle 0 := by
  simp [step, hit, pending, cursor, comp, snd, fst, dispatch_value, arg]

private theorem retained (p k out : Nat) (found : out ≠ 0) :
    Scalar.value step (cursor p k out) = cursor p k out := by
  simp [step, hit, cursor, comp, snd, dispatch_value, found, arg]

private theorem step_cons (s k : State) (t : Term) (ts : Table) :
    Scalar.value step (cursor (pack ((s,t)::ts)) (key k) 0) =
      if s = k then cursor (pack ((s,t)::ts)) (key k) (result (some t))
      else cursor (pack ts) (key k) 0 := by
  have live : Nat.pair 1 (Nat.pair (Nat.pair (key s) (term t)) (pack ts)) ≠ 0 :=
    fun h => by
      have n := Nat.left_le_pair 1 (Nat.pair (Nat.pair (key s) (term t)) (pack ts))
      omega
  by_cases same : s = k
  · subst k
    simp [step, hit, cursor, pending, row, tail, wanted, pack, dispatch_value, comp, snd, fst,
      live, equalFlag_value, pair, lit, result]
  · have distinct : key s ≠ key k := fun h => same (key_injective h)
    simp [step, hit, cursor, pending, row, tail, wanted, pack, dispatch_value, comp, snd, fst,
      live, equalFlag_value, pair, lit, same, distinct]

private theorem scan (rows : Table) (k : State) (fuel : Nat) (enough : rows.length ≤ fuel) :
    Scalar.value hit ((Scalar.value step)^[fuel] (cursor (pack rows) (key k) 0)) =
      result (lookup rows k) := by
  induction rows generalizing fuel with
  | nil =>
    change Scalar.value hit ((Scalar.value step)^[fuel] (cursor 0 (key k) 0)) = _
    rw [Function.iterate_fixed (empty (key k))]
    simp [cursor, hit, comp, snd, lookup, result]
  | cons entry rows ih =>
    rcases entry with ⟨s,t⟩
    cases fuel with
    | zero => simp at enough
    | succ fuel =>
      have enoughTail : rows.length ≤ fuel := by simpa using enough
      rw [Function.iterate_succ_apply, step_cons]
      by_cases same : s = k
      · have nonzero : result (some t) ≠ 0 := fun h => by
          change Nat.pair 1 (term t) = 0 at h
          have n := Nat.left_le_pair 1 (term t)
          omega
        rw [if_pos same, Function.iterate_fixed (retained _ _ _ nonzero)]
        simp [cursor, hit, comp, snd, lookup, same]
      · rw [if_neg same, ih fuel enoughTail]
        simp [lookup, same]

private def search : Scalar :=
  let table := fst
  let needle := snd
  let initial := pair table (pair needle (lit 0))
  comp hit (comp (repeatStep step) (pair initial table))

private theorem capacity (rows : Table) : rows.length ≤ pack rows := by
  induction rows with
  | nil => rfl
  | cons entry rows ih =>
    rcases entry with ⟨s,t⟩
    let row := Nat.pair (key s) (term t)
    have a := Nat.right_le_pair row (pack rows)
    have b := Nat.add_le_pair 1 (Nat.pair row (pack rows))
    change rows.length + 1 ≤ Nat.pair 1 (Nat.pair row (pack rows))
    omega

def find : Code := Scalar.code search

/-- The original table's first match, including a valid variable at index zero. -/
theorem find_exact (rows : Table) (s : State) :
    find.eval (Nat.pair (pack rows) (key s)) = Part.some (result (lookup rows s)) := by
  rw [find, Scalar.correct, Part.some_inj]
  simp only [search, comp, pair, fst, snd, lit, repeatStep, Nat.unpair_pair]
  exact scan rows s _ (capacity rows)

#print axioms find_exact

end Roadmap45.TermTable
