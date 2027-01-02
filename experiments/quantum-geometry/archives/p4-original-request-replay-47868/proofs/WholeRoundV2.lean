import RoundFolding
import FormulaDimensions

set_option autoImplicit false
namespace Roadmap45.Discovery

open D5.S0.Rewriting
open TypedSK (Ty)
open TypedSKProofSearch (Entry State Rule)
open P4WorldIndices (world numberedRule markedStates)
open Roadmap45.TermTable (job queue key)
open Nat.Partrec (Code)
open TypeFieldSequence (pack)
open private state step discovered stateJobs store from RoundJobsV3
open private next from RoundFolding
open private states state_count marked rule? sift from D5.S0.Rewriting.TypedSKProofSearch
open private card card_value from FormulaDimensions
open private Scalar Scalar.code Scalar.value Scalar.correct arg lit fst snd comp pair inc
  dispatch dispatch_value repeatStep from D5.S0.Rewriting.TypedSKRunCode

private theorem fold_range (u : List Ty) (old : List Entry) (nd : u.Nodup)
    (closed : ∀ a c, Ty.arr a c ∈ u → a ∈ u)
    (inTable : ∀ e ∈ old, e.1.2 ∈ u)
    (start count jobs : Nat) (limit : start + count ≤ (states u).length) :
    (Scalar.value step)^[count] (state u (markedStates u old) start jobs) =
      state u (markedStates u old) (start+count)
        ((List.range' start count).foldl (fun acc i => store u acc (stateJobs u old i)) jobs) := by
  induction count generalizing start jobs with
  | zero => simp
  | succ count ih =>
    have present : start < (states u).length := by omega
    have inside : start + 1 + count ≤ (states u).length := by omega
    rw [Function.iterate_succ_apply, next u old nd closed inTable ⟨start,present⟩,
      ih _ _ inside]
    simp only [List.range'_succ, List.foldl_cons, Nat.add_assoc, Nat.add_comm 1 count]

private def newEntries (u : List Ty) (old : List Entry) :=
  (states u).filterMap (discovered u old)

private theorem filter_store (u : List Ty) (old : List Entry) (indices : List Nat) (jobs : Nat) :
    indices.foldl (fun acc i => store u acc (stateJobs u old i)) jobs =
      (indices.filterMap (stateJobs u old)).foldl
        (fun acc e => Nat.pair (Nat.pair 1 (job u e)) acc) jobs := by
  induction indices generalizing jobs with
  | nil => rfl
  | cons i is ih =>
    rw [List.foldl_cons, ih, List.filterMap_cons]
    cases stateJobs u old i <;> rfl

private theorem index_order (xs : List State) :
    (List.range xs.length).filterMap (fun i => xs[i]?) = xs := by
  induction xs with
  | nil => rfl
  | cons x xs ih =>
    rw [List.length_cons, List.range_succ_eq_map, List.filterMap_cons, List.filterMap_map]
    change x :: (List.range xs.length).filterMap (fun i => xs[i]?) = x :: xs
    rw [ih]

private theorem folded (u : List Ty) (old : List Entry) :
    (List.range (states u).length).filterMap (stateJobs u old) = newEntries u old := by
  have h := congrArg (List.filterMap (discovered u old)) (index_order (states u))
  rw [List.filterMap_filterMap] at h
  exact h

private def start : Scalar := pair fst (pair (lit 0) snd)
private def trials : Scalar := comp card (comp snd (comp fst fst))
private def round : Scalar := comp (comp snd snd)
  (comp (repeatStep step) (pair start trials))

def singleRound : Code := Scalar.code round

def roundInput (u : List Ty) (marks jobs : Nat) : Nat :=
  Nat.pair (Nat.pair (Nat.pair (pack u) u.length) marks) jobs

theorem round_exact (u : List Ty) (old : List Entry) (nd : u.Nodup)
    (closed : ∀ a c, Ty.arr a c ∈ u → a ∈ u)
    (inTable : ∀ e ∈ old, e.1.2 ∈ u) :
    singleRound.eval (roundInput u (markedStates u old) 0) =
      Part.some (queue u (newEntries u old)) := by
  let x := roundInput u (markedStates u old) 0
  have n : Scalar.value trials x = (states u).length := by
    simp only [trials, comp, fst, snd, x, roundInput, Nat.unpair_pair, card_value, state_count]
  have s : Scalar.value start x = state u (markedStates u old) 0 0 := by
    simp only [start, pair, fst, snd, lit, x, roundInput, Nat.unpair_pair, state]
  rw [singleRound, Scalar.correct]
  change Part.some (Scalar.value round x) = _
  simp only [round, comp, repeatStep, pair, s, n, Nat.unpair_pair, snd]
  rw [fold_range u old nd closed inTable 0 _ _ (by simp), ← List.range_eq_range',
    filter_store, folded, state, Nat.unpair_pair, Nat.unpair_pair]
  rfl

#print axioms round_exact
end Roadmap45.Discovery
