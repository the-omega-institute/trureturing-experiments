import CompactPremise
import Batteries.Tactic.OpenPrivate

set_option autoImplicit false
namespace D5.S0.Rewriting.P4CompactPriority

open Nat.Partrec (Code)
open TypedSK (Ty)
open P4CompactRowRead (wire)
open P4CompactPremise (readThenCheck matches_source)
open P4FactoredRules (source_elimination)
open private hit from CompactPremise
open private select from CompactRowRead
open P4PairPredecessor (fast)
open private Choice Choice.article choiceRow enable from BitmapRoundCode
open private Scalar Scalar.code Scalar.value Scalar.correct arg lit inc fst snd comp pair choose
  repeatStep from D5.S0.Rewriting.TypedSKRunCode

private def parameters (old base encoded : Nat) : Nat := Nat.pair (Nat.pair old base) encoded
private def state (inputs position found : Nat) : Nat := Nat.pair inputs (Nat.pair position found)
private def input (inputs i : Nat) : Nat := Nat.pair inputs.unpair.1 (Nat.pair inputs.unpair.2 i)

private def column : Scalar := comp fast
  (comp select (pair (comp fst snd) (comp (comp inc inc) (comp snd snd))))

private def item : Scalar := comp hit (pair fst (pair (comp snd snd) column))

private theorem item_exact (x : Nat) : (Scalar.code item).eval x = readThenCheck.eval x := rfl

private def position : Scalar := comp fst snd
private def found : Scalar := comp snd snd
private def ready : Scalar := pair (comp fst fst) (pair (comp snd fst) position)
private def step : Scalar :=
  choose found (pair fst (pair (comp inc position) (comp item ready))) arg

private theorem settled (inputs i old count : Nat) (hit : old ≠ 0) :
    (Scalar.value step)^[count] (state inputs i old) = state inputs i old := by
  induction count with
  | zero => rfl
  | succ n ih =>
    rw [Function.iterate_succ_apply', ih]
    simp [step, choose, found, state, comp, snd, arg, hit]

private theorem next (inputs i : Nat) :
    Scalar.value step (state inputs i 0) = state inputs (i+1) (Scalar.value item (input inputs i)) := by
  simp [step, choose, state, found, comp, snd, fst, pair, ready, position, inc, input]

private theorem trace (inputs i : Nat) (checked : List Nat)
    (live : ∀ k : Fin checked.length, Scalar.value item (input inputs (i + k.val)) = checked.get k) :
    Scalar.value found (((Scalar.value step)^[checked.length]) (state inputs i 0)) =
      (checked.find? (· != 0)).getD 0 := by
  induction checked generalizing i with
  | nil => simp [found, state, comp, snd]
  | cons x xs ih =>
    have itemHead := live 0
    simp only [Fin.val_zero, Nat.add_zero, List.get_cons_zero] at itemHead
    rw [List.length_cons, Function.iterate_succ_apply, next, itemHead, List.find?_cons]
    by_cases first : x = 0
    · simp only [first, bne_self_eq_false]
      apply ih (i+1)
      intro k
      have h := live k.succ
      change Scalar.value item (input inputs (i + (k.val+1))) = xs.get k at h
      simpa only [Nat.add_assoc, Nat.add_comm 1 k.val] using h
    · have picked : (x != 0) = true := by simpa using first
      rw [picked]
      rw [settled _ _ _ _ first]
      simp [found, state, comp, snd]

private def start : Scalar := pair fst (pair (lit 0) (lit 0))
private def scan : Scalar := comp found (comp (repeatStep step) (pair start snd))

/-- Input pairs the old marks and cached world base with the packed row
and the number of domain columns. A positive code selects the first
enabled elimination in original formula order. -/
def selectElim : Code := Scalar.code scan

private def result (old : Nat) (c : Choice) : Nat := if enable old c then Choice.article c else 0

theorem elimination (u : List Ty) (w : Nat) (target : Ty) (old : Nat)
    (distinct : u.Nodup) :
    selectElim.eval (Nat.pair (parameters old (w*u.length) (wire u target)) u.length) =
      Part.some ((((u.map (fun domain => result old (choiceRow u w target domain))).find? (· != 0))).getD 0) := by
  rw [selectElim, Scalar.correct]
  simp only [scan, comp, repeatStep, pair, start, fst, snd, lit, Nat.unpair_pair]
  let xs := u.map (fun domain => result old (choiceRow u w target domain))
  have count : xs.length = u.length := by simp [xs]
  have first := trace (parameters old (w*u.length) (wire u target)) 0 xs (by
    intro k
    let ordinal : Fin u.length := ⟨k.val, count ▸ k.isLt⟩
    rw [Nat.zero_add]
    apply Part.some_inj.mp
    rw [← Scalar.correct item, item_exact]
    have form : input (parameters old (w*u.length) (wire u target)) k.val =
        Nat.pair (Nat.pair old (w*u.length)) (Nat.pair (wire u target) ordinal.val) := by
      simp only [input, parameters, Nat.unpair_pair, ordinal]
    rw [form]
    rw [matches_source]
    have original := source_elimination u w target (u.get ordinal) (List.get_mem u ordinal)
    have atIndex : u.idxOf (u.get ordinal) = ordinal.val := by
      apply distinct.idxOf_getElem
    rw [atIndex] at original
    rw [original]
    change Part.some (result old (choiceRow u w target (u.get ordinal))) = Part.some (xs.get k)
    congr 1
    change _ = (u.map (fun domain => result old (choiceRow u w target domain)))[k.val]
    rw [List.getElem_map]
    rfl)
  rw [count] at first
  exact congrArg Part.some first

#print axioms trace
end D5.S0.Rewriting.P4CompactPriority
