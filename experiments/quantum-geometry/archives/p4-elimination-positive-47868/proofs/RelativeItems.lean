import RelativeChoice
import Batteries.Tactic.OpenPrivate

set_option autoImplicit false
set_option exponentiation.threshold 4096
set_option maxRecDepth 8192
namespace Roadmap45.RelativeRuleBudget

open Nat.Partrec (Code)
open D5.S0.Rewriting
open P4Radix.LoadCheck (B Hit f s i both chain constHit idHit widen)
open GuardBounds (cap)
open private Scalar Scalar.code Scalar.value fst snd comp pair lit arg choose inc repeatStep
  from D5.S0.Rewriting.TypedSKRunCode
open private scan state input item start step position found ready next
  from CompactPriority
open private branch from Branch06
open private evaln_comp_at from GuardBounds

def priorityArgs := elimArgs.unpair.1
def itemArgs (i : Nat) := input priorityArgs i
def itemAnswer (i : Nat) := if i = 1 then 4 else 0
def cursor (i : Nat) := state priorityArgs i (if i < 2 then 0 else 4)
def loopCursor (i : Nat) := cursor (min i 2)

private def innerCap := cap - 3

private theorem inner_enough : IndexedWindow.Bounded.enough (innerCap-1) :=
  (by decide +kernel : 2^2049 ≤ innerCap-1)

private theorem inner_margin : 2^4095 ≤ innerCap := by decide +kernel
private theorem inner_cap_add : innerCap + 3 ≤ cap := by decide +kernel

private theorem step_with_item (j : Nat) (hj : j < 3)
    (run : (Scalar.code item).evaln (innerCap-1) (itemArgs j) = some (itemAnswer j)) :
    Hit innerCap step (cursor j) := by
  let x := cursor j
  let advance := pair fst (pair (comp inc position) (comp item ready))
  have fit : B 1024 x := by
    dsimp only [x]
    interval_cases j <;> unfold B <;> decide +kernel
  have enough : IndexedWindow.Bounded.enough innerCap :=
    inner_enough.trans (Nat.sub_le _ _)
  have flag : B 512 (Scalar.value found x) := by
    simp only [x, cursor, found, comp, snd, state, Nat.unpair_pair]
    unfold B
    split <;> decide
  have root (k : Nat) (fit : x < k) : Hit k ready x ∧ Hit k position x := by
    have xl : Scalar.value fst x < k := (Nat.unpair_left_le _).trans_lt fit
    have xr : Scalar.value snd x < k := (Nat.unpair_right_le _).trans_lt fit
    have pos := chain (s fit) (f xr)
    exact ⟨both (chain (f fit) (f xl)) (both (chain (f fit) (s xl)) pos), pos⟩
  have coord : Scalar.value ready x = itemArgs j := by
    simp only [x, cursor, ready, position, comp, pair, fst, snd, state, input, itemArgs, Nat.unpair_pair]
  have takeIt : Hit (innerCap-1) (comp item ready) x := by
    have low := IndexedWindow.Bounded.big inner_enough fit
    apply chain (root _ low).1
    rw [coord]
    have mem := Code.evaln_sound (show itemAnswer j ∈ (Scalar.code item).evaln (innerCap-1) (itemArgs j) from run)
    rw [Scalar.correct] at mem
    exact run.trans (congrArg some (Part.mem_some_iff.mp mem))
  have y (k : Nat) (fitK : x < k) (body : Hit k (comp item ready) x) : Hit k advance x :=
    both (f fitK) (both (chain (root _ fitK).2
      (i ((Nat.unpair_left_le _).trans_lt ((Nat.unpair_right_le _).trans_lt fitK)))) body)
  have yes := y _ (IndexedWindow.Bounded.big inner_enough fit) takeIt
  have now := y _ (IndexedWindow.Bounded.big enough fit) (widen takeIt (Nat.sub_le _ _))
  have full := IndexedWindow.Bounded.big enough fit
  have test : Hit innerCap found x :=
    chain (s full) (s ((Nat.unpair_right_le _).trans_lt full))
  have av : Scalar.value advance x = state priorityArgs (j+1) (itemAnswer j) := by
    have mem := Code.evaln_sound (show itemAnswer j ∈ (Scalar.code item).evaln (innerCap-1) (itemArgs j) from run)
    rw [Scalar.correct] at mem
    simp only [advance, pair, comp]
    rw [coord, (Part.mem_some_iff.mp mem).symm]
    simp only [x, cursor, fst, snd, position, state, Nat.unpair_pair, inc, comp]
  have b : B 900 (Scalar.value advance x) := by
    rw [av]
    interval_cases j <;> unfold B <;> decide +kernel
  have high : 2^2049 ≤ innerCap := enough
  unfold step
  refine branch high fit test flag now yes ?_ (fun _ => idHit full)
  intro _
  have out : B 1024 (Nat.pair 0 (Scalar.value advance x)) :=
    P4Radix.LoadCheck.grow
      (P4Radix.LoadCheck.bound (p:=500) (by unfold B; decide) (by
        rw [av]; interval_cases j <;> unfold B <;> decide +kernel)) (by decide)
  exact P4Radix.LoadCheck.ok (P4Radix.LoadCheck.bound fit out)
    (by unfold innerCap cap; decide +kernel)

private theorem cursor_next (j : Nat) (hj : j < 3)
    (h : Scalar.value item (itemArgs j) = itemAnswer j) :
    Scalar.value step (cursor j) = cursor (min (j+1) 2) := by
  interval_cases j
  · change Scalar.value step (state priorityArgs 0 0) = cursor 1
    rw [next, show input priorityArgs 0 = itemArgs 0 from rfl, h]
    rfl
  · change Scalar.value step (state priorityArgs 1 0) = cursor 2
    rw [next, show input priorityArgs 1 = itemArgs 1 from rfl, h]
    rfl
  · change Scalar.value step (cursor 2) = cursor 2
    simp only [step, choose, found, cursor, state, comp, snd, Nat.unpair_pair,
      Nat.reduceLT, ite_false, Nat.succ_ne_zero, arg, id_eq]

theorem elim_of_items
    (items : ∀ j < 3, (Scalar.code item).evaln (cap-4) (itemArgs j) = some (itemAnswer j)) :
    P4CompactPriority.selectElim.evaln cap elimArgs = some 4 := by
  have items' (j : Nat) (hj : j < 3) :
      (Scalar.code item).evaln (innerCap-1) (itemArgs j) = some (itemAnswer j) := by
    rw [show innerCap-1 = cap-4 by unfold innerCap; omega]
    exact items j hj
  have states (j : Nat) (hj : j ≤ 3) :
      ((Scalar.value step)^[j]) (cursor 0) = loopCursor j := by
    induction j with
    | zero => rfl
    | succ j ih =>
      have lt : j < 3 := by omega
      have small : min j 2 = j := Nat.min_eq_left (by omega)
      have e := Code.evaln_sound
        (show itemAnswer j ∈ (Scalar.code item).evaln (innerCap-1) (itemArgs j) from items' j lt)
      rw [Scalar.correct] at e
      rw [Function.iterate_succ_apply', ih (by omega), loopCursor, small,
        cursor_next j lt (Part.mem_some_iff.mp e).symm]
      rfl
  have sizes (j : Nat) (hj : j ≤ 3) : B 900 (loopCursor j) := by
    interval_cases j <;> unfold B <;> decide +kernel
  have fit : elimArgs < cap := by decide +kernel
  have ini : Hit cap (pair start snd) elimArgs :=
    both (both (f fit) (both (constHit fit (Nat.two_pow_pos _)) (constHit fit (Nat.two_pow_pos _)))) (s fit)
  have shape : Scalar.value (pair start snd) elimArgs = Nat.pair (cursor 0) 3 := by
    simp only [pair, start, fst, snd, lit, elimArgs, cursor, state, priorityArgs, Nat.unpair_pair,
      Nat.reduceLT, ite_true]
  have loop := ReportRoute.loop_at (cursor 0) 3 cap innerCap step (sizes 0 (by decide))
    (by decide) inner_margin inner_cap_add
    (fun j hj => by rw [states j (by omega), loopCursor, Nat.min_eq_left (by omega)];
                    exact step_with_item j hj (items' j hj))
    (fun j hj => by rw [states j (by omega)]; exact sizes j (by omega))
  have loopOut : (Scalar.code (repeatStep step)).evaln cap (Nat.pair (cursor 0) 3) =
      some (cursor 2) := eval_hit loop (by simp only [repeatStep, Nat.unpair_pair, states 3 (by decide)]; rfl)
  have read : (Scalar.code found).evaln cap (cursor 2) = some 4 := by
    have h : cursor 2 < cap := by decide +kernel
    exact eval_hit (chain (s h) (s ((Nat.unpair_right_le _).trans_lt h))) (by decide +kernel)
  exact evaln_comp_at _ _ _ _ _ (evaln_comp_at _ _ _ _ _ (eval_hit ini shape) loopOut) read

#print axioms elim_of_items
end Roadmap45.RelativeRuleBudget
