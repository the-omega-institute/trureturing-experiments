import HalfWord
import Batteries.Tactic.OpenPrivate

set_option autoImplicit false
set_option exponentiation.threshold 4096

namespace Roadmap45.ReportRoute

open D5.S0.Rewriting
open P4Radix.LoadCheck (B Hit f s chain both constHit bound grow idHit widen)
open IndexedWindow.Bounded (enough big lessHit dispatchWide)
open private Scalar Scalar.value arg fst snd lit comp pair pred dispatch dispatch_value
  from D5.S0.Rewriting.TypedSKRunCode
open private lessFlag lessFlag_value from PairBoundaryCode
open private throughPair throughPair_value original_pred from PairPredecessor
open private projection from BoundedMove

local notation "fuel" => (2^4095)

private theorem choose_at {x : Nat} {test left right : Scalar} (hx : B 1024 x)
    (testHit : Hit fuel test x) (small : B 512 (Scalar.value test x))
    (l : Hit fuel left x) (lw : B 512 (Scalar.value left x))
    (r : Hit fuel right x) (rw : B 512 (Scalar.value right x)) :
    Hit fuel (dispatch test left right) x ∧ B 512 (Scalar.value (dispatch test left right) x) := by
  have enoughK : enough fuel := by unfold enough; decide
  refine ⟨dispatchWide enoughK hx testHit small (fun _ => ⟨l,lw⟩) (fun _ => ⟨r,rw⟩),?_⟩
  rw [dispatch_value]
  split <;> assumption

private theorem component (x : Nat) (hx : x ≤ 22000) :
    x.unpair.1 ≤ 150 ∧ x.unpair.2 ≤ 150 := by
  have order : Nat.pair x.unpair.1 x.unpair.2 ≤ 22000 := by rw [Nat.pair_unpair]; exact hx
  simp only [Nat.pair] at order
  split at order
  · rename_i h
    have small : x.unpair.2 ≤ 150 := by
      by_contra! large
      have more := Nat.mul_le_mul large large
      omega
    exact ⟨by omega,small⟩
  · rename_i h
    have small : x.unpair.1 ≤ 150 := by
      by_contra! large
      have more := Nat.mul_le_mul large large
      omega
    exact ⟨small,by omega⟩

private theorem through_at (decrement : Scalar) (n : Nat) (small : n ≤ 22000)
    (correct : ∀ t, Scalar.value decrement t = t-1)
    (onSmall : ∀ y ≤ 150, Hit fuel decrement y) :
    Hit fuel (throughPair decrement) n := by
  have input : B 1024 n := by unfold B; omega
  have full : n < fuel := by omega
  obtain ⟨a,b⟩ := component n small
  have u : B 256 (Scalar.value fst n) := by simp only [fst, B]; omega
  have v : B 256 (Scalar.value snd n) := by simp only [snd, B]; omega
  have y : B 256 (Scalar.value (comp decrement fst) n) := by
    simp only [comp, correct, fst, B]; omega
  have z : B 256 (Scalar.value (comp decrement snd) n) := by
    simp only [comp, correct, snd, B]; omega
  have r := chain (f full) (onSmall _ a)
  have s' := chain (s full) (onSmall _ b)
  have diag : Hit fuel (comp (pair arg arg) (comp decrement snd)) n :=
    chain s' (both (idHit (grow z (by decide))) (idHit (grow z (by decide))))
  have diagBound : B 512 (Scalar.value (comp (pair arg arg) (comp decrement snd)) n) := by
    simp only [comp, pair, arg, id_eq] at *
    exact bound z z
  have litHit : Hit fuel (lit 0) n := constHit full (by decide)
  have first := choose_at input (f full) (grow u (by decide)) litHit (by simp [lit, B])
    (both r (f full)) (bound y u)
  have smallL := choose_at input (s full) (grow v (by decide)) first.1 first.2
    (both (f full) s') (bound u z)
  have smallR := choose_at input (f full) (grow u (by decide)) diag diagBound
    (both r (s full)) (bound y v)
  have range : B 512 (Scalar.value lessFlag n) := by
    rw [← Nat.pair_unpair n]
    rw [lessFlag_value]
    unfold B
    split <;> decide
  have test : Hit fuel lessFlag n := by
    rw [← Nat.pair_unpair n]
    exact lessHit (by unfold enough; decide) (by omega) (by omega)
  exact (choose_at input test range smallL.1 smallL.2 smallR.1 smallR.2).1

private theorem pred_at (n : Nat) (small : n ≤ 150) : Hit fuel pred n := by
  have room : B 1024 n := by unfold B; omega
  have full : n < fuel := by omega
  have hit := (projection (k:=fuel) (by unfold enough; decide) room arg (idHit full)
    (by simp [arg]; omega)).2
  simp only [Hit, comp, P4Radix.Checker.Wide.evaln_comp_frame, arg, id_eq] at hit
  rw [show Nat.Partrec.Code.id.evaln fuel n = some n from idHit full, Option.bind_some] at hit
  exact hit

theorem fast_at (n : Nat) (small : n ≤ 22000) : Hit fuel P4PairPredecessor.fast n :=
  through_at _ _ small (throughPair_value _ original_pred)
    (fun x hx => through_at _ x (by omega) original_pred pred_at)

#print axioms fast_at
end Roadmap45.ReportRoute
