import L2Replay

set_option autoImplicit false
set_option exponentiation.threshold 4096

namespace Roadmap45.IndexedWindow.L2

open Nat.Partrec (Code)
open private Scalar Scalar.code repeatStep from D5.S0.Rewriting.TypedSKRunCode

private theorem replay_zero (step : Scalar) (budget seed : Nat)
    (entry : Nat.pair seed 0 < budget) :
    (Scalar.code (repeatStep step)).evaln budget (Nat.pair seed 0) = some seed := by
  cases budget with
  | zero => omega
  | succ k =>
    have entry' : Nat.pair seed 0 ≤ k := by omega
    have seed' : seed ≤ k := (Nat.left_le_pair seed 0).trans entry'
    simp [repeatStep, Code.evaln, Nat.unpaired, Nat.unpair_pair, Code.id,
      Nat.pair_unpair, entry', seed']

private theorem replay_succ (step : Scalar) (k seed i before after : Nat)
    (entry : Nat.pair seed (i+1) < k+1)
    (wrap : Nat.pair seed (Nat.pair i before) < k+1)
    (earlier : (Scalar.code (repeatStep step)).evaln k (Nat.pair seed i) = some before)
    (one : (Scalar.code step).evaln (k+1) before = some after) :
    (Scalar.code (repeatStep step)).evaln (k+1) (Nat.pair seed (i+1)) = some after := by
  have entry' : Nat.pair seed (i+1) ≤ k := by omega
  have wrap' : Nat.pair seed (Nat.pair i before) ≤ k := by omega
  have inner : Nat.pair i before ≤ k := (Nat.right_le_pair seed _).trans wrap'
  simp only [repeatStep] at earlier ⊢
  simp [Code.evaln.eq_8, Code.evaln.eq_7, Code.evaln.eq_5, Nat.unpaired,
    Nat.unpair_pair, entry', wrap', inner, earlier]
  exact one

/-- The recursive argument keeps the seed, decreases the actual evaluator
budget by one, and sends the previous frame to the exact same step code. -/
theorem replay_spine (step : Scalar) (base : Nat) (x : Nat → Nat) (n : Nat)
    (entry : ∀ i ≤ n, Nat.pair (x 0) i < base+i)
    (wrap : ∀ i < n, Nat.pair (x 0) (Nat.pair i (x i)) < base+(i+1))
    (each : ∀ i < n, (Scalar.code step).evaln (base+(i+1)) (x i) = some (x (i+1))) :
    (Scalar.code (repeatStep step)).evaln (base+n) (Nat.pair (x 0) n) = some (x n) := by
  induction n with
  | zero =>
    have fit : Nat.pair (x 0) 0 < base := by simpa only [Nat.add_zero] using entry 0 le_rfl
    simpa only [Nat.add_zero] using replay_zero step base (x 0) fit
  | succ k ih =>
    have earlier := ih
      (fun i hi => entry i (hi.trans (Nat.le_succ k)))
      (fun i hi => wrap i (hi.trans (Nat.lt_succ_self k)))
      (fun i hi => each i (hi.trans (Nat.lt_succ_self k)))
    exact replay_succ step (base+k) (x 0) k (x k) (x (k+1))
      (entry (k+1) le_rfl) (wrap k (Nat.lt_succ_self k)) earlier (each k (Nat.lt_succ_self k))

#print axioms replay_spine
end Roadmap45.IndexedWindow.L2
