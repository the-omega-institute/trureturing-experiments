import RelativeBudget
import PairDecrement
import Batteries.Tactic.OpenPrivate

set_option autoImplicit false
set_option exponentiation.threshold 4096
set_option maxRecDepth 8192
namespace Roadmap45.RelativeRuleBudget

open Nat.Partrec (Code)
open D5.S0.Rewriting
open GuardBounds (cap)
open P4Radix.LoadCheck (B Hit f s i both chain constHit idHit widen bound grow)
open private Scalar Scalar.code Scalar.value fst snd arg comp pair lit inc add add_value
  repeatStep choose dispatch dispatch_value sub sub_value divide divideStep divide_value
  from D5.S0.Rewriting.TypedSKRunCode
open private addBounded from ObservationHit
open private branch from Branch06

theorem pred_exact (n : Nat) (small : n ≤ 22000) {k : Nat} (fuel : 2^4095 ≤ k) :
    P4PairPredecessor.code.evaln k n = some (n-1) := by
  have h := widen (ReportRoute.fast_at n small) fuel
  simp only [Hit, P4PairPredecessor.fast_value] at h
  exact h

theorem pred_one : P4PairPredecessor.code.evaln cap 1 = some 0 :=
  pred_exact 1 (by decide) (by decide +kernel)

theorem choose_small {k x : Nat} {p a b : Scalar} (fuel : 2^2049 < k)
    (room : B 1024 x) (test : Hit k p x) (flag : B 512 (Scalar.value p x))
    (base : Hit (k-1) a x) (size : B 500 (Scalar.value a x))
    (pos : Scalar.value p x ≠ 0 → Hit k b x) :
    Hit k (choose p a b) x := by
  refine branch fuel.le room test flag (widen base (Nat.sub_le _ _)) base ?_ pos
  intro _
  have next : B 1024 (Nat.pair 0 (Scalar.value a x)) :=
    grow (bound (p:=500) (by decide : 0 < 2^500) size) (by decide)
  exact P4Radix.LoadCheck.ok (bound room next) (by omega)

theorem plus_at {k x : Nat} {a b : Scalar} (h : 2^2049 ≤ k)
    (ha : Hit k a x) (hb : Hit k b x)
    (av : Scalar.value a x ≤ 4096) (bv : Scalar.value b x ≤ 64) :
    Hit k (add a b) x := by
  apply chain (both ha hb)
  simp only [pair]
  have iter (j : Nat) : ((Scalar.value inc)^[j]) (Scalar.value a x) =
      Scalar.value a x + j := by
    induction j with
    | zero => simp
    | succ j ih => rw [Function.iterate_succ_apply', ih]; rfl
  apply P4Radix.LoadCheck.loopHit _ _ _ (2^2048) _ (av.trans_lt (by decide)) bv le_rfl (by omega)
  · intro j hj
    rw [iter]
    exact i (by omega)
  · intro j hj
    rw [iter]
    unfold B
    omega

#print axioms pred_one
#print axioms choose_small
#print axioms plus_at
end Roadmap45.RelativeRuleBudget
