import BoundedDigit
import Batteries.Tactic.OpenPrivate

set_option autoImplicit false
set_option exponentiation.threshold 4096

namespace Roadmap45.IndexedWindow.Bounded

open D5.S0.Rewriting.P4Radix.LoadCheck
open private branch from Branch06
open private Scalar Scalar.value fst snd lit inc comp pair choose guarded arg
  from D5.S0.Rewriting.TypedSKRunCode
open private route select less from WideMove03
open private constant_value from SharedROM
open private lessFlag_value from PairBoundaryCode

theorem routeHit {k x : Nat} {p y z : Scalar} (h : 2^2049 < k) (hx : B 1024 x)
    (hp : Hit (k-1) p x) (flag : B 512 (Scalar.value p x))
    (a : Scalar.value p x = 0 → Hit (k-1) y x)
    (b : Scalar.value p x ≠ 0 → Hit k z x) :
    Hit k (route p y z) x := by
  let zero := guarded (choose p (lit 1) (lit 0)) y
  have yes : ∀ l, k-1 ≤ l → enough l → Hit l p x → Hit l zero x := by
    intro l le hl test
    apply guardedWide hl hx (tinyChoice hl hx test flag 1 0 le_rfl (by decide))
    · apply small (by decide)
      simp only [choose, lit]
      split_ifs <;> decide
    · intro nonzero
      have eq : Scalar.value p x = 0 := by
        by_contra ne
        simp [choose, lit, ne] at nonzero
      have original := a eq
      exact widen original le
  unfold route
  refine branch h.le hx (widen hp (by omega)) flag (yes k (by omega) h.le (widen hp (by omega))) ?_ ?_ b
  · have old : enough (k-1) := by unfold enough at *; omega
    exact yes (k-1) le_rfl old hp
  · intro nonzero
    simp only [guarded, choose, lit, nonzero, ite_false, ite_true]
    exact ok (bound hx (show B 1024 (Nat.pair 0 0) from by unfold B; decide)) (cap h.le 2048 (by decide))

theorem selectHit {k x d : Nat} (h : 2^2049+1+d ≤ k) (hx : B 1024 x)
    (offset : Nat) (idx : Scalar) (get : Nat → Scalar)
    (boundIdx : offset+2^d ≤ 256)
    (input : Hit (2^2049) idx x)
    (start : offset ≤ Scalar.value idx x)
    (stop : Scalar.value idx x < offset+2^d)
    (leaf : Hit (2^2049+1) (get (Scalar.value idx x)) x) :
    Hit k (select d offset idx get) x := by
  induction d generalizing k offset with
  | zero =>
    have exactIndex : offset = Scalar.value idx x := by simp at stop; omega
    rw [select, exactIndex]
    exact widen leaf (by omega)
  | succ d ih =>
    rw [Nat.pow_succ, Nat.mul_two] at boundIdx stop
    let mid := offset+2^d
    have test : Hit (k-1) (less idx mid) x := by
      apply chain (both (widen input (by omega)) (fixed (by unfold enough; omega) hx (by unfold mid; omega)))
      simp only [pair, constant_value]
      exact lessHit (by unfold enough; omega) (by omega) (by unfold mid; omega)
    have check : Scalar.value (less idx mid) x = if Scalar.value idx x < mid then 1 else 0 := by
      simp only [less, comp, pair, constant_value,
        lessFlag_value]
    rw [select]
    refine routeHit (by omega) hx test (by rw [check]; unfold B; split <;> decide) ?_ ?_
    · intro zero
      rw [check] at zero
      apply ih (by omega) mid (by unfold mid; omega)
      · split at zero <;> omega
      · unfold mid; omega
    · intro nonzero
      rw [check] at nonzero
      apply ih (by omega) offset (by omega) start
      split at nonzero <;> omega

#print axioms routeHit
#print axioms selectHit
end Roadmap45.IndexedWindow.Bounded
