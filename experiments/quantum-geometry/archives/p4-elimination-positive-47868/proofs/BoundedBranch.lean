import WindowCapacity
import Branch06
import Batteries.Tactic.OpenPrivate

set_option autoImplicit false
set_option exponentiation.threshold 4096

namespace Roadmap45.IndexedWindow.Bounded

open D5.S0.Rewriting.P4Radix.LoadCheck
open private branch from Branch06
open private Scalar Scalar.value fst snd lit inc comp pair choose guarded dispatch dispatch_value
  from D5.S0.Rewriting.TypedSKRunCode
open private lessFlag equalFlag bNext afterPair raisedPair from PairBoundaryCode
open private constant from SharedROM
open private small from SharedROM

def enough (k : Nat) : Prop := 2^2049 ≤ k

theorem big {k x : Nat} (h : enough k) (hx : B 1024 x) : x < k :=
  ok hx (cap h _ (by decide))

theorem low {k x : Nat} (h : enough k) (hx : B 1024 x) : x < k-1 := by
  unfold enough at h
  unfold B at hx
  omega

theorem fixed {k x n : Nat} (h : enough k) (hx : B 1024 x) (hn : n < 2^24) :
    Hit k (constant n) x := by
  have hx' := big h hx
  have fit : n < k := (show B 1024 n from grow (p:=24) hn (by decide)).trans_le (cap h 1024 (by decide))
  have smallHit (v : Nat) (lt : v < k) : Hit k (small v) x :=
    both (constHit hx' ((Nat.unpair_left_le _).trans_lt lt))
      (constHit hx' ((Nat.unpair_right_le _).trans_lt lt))
  exact both (smallHit _ ((Nat.unpair_left_le _).trans_lt fit))
    (smallHit _ ((Nat.unpair_right_le _).trans_lt fit))

theorem tinyChoice {k x : Nat} {p : Scalar} (h : enough k) (hx : B 1024 x)
    (hp : Hit k p x) (flag : B 512 (Scalar.value p x))
    (a b : Nat) (ha : a ≤ 1) (hb : b ≤ 1) : Hit k (choose p (lit a) (lit b)) x := by
  have first := big h hx
  have below := low h hx
  have size : B 1024 (Nat.pair 0 a) := by
    apply D5.S0.Rewriting.P4Radix.LoadCheck.small (by decide)
    rcases (show a = 0 ∨ a = 1 by omega) with rfl | rfl <;> decide
  refine branch h hx hp flag (constHit first ?_) (constHit below ?_) ?_ (fun _ => constHit first ?_)
  · unfold enough at h; omega
  · unfold enough at h; omega
  · intro _
    exact ok (bound hx size) (cap h _ (by decide))
  · unfold enough at h; omega

theorem guardedWide {k x : Nat} {p y : Scalar} (h : enough k) (hx : B 1024 x)
    (hp : Hit k p x) (flag : B 512 (Scalar.value p x))
    (body : Scalar.value p x ≠ 0 → Hit k y x) : Hit k (guarded p y) x := by
  have first := big h hx
  have below := low h hx
  have br : Hit k (choose p (lit 0) y) x := by
    refine branch h hx hp flag (constHit first ?_) (constHit below ?_) ?_ body
    · unfold enough at h; omega
    · unfold enough at h; omega
    · intro _
      exact ok (bound hx (show B 1024 0 from by unfold B; decide)) (cap h _ (by decide))
  exact br

theorem dispatchWide {k x : Nat} {p y z : Scalar}
    (h : enough k) (hx : B 1024 x) (hp : Hit k p x) (flag : B 512 (Scalar.value p x))
    (a : Scalar.value p x = 0 → Hit k y x ∧ B 512 (Scalar.value y x))
    (b : Scalar.value p x ≠ 0 → Hit k z x ∧ B 512 (Scalar.value z x)) :
    Hit k (dispatch p y z) x := by
  have one := tinyChoice h hx hp flag 1 0 le_rfl (by decide)
  have flag1 : B 512 (Scalar.value (choose p (lit 1) (lit 0)) x) := by
    apply D5.S0.Rewriting.P4Radix.LoadCheck.small (by decide)
    simp only [choose, lit]
    split_ifs <;> decide
  have test := guardedWide h hx one flag1 (fun t => (a (by
    by_contra bad
    simp [choose, lit, bad] at t)).1)
  have body := guardedWide h hx hp flag (fun t => (b t).1)
  let u := Scalar.value (guarded (choose p (lit 1) (lit 0)) y) x
  let v := Scalar.value (guarded p z) x
  have bu : B 512 u := by
    simp only [u, guarded, choose, lit]
    by_cases t : Scalar.value p x = 0
    · simpa [t] using (a t).2
    · simp [t, B]
  have bv : B 512 v := by
    simp only [v, guarded]
    by_cases t : Scalar.value p x = 0
    · simp [t, B]
    · simpa [t] using (b t).2
  have inB := bound bu bv
  apply chain (both test body)
  change Hit k (choose fst snd fst) (Nat.pair u v)
  refine branch h inB (f (big h inB)) ?_ (s (big h inB)) (s (low h inB)) ?_ (fun _ => f (big h inB))
  · simpa [fst] using bu
  · simp only [fst, snd, Nat.unpair_pair]
    intro t
    have zValue : v = 0 := by
      by_cases l : Scalar.value p x = 0
      · simp [v, guarded, l]
      · simp [u, guarded, choose, lit, l] at t
    exact ok (bound inB (show B 1024 (Nat.pair 0 v) from by rw [zValue]; unfold B; decide)) (cap h 2048 (by decide))


theorem lessHit {k a b : Nat} (h : enough k) (ha : a < 2^24) (hb : b < 2^24) :
    Hit k lessFlag (Nat.pair a b) := by
  have inp : B 48 (Nat.pair a b) := bound (p:=24) ha hb
  have full := big h (grow inp (by decide))
  have raised := both (f full) (chain (s full) (i ((Nat.unpair_right_le _).trans_lt full)))
  have up : B 50 (Scalar.value raisedPair (Nat.pair a b)) := by
    simp only [raisedPair, bNext, comp, inc, fst, snd, pair, Nat.unpair_pair]
    exact bound (p:=25) (by unfold B; omega) (by unfold B; omega)
  have up1 : B 51 (Scalar.value raisedPair (Nat.pair a b) + 1) := by unfold B at *; omega
  have next := chain raised (i (big h (grow up (by decide))))
  have side := chain next (s (big h (grow up1 (by decide))))
  have test := both side (chain (s full) (i ((Nat.unpair_right_le _).trans_lt full)))
  have input : B 102 (Scalar.value (pair afterPair bNext) (Nat.pair a b)) := by
    refine bound (p:=51) (rightB up1) ?_
    simp only [bNext, comp, inc, snd, Nat.unpair_pair, B]
    omega
  apply chain test
  have up2 : B 103 (Scalar.value (pair afterPair bNext) (Nat.pair a b) + 1) := by
    unfold B at input ⊢
    omega
  have hinc := i (big h (grow input (by decide)))
  exact tinyChoice h (grow input (by decide)) (chain hinc (f (big h (grow up2 (by decide)))))
    (grow (leftB up2) (by decide)) 1 0 le_rfl (by decide)

#print axioms dispatchWide
#print axioms lessHit
end Roadmap45.IndexedWindow.Bounded
