import Base02
set_option autoImplicit false
set_option exponentiation.threshold 4096
namespace D5.S0.Rewriting.P4Radix.LoadCheck
open Nat.Partrec (Code)
open private Scalar Scalar.code Scalar.value Scalar.correct fst snd arg lit inc comp pair
  repeatStep guarded positive choose dispatch dispatch_value
  from D5.S0.Rewriting.TypedSKRunCode

theorem ok {p k x : Nat} (h : B p x) (cap : 2^p ≤ k) : x < k := h.trans_le cap
theorem cap {k : Nat} (h : 2^2049 ≤ k) (p : Nat) (hp : p ≤ 2049) : 2^p ≤ k :=
  (Nat.pow_le_pow_right (by decide) hp).trans h

theorem small {p x : Nat} (hp : 0 < p) (hx : x ≤ 1) : B p x :=
  hx.trans_lt (Nat.one_lt_pow (by omega) (by decide))

theorem flagHit {k x : Nat} (h : 2^2049 ≤ k) (hx : B 512 x) : Hit k positive x := by
  have b := bound (small (p:=512) (by decide) (show 0 ≤ 1 by decide)) hx
  have p : Nat.pair 0 x + 1 < k :=
    (Nat.succ_le_of_lt b).trans_lt ((Nat.pow_lt_pow_right (by decide : 1 < 2)
      (by decide : 512+512 < 2049)).trans_le h)
  exact truthHit (ok hx (cap h 512 (by decide))) p

private theorem branch {k x : Nat} {p y z : Scalar}
    (h : 2^2049 ≤ k) (hx : B 1024 x)
    (hp : Hit k p x) (flag : B 512 (Scalar.value p x))
    (base : Hit k y x) (before : Hit (k-1) y x)
    (smallStep : Scalar.value p x ≠ 0 → Nat.pair x (Nat.pair 0 (Scalar.value y x)) < k)
    (after : Scalar.value p x ≠ 0 → Hit k z x) :
    Hit k (choose p y z) x := by
  have X := ok hx (cap h 1024 (by decide))
  have pre := both (idHit X) (chain hp (flagHit h flag))
  have bound0 := ok (bound hx (small (p:=1024) (by decide) (show 0 ≤ 1 by decide))) (cap h 2048 (by decide))
  have bound1 := ok (bound hx (small (p:=1024) (by decide) (show 1 ≤ 1 by decide))) (cap h 2048 (by decide))
  cases k with
  | zero => omega
  | succ k =>
    have ev : Code.evaln (k+1) (.pair Code.id (.comp (Scalar.code positive) (Scalar.code p))) x =
        some (Nat.pair x (if Scalar.value p x = 0 then 0 else 1)) := pre
    simp only [Hit, choose, Code.evaln.eq_7, Option.bind_eq_bind, Nat.lt_succ_iff.mp X, ev]
    by_cases t : Scalar.value p x = 0
    · rw [ite_eq_left t, ite_eq_left t]
      simp only [Option.bind_some, Code.evaln.eq_8, Nat.lt_succ_iff.mp bound0, Nat.unpaired,
        Nat.unpair_pair]
      exact base
    · have last := after t
      rw [ite_eq_right t, ite_eq_right t]
      have input := smallStep t
      have old : Nat.pair x 0 < k := by
        have cap' := (Nat.pow_lt_pow_right (by decide : 1 < 2) (by decide : 2048 < 2049))
        have ht : Nat.pair x 0 < 2^2048 := bound hx (small (by decide) (by decide))
        omega
      have prev : Code.evaln k (.prec (Scalar.code y) (.comp (Scalar.code z) .left)) (Nat.pair x 0) = some (Scalar.value y x) := by
        cases k with
        | zero => omega
        | succ k =>
          simp only [Code.evaln.eq_8, Option.bind_eq_bind, Nat.lt_succ_iff.mp old, Nat.unpaired, Nat.unpair_pair]
          exact before
      simp only [Option.bind_some, Code.evaln.eq_8, Nat.lt_succ_iff.mp bound1, Nat.unpaired, Nat.unpair_pair]
      change (Code.evaln k _ (Nat.pair x 0)).bind _ = _
      rw [prev]
      simp only [Option.bind_some, Code.evaln.eq_7, Nat.lt_succ_iff.mp input,
        Code.evaln.eq_4, Nat.unpair_pair]
      exact last

theorem guardedHit {k x : Nat} {p y : Scalar}
    (h : 2^2049 ≤ k) (hx : B 512 x)
    (hp : Hit k p x) (flag : B 512 (Scalar.value p x))
    (body : Scalar.value p x ≠ 0 → Hit k y x) : Hit k (guarded p y) x := by
  have X := ok hx (cap h 512 (by decide))
  have low : x < k-1 := by
    have big := (Nat.pow_lt_pow_right (by decide : 1 < 2) (by decide : 512 < 2049)).trans_le h
    unfold B at hx
    omega
  have br := branch h (grow hx (by decide)) hp flag (constHit X (by omega) (n:=0))
    (constHit low (by omega)) (fun _ => ok (bound (grow hx (by decide : 512 ≤ 1024))
      (small (by decide) (by simp [lit, Nat.pair]))) (cap h 2048 (by decide))) body
  unfold Hit
  have q : Scalar.code (guarded p y) = Scalar.code (choose p (lit 0) y) := rfl
  rw [q]
  exact br

theorem dispatchHit {k x : Nat} {p y z : Scalar}
    (h : 2^2049 ≤ k) (hx : B 512 x)
    (hp : Hit k p x) (flag : B 512 (Scalar.value p x))
    (a : Scalar.value p x = 0 → Hit k y x ∧ B 512 (Scalar.value y x))
    (b : Scalar.value p x ≠ 0 → Hit k z x ∧ B 512 (Scalar.value z x)) :
    Hit k (dispatch p y z) x := by
  have X := ok hx (cap h 512 (by decide))
  have below : 2^2048 ≤ k-1 := by
    rw [pow_succ] at h
    have pos : 0 < 2^2048 := by positivity
    omega
  have low := ok hx ((Nat.pow_le_pow_right (by decide) (by decide : 512 ≤ 2048)).trans below)
  have one := branch h (grow hx (by decide)) hp flag (constHit X (by omega) (n:=1))
    (constHit low (by omega)) (fun _ => ok (bound (grow hx (by decide : 512 ≤ 1024))
      (small (by decide) (by simp [lit, Nat.pair]))) (cap h 2048 (by decide)))
    (fun _ => constHit X (by omega) (n:=0))
  have flag1 : B 512 (Scalar.value (choose p (lit 1) (lit 0)) x) := by
    apply small (by decide)
    simp only [choose, lit]
    split_ifs <;> decide
  have test := guardedHit h hx one flag1 (fun t => (a (by
    by_contra bad
    simp [choose, lit, bad] at t)).1)
  have body := guardedHit h hx hp flag (fun t => (b t).1)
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
  have full := ok inB (cap h 1024 (by decide))
  have less := ok inB ((Nat.pow_le_pow_right (by decide) (by decide : 1024 ≤ 2048)).trans below)
  apply chain (both test body)
  change Hit k (choose fst snd fst) (Nat.pair u v)
  refine branch h inB (f full) ?_ (s full) (s less) ?_ (fun _ => f full)
  · simpa [fst] using bu
  · simp only [fst, snd, Nat.unpair_pair]
    intro t
    have zValue : v = 0 := by
      by_cases l : Scalar.value p x = 0
      · simp [v, guarded, l]
      · simp [u, guarded, choose, lit, l] at t
    exact ok (bound inB (small (p:=1024) (by decide) (by rw [zValue]; decide))) (cap h 2048 (by decide))

#print axioms dispatchHit
end D5.S0.Rewriting.P4Radix.LoadCheck
