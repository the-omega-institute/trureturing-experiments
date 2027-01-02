import ReportRoute
import Batteries.Tactic.OpenPrivate

set_option autoImplicit false
set_option exponentiation.threshold 4096

namespace Roadmap45.ReportRoute

open Nat.Partrec (Code)
open D5.S0.Rewriting.P4Radix.LoadCheck
open IndexedWindow.Bounded (enough big low tinyChoice guardedWide)
open private Scalar Scalar.code Scalar.value arg fst snd lit inc comp pair choose guarded dispatch repeatStep positive
  from D5.S0.Rewriting.TypedSKRunCode
open private branch from Branch06

/-- For a fixed-width sequence the outer loop stores both the input and
the running state. The operator and the state are exactly those of Code.prec. -/
theorem loop_at (a n k base : Nat) (step : Scalar)
    (seed : B 900 a) (len : n ≤ 75) (margin : 2^4095 ≤ base) (budget : base + n ≤ k)
    (body : ∀ j < n, Hit base step ((Scalar.value step)^[j] a))
    (size : ∀ j < n, B 900 ((Scalar.value step)^[j] a)) :
    Hit k (repeatStep step) (Nat.pair a n) := by
  induction n generalizing k with
  | zero =>
    have fit := ok (bound seed (show B 900 0 from by unfold B; decide)) (by omega : 2^1800 ≤ k)
    have init := idHit (ok seed (by omega : 2^900 ≤ k))
    cases k with
    | zero => omega
    | succ k =>
      simp only [Hit, repeatStep, Code.evaln.eq_8, Option.bind_eq_bind, Nat.lt_succ_iff.mp fit,
        Nat.unpaired, Nat.unpair_pair, Function.iterate_zero_apply]
      exact init
  | succ n ih =>
    have counter : B 900 (n+1) := len.trans_lt (by decide)
    have first := ok (bound seed counter) (by omega : 2^1800 ≤ k)
    let y := (Scalar.value step)^[n] a
    have packed : B 1800 (Nat.pair n y) := bound (p:=900) (by unfold B; omega) (size n (by omega))
    have arg := ok (bound (grow seed (by decide : 900 ≤ 1800)) packed) (by omega : 2^3600 ≤ k)
    have mid := ok packed (by omega : 2^1800 ≤ k)
    have more := widen (body n (by omega)) (show base ≤ k by omega)
    cases k with
    | zero => omega
    | succ k =>
      have earlier := ih k (by omega) (by omega)
        (fun j hj => body j (by omega)) (fun j hj => size j (by omega))
      simp only [Hit, repeatStep, Code.evaln.eq_8, Option.bind_eq_bind, Nat.lt_succ_iff.mp first,
        Nat.unpaired, Nat.unpair_pair, Function.iterate_succ_apply']
      change (Code.evaln k _ (Nat.pair a n)).bind _ = _
      simp only [Hit, repeatStep, Nat.unpair_pair] at earlier
      rw [earlier]
      have argOK : Nat.pair a (Nat.pair n ((Scalar.value step)^[n] a)) ≤ k := Nat.lt_succ_iff.mp arg
      have midOK : Nat.pair n ((Scalar.value step)^[n] a) ≤ k := Nat.lt_succ_iff.mp mid
      simp [Code.evaln.eq_7, Code.evaln.eq_5, argOK, midOK]
      exact more

/-- The two actual guarded arms return one active result. Pairing the
inactive zero with that result still needs an explicit bound. -/
theorem dispatch_at {k x : Nat} {p y z : Scalar}
    (h : 2^4095 ≤ k) (hx : B 1024 x) (hp : Hit k p x) (flag : B 512 (Scalar.value p x))
    (a : Scalar.value p x = 0 → Hit k y x ∧ B 900 (Scalar.value y x))
    (b : Scalar.value p x ≠ 0 → Hit k z x ∧ B 900 (Scalar.value z x)) :
    Hit k (dispatch p y z) x := by
  have enoughK : enough k := by unfold enough; omega
  have one := tinyChoice enoughK hx hp flag 1 0 le_rfl (by decide)
  have flag1 : B 512 (Scalar.value (choose p (lit 1) (lit 0)) x) := by
    apply small (by decide)
    simp only [choose, lit]
    split_ifs <;> decide
  have test := guardedWide enoughK hx one flag1 (fun t => (a (by
    by_contra bad
    simp [choose, lit, bad] at t)).1)
  have body := guardedWide enoughK hx hp flag (fun t => (b t).1)
  let u := Scalar.value (guarded (choose p (lit 1) (lit 0)) y) x
  let v := Scalar.value (guarded p z) x
  have bu : B 900 u := by
    simp only [u, guarded, choose, lit]
    by_cases t : Scalar.value p x = 0
    · simpa [t] using (a t).2
    · simp [t, B]
  have bv : B 900 v := by
    simp only [v, guarded]
    by_cases t : Scalar.value p x = 0
    · simp [t, B]
    · simpa [t] using (b t).2
  have inB := bound bu bv
  have full : Nat.pair u v < k := ok inB (by omega)
  have prior : Nat.pair u v < k-1 := ok inB (by omega)
  apply chain (both test body)
  change Hit k (choose fst snd fst) (Nat.pair u v)
  have activeHit : Hit k positive u := by
    have smallU : u < k := ok bu (by omega)
    have iv := both (constHit smallU (show 0 < k by omega)) (idHit smallU)
    have wide := bound (p:=900) (by unfold B; decide : B 900 0) bu
    have next := chain iv (i (ok wide (by omega)))
    have step : Nat.pair 0 u + 1 < k := by unfold B at wide; omega
    have res := chain next (f step)
    simp only [Hit, comp, fst, inc, pair, lit, Code.const, arg, id_eq] at res
    simp only [Hit, positive]
    rw [res]
    have val : (Nat.pair 0 u + 1).unpair.1 = if u = 0 then 0 else 1 := by
      match u with
      | 0 => rfl
      | 1 => decide +kernel
      | n+2 =>
        have exactPair : Nat.pair 0 (n+2) + 1 = Nat.pair 1 (n+2) := by
          simp only [Nat.pair]
          split_ifs <;> omega
        rw [exactPair, Nat.unpair_pair]
        simp
    rw [val]
  have start : (Code.pair Code.id (Code.comp (Scalar.code positive) Code.left)).evaln k
      (Nat.pair u v) = some (Nat.pair (Nat.pair u v) (if u = 0 then 0 else 1)) := by
    have gate := both (idHit full) (chain (f full) (show Hit k positive (Scalar.value fst (Nat.pair u v)) from by
      simpa only [fst, Nat.unpair_pair] using activeHit))
    simpa only [Hit, pair, arg, id_eq, comp, fst, Nat.unpair_pair, positive] using gate
  simp only [Hit, choose, fst, snd, Nat.unpair_pair, D5.S0.Rewriting.P4Radix.Checker.Wide.evaln_comp_frame,
    start, Option.bind_some]
  have guards (n : Nat) (hn : n ≤ 1) : Nat.pair (Nat.pair u v) n < k-1 :=
    ok (bound inB (hn.trans_lt (by decide))) (by omega)
  by_cases zero : u = 0
  · rw [ite_eq_left zero, ite_eq_left zero]
    have allow : Nat.pair (Nat.pair u v) 0 < k := (guards 0 (by decide)).trans (by omega)
    cases k with
    | zero => omega
    | succ k =>
      have ready := Nat.lt_succ_iff.mp allow
      have okIn := Nat.lt_succ_iff.mp full
      simp [Code.evaln.eq_8, Code.evaln.eq_5, ready, okIn, Nat.unpaired, Nat.unpair_pair]
  · rw [ite_eq_right zero, ite_eq_right zero]
    have zValue : v = 0 := by
      by_cases l : Scalar.value p x = 0
      · simp [v, guarded, l]
      · simp [u, guarded, choose, lit, l] at zero
    have allow := guards 1 le_rfl
    have priorAllow := guards 0 (by decide)
    have after : Nat.pair (Nat.pair u v) (Nat.pair 0 v) < k := by
      rw [show Nat.pair 0 v = 0 by rw [zValue]; rfl]
      exact (guards 0 (by decide)).trans (by omega)
    cases k with
    | zero => omega
    | succ k =>
      have previous : (Code.prec Code.right (.comp .left .left)).evaln k
          (Nat.pair (Nat.pair u v) 0) = some v := by
        cases k with
        | zero => omega
        | succ k =>
          have ready : Nat.pair (Nat.pair u v) 0 ≤ k := by omega
          have okIn : Nat.pair u v ≤ k := by omega
          simp [Code.evaln.eq_8, Code.evaln.eq_5, ready, okIn, Nat.unpaired, Nat.unpair_pair]
      have ready : Nat.pair (Nat.pair u v) 1 ≤ k := by omega
      have okIn : Nat.pair u v ≤ k := by omega
      have okNext : Nat.pair (Nat.pair u v) (Nat.pair 0 v) ≤ k := by omega
      simp [Code.evaln.eq_8, Code.evaln.eq_7, Code.evaln.eq_4, ready, okIn, okNext,
        Nat.unpaired, Nat.unpair_pair, previous]

#print axioms loop_at
#print axioms dispatch_at
end Roadmap45.ReportRoute
