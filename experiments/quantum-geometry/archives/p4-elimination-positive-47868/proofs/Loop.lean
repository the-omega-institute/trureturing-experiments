import Branch06
set_option autoImplicit false
set_option exponentiation.threshold 4096
namespace D5.S0.Rewriting.P4Radix.LoadCheck
open Nat.Partrec (Code)
open private Scalar Scalar.code Scalar.value Scalar.correct fst snd arg lit inc comp pair
  repeatStep pred add add_value sub sub_value divide divide_value from D5.S0.Rewriting.TypedSKRunCode

private theorem capLow {k : Nat} (hk : 2^2048 ≤ k) (p : Nat) (hp : p ≤ 2048) : 2^p ≤ k :=
  (Nat.pow_le_pow_right (by decide) hp).trans hk

theorem loopHit (a n k goal : Nat) (step : Scalar) (ha : B 256 a) (hn : n ≤ 64)
    (base : 2^2048 ≤ goal) (hk : goal + n ≤ k)
    (body : ∀ j < n, Hit goal step ((Scalar.value step)^[j] a))
    (size : ∀ j < n, B 256 ((Scalar.value step)^[j] a)) :
    Hit k (repeatStep step) (Nat.pair a n) := by
  induction n generalizing k with
  | zero =>
    have n0 := ok (bound ha (show B 256 0 from (by decide : 0 < 2^256))) (capLow (by omega : 2^2048 ≤ k) 512 (by decide))
    have base := idHit (ok ha (capLow (by omega : 2^2048 ≤ k) 256 (by decide)))
    cases k with
    | zero => omega
    | succ k =>
      simp only [Hit, repeatStep, Code.evaln.eq_8, Option.bind_eq_bind, Nat.lt_succ_iff.mp n0,
        Nat.unpaired, Nat.unpair_pair, Function.iterate_zero_apply]
      exact base
  | succ n ih =>
    have here : 2^2048 ≤ k := by omega
    have capN : B 256 (n+1) := hn.trans_lt (by decide)
    have capA := ok (bound ha capN) (capLow here 512 (by decide))
    let y := (Scalar.value step)^[n] a
    have ysize : B 256 y := size n (by omega)
    have c1 := bound (show B 256 n from (Nat.lt_succ_self n).trans capN) ysize
    have pack := ok (bound (grow ha (by decide : 256 ≤ 512)) c1) (capLow here 1024 (by decide))
    have more := widen (body n (by omega)) (show goal ≤ k by omega)
    cases k with
    | zero => omega
    | succ k =>
      have earlier := ih k (by omega) (by omega)
        (fun j hj => body j (by omega))
        (fun j hj => size j (by omega))
      simp only [Hit, repeatStep, Code.evaln.eq_8, Option.bind_eq_bind, Nat.lt_succ_iff.mp capA,
        Nat.unpaired, Nat.unpair_pair, Function.iterate_succ_apply']
      change (Code.evaln k _ (Nat.pair a n)).bind _ = _
      simp only [Hit, repeatStep, Nat.unpair_pair] at earlier
      rw [earlier]
      have A : Nat.pair a (Nat.pair n ((Scalar.value step)^[n] a)) ≤ k := Nat.lt_succ_iff.mp pack
      have B' : Nat.pair n ((Scalar.value step)^[n] a) ≤ k :=
        Nat.lt_succ_iff.mp (ok c1 (capLow here 512 (by decide)))
      simp [Code.evaln.eq_7, Code.evaln.eq_5, A, B']
      exact more

theorem predHit {k x : Nat} (h : 2^2048 ≤ k) (hx : x ≤ 64) : Hit k pred x := by
  have X : x < k := hx.trans_lt (lt_of_lt_of_le (by decide : 64 < 2^2048) h)
  have pre := both (constHit X (show 0 < k by omega)) (idHit X)
  have H (m : Nat) (hm : m ≤ 64) (j : Nat) (big : 2^1024 + m ≤ j) :
      Code.evaln j (.prec .zero (.comp .left .right)) (Nat.pair 0 m) = some (m-1) := by
    induction m generalizing j with
    | zero =>
      cases j with
      | zero => omega
      | succ j => simp [Code.evaln, Nat.unpaired, Nat.pair]
    | succ m ih =>
      have cap' : Nat.pair 0 (m+1) < j :=
        ok (bound (show B 256 0 from (by decide : 0 < 2^256)) (show B 256 (m+1) from hm.trans_lt (by decide)))
          ((Nat.pow_le_pow_right (by decide) (by decide : 512 ≤ 1024)).trans (by omega))
      have in2 : Nat.pair m (m-1) < 2^512 :=
        bound (show B 256 m from (Nat.lt_succ_self m).trans (hm.trans_lt (by decide)))
          (show B 256 (m-1) from (Nat.sub_le m 1).trans_lt ((Nat.lt_succ_self m).trans (hm.trans_lt (by decide))))
      have cap2 := in2.trans_le ((Nat.pow_le_pow_right (by decide) (by decide : 512 ≤ 1024)).trans
          (show 2^1024 ≤ j by omega))
      have cap3 := ok (bound (show B 512 0 from (by decide : 0 < 2^512)) in2) (show 2^1024 ≤ j by omega)
      cases j with
      | zero => omega
      | succ j =>
        simp only [Code.evaln.eq_8, Option.bind_eq_bind, Nat.lt_succ_iff.mp cap', Nat.unpaired,
          Nat.unpair_pair]
        change (Code.evaln j _ (Nat.pair 0 m)).bind _ = _
        rw [ih (by omega) j (by omega)]
        simp [Code.evaln, Nat.lt_succ_iff.mp cap3, Nat.lt_succ_iff.mp cap2]
  have t : 2^1024 + x ≤ k := by
    have t := Nat.pow_le_pow_right (by decide : 0 < 2) (by decide : 1025 ≤ 2048)
    rw [pow_succ] at t
    omega
  cases k with
  | zero => omega
  | succ k =>
    simp only [Hit, pred, Code.evaln.eq_7, Option.bind_eq_bind, Nat.lt_succ_iff.mp X]
    rw [show Code.evaln (k+1) (.pair .zero Code.id) x = some (Nat.pair 0 x) from pre]
    exact H x hx _ t

#print axioms loopHit
#print axioms predHit
end D5.S0.Rewriting.P4Radix.LoadCheck
