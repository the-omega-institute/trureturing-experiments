import LeafBase

set_option autoImplicit false
set_option exponentiation.threshold 4096
set_option maxRecDepth 8192
namespace Roadmap45.RelativeRuleBudget

open Nat.Partrec (Code)
open D5.S0.Rewriting
open P4Radix.LoadCheck (B Hit f s i both chain constHit idHit widen bound grow ok)
open private Scalar Scalar.code Scalar.value fst snd comp arg pair lit inc add add_value repeatStep
  from D5.S0.Rewriting.TypedSKRunCode
open private multiply multiplyStep twice twice_value powerOfTwo power_value from BitmapRoundCode

private theorem fromLow {k : Nat} (h : 2^2048 ≤ k) (p : Nat) (hp : p ≤ 2048) : 2^p ≤ k :=
  (Nat.pow_le_pow_right (by decide) hp).trans h

private theorem wideLoop (a n k goal : Nat) (step : Scalar) (ha : B 256 a) (hn : n ≤ 4096)
    (base : 2^2048 ≤ goal) (hk : goal + n ≤ k)
    (body : ∀ j < n, Hit goal step ((Scalar.value step)^[j] a))
    (size : ∀ j < n, B 256 ((Scalar.value step)^[j] a)) :
    Hit k (repeatStep step) (Nat.pair a n) := by
  induction n generalizing k with
  | zero =>
    have n0 := ok (bound ha (show B 256 0 from (by decide : 0 < 2^256))) (fromLow (by omega : 2^2048 ≤ k) 512 (by decide))
    have base := idHit (ok ha (fromLow (by omega : 2^2048 ≤ k) 256 (by decide)))
    cases k with
    | zero => omega
    | succ k =>
      simp only [Hit, repeatStep, Code.evaln.eq_8, Option.bind_eq_bind, Nat.lt_succ_iff.mp n0,
        Nat.unpaired, Nat.unpair_pair, Function.iterate_zero_apply]
      exact base
  | succ n ih =>
    have here : 2^2048 ≤ k := by omega
    have capN : B 256 (n+1) := hn.trans_lt (by decide)
    have capA := ok (bound ha capN) (fromLow here 512 (by decide))
    let y := (Scalar.value step)^[n] a
    have ysize : B 256 y := size n (by omega)
    have c1 := bound (show B 256 n from (Nat.lt_succ_self n).trans capN) ysize
    have pack := ok (bound (grow ha (by decide : 256 ≤ 512)) c1) (fromLow here 1024 (by decide))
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
        Nat.lt_succ_iff.mp (ok c1 (fromLow here 512 (by decide)))
      simp [Code.evaln.eq_7, Code.evaln.eq_5, A, B']
      exact more


theorem add_at {k x : Nat} {a b : Scalar} (h : 2^2049 ≤ k)
    (ha : Hit k a x) (hb : Hit k b x)
    (av : Scalar.value a x ≤ 4096) (bv : Scalar.value b x ≤ 4096) :
    Hit k (add a b) x := by
  apply chain (both ha hb)
  simp only [pair]
  have iter (j : Nat) : ((Scalar.value inc)^[j]) (Scalar.value a x) =
      Scalar.value a x + j := by
    induction j with
    | zero => simp
    | succ j ih => rw [Function.iterate_succ_apply', ih]; rfl
  apply wideLoop _ _ _ (2^2048) _ (av.trans_lt (by decide)) bv le_rfl (by omega)
  · intro j hj
    rw [iter]
    exact i (by omega)
  · intro j hj
    rw [iter]
    unfold B
    omega

private theorem multiply_run {k a b : Nat} (h : 2^2050 + b ≤ k) (aa : a ≤ 4096) (bb : b ≤ 64)
    (ab : a*b ≤ 4096) :
    (Scalar.code multiply).evaln k (Nat.pair a b) = some (a*b) := by
  induction b generalizing k with
  | zero =>
    cases k with
    | zero => omega
    | succ k =>
      have p : Nat.pair a 0 ≤ k :=
        (Nat.lt_succ_iff.mp (ok (bound (p:=256) (aa.trans_lt (by decide)) (by unfold B; decide)) (by omega)))
      have q : a ≤ k := (Nat.left_le_pair _ _).trans p
      change (Code.prec .zero (Scalar.code multiplyStep)).evaln (k+1) (Nat.pair a 0) = _
      simp [Code.evaln.eq_8, Code.evaln.eq_2, p, q, Nat.unpaired, Nat.unpair_pair]
  | succ b ih =>
    cases k with
    | zero => omega
    | succ k =>
      have prior : a*b ≤ 4096 := (Nat.mul_le_mul_left a (Nat.le_succ b)).trans ab
      have prev := ih (k:=k) (by omega) (by omega) prior
      have p : Nat.pair a (b+1) ≤ k :=
        Nat.lt_succ_iff.mp (ok (bound (p:=256) (aa.trans_lt (by decide)) (bb.trans_lt (by decide))) (by omega))
      let x := Nat.pair a (Nat.pair b (a*b))
      have hinner : B 512 (Nat.pair b (a*b)) :=
        bound (p:=256) (by unfold B; omega) (prior.trans_lt (by decide))
      have size : B 1024 x := bound (p:=512) (aa.trans_lt (by decide)) hinner
      have fit : x < k+1 := ok size (by omega)
      have left : Scalar.value fst x = a := by simp only [x, fst, Nat.unpair_pair]
      have right : Scalar.value (comp snd snd) x = a*b := by simp only [x, comp, snd, Nat.unpair_pair]
      have tail := chain (s fit) (s ((Nat.unpair_right_le _).trans_lt fit))
      have sum : Hit (k+1) multiplyStep x :=
        add_at (by omega) (f fit) tail (by rw [left]; exact aa) (by rw [right]; exact prior)
      have take : (Scalar.code multiplyStep).evaln (k+1) x = some (a*(b+1)) := by
        change _ = some (Scalar.value multiplyStep x) at sum
        rwa [show Scalar.value multiplyStep x = a*(b+1) from by
          rw [multiplyStep, add_value, left, right, Nat.mul_succ, Nat.add_comm]] at sum
      change (Code.prec .zero (Scalar.code multiplyStep)).evaln (k+1) (Nat.pair a (b+1)) = _
      change (Code.prec .zero (Scalar.code multiplyStep)).evaln k (Nat.pair a b) = _ at prev
      simp [Code.evaln.eq_8, p, Nat.unpaired, Nat.unpair_pair, prev]
      exact take

theorem multiply_at {k a b : Nat} (h : 2^2050 + b ≤ k) (aa : a ≤ 4096)
    (bb : b ≤ 64) (ab : a*b ≤ 4096) : Hit k multiply (Nat.pair a b) := by
  change _ = some ((Nat.pair a b).unpair.1 * (Nat.pair a b).unpair.2)
  rw [Nat.unpair_pair]
  exact multiply_run h aa bb ab

theorem power_at {k n : Nat} (h : 2^2050 ≤ k) (hn : n ≤ 3) : Hit k powerOfTwo n := by
  have fits : n < k := by omega
  apply chain (both (constHit (n:=1) fits (by omega)) (idHit fits))
  simp only [pair, lit, arg, id_eq]
  have step (j : Nat) : ((Scalar.value twice)^[j]) 1 = 2^j := by
    induction j with
    | zero => rfl
    | succ j ih =>
      rw [Function.iterate_succ_apply', twice_value, ih, Nat.pow_succ, Nat.mul_comm]
  apply P4Radix.LoadCheck.loopHit _ _ _ (2^2049) _ (by unfold B; decide) (by omega) (by decide : 2^2048 ≤ 2^2049) (by omega)
  · intro j hj
    rw [step]
    have a : 2^j ≤ 8 := Nat.pow_le_pow_right (by decide : 0 < 2) (show j ≤ 3 by omega)
    have f' := idHit (show 2^j < 2^2049 by omega)
    exact add_at le_rfl f' f' (by simpa only [arg, id_eq] using a.trans (by decide : 8 ≤ 4096)) (by simpa only [arg, id_eq] using a.trans (by decide : 8 ≤ 4096))
  · intro j hj
    rw [step]
    exact (Nat.pow_le_pow_right (by decide : 0 < 2) (show j ≤ 3 by omega)).trans_lt (by decide)

#print axioms multiply_at
#print axioms power_at
end Roadmap45.RelativeRuleBudget
