import Loop
set_option autoImplicit false
set_option exponentiation.threshold 4096
namespace D5.S0.Rewriting.P4Radix.LoadCheck
open Nat.Partrec (Code)
open private Scalar Scalar.code Scalar.value Scalar.correct fst snd arg lit inc comp pair
  repeatStep pred add add_value sub sub_value divide divide_value choose divideStep below
  from D5.S0.Rewriting.TypedSKRunCode
open private branch from Branch06
open private lessFlag equalFlag afterPair raisedPair bNext from PairBoundaryCode

theorem slack {k n : Nat} (h : 2^2049 ≤ k) (hn : n ≤ 64) : 2^2048 + n ≤ k := by
  rw [pow_succ] at h
  omega

theorem addHit {k x : Nat} {a b : Scalar}
    (kB : 2^2049 ≤ k) (pa : Hit k a x) (pb : Hit k b x)
    (ha : Scalar.value a x ≤ 3) (hb : Scalar.value b x ≤ 3) :
    Hit k (add a b) x := by
  apply chain (both pa pb)
  simp only [pair]
  have smallB : Scalar.value b x ≤ 64 := by omega
  apply loopHit _ _ _ (2^2048) _ (ha.trans_lt (by decide)) smallB le_rfl (slack kB smallB)
  · intro j hj
    have t : ((Scalar.value inc)^[j]) (Scalar.value a x) = Scalar.value a x + j := by
      induction j with
      | zero => simp
      | succ j ih => rw [Function.iterate_succ_apply', ih (by omega)]; rfl
    rw [t]
    exact i (by omega)
  · intro j hj
    have t : ((Scalar.value inc)^[j]) (Scalar.value a x) = Scalar.value a x + j := by
      induction j with
      | zero => simp
      | succ j ih => rw [Function.iterate_succ_apply', ih (by omega)]; rfl
    rw [t]
    unfold B
    omega

theorem subHit {k x : Nat} {a b : Scalar}
    (kB : 2^2049 ≤ k) (pa : Hit k a x) (pb : Hit k b x)
    (ha : Scalar.value a x ≤ 64) (hb : Scalar.value b x ≤ 64) :
    Hit k (sub a b) x := by
  apply chain (both pa pb)
  simp only [pair]
  have t (j : Nat) : ((Scalar.value pred)^[j]) (Scalar.value a x) ≤ 64 := by
    induction j with
    | zero => exact ha
    | succ j ih => rw [Function.iterate_succ_apply']; change _ - 1 ≤ 64; omega
  exact loopHit _ _ _ (2^2048) _ (ha.trans_lt (by decide)) hb le_rfl (slack kB hb)
    (fun j _ => predHit le_rfl (t j)) (fun j _ => (t j).trans_lt (by decide))

private theorem smallDivision (a b : Nat) (ha : a ≤ 1) (hb : b ≤ 1) :
    Hit (2^2049) (divideStep 2) (Nat.pair a b) := by
  let x := Nat.pair a b
  let k := 2^2049
  have w : x < 4 := by
    have a' : a = 0 ∨ a = 1 := by omega
    have b' : b = 0 ∨ b = 1 := by omega
    rcases a' with rfl|rfl <;> rcases b' with rfl|rfl <;> decide
  have lt : x < k := by unfold k; omega
  have low : x < k - 1 := by unfold k; omega
  have H : B 1024 x := by unfold B; omega
  have left := f lt
  have right := s lt
  have S : Scalar.value snd x = b := by simp [x,snd]
  have F : Scalar.value fst x = a := by simp [x,fst]
  have test := subHit (k:=k) le_rfl (constHit lt (n:=2) (by unfold k; omega))
    (chain right (i (by rw [S]; unfold k; omega))) (by simp [lit])
      (by simp only [comp, inc, S]; omega)
  have flag : B 512 (Scalar.value (sub (lit 2) (comp inc snd)) x) := by
    simp only [sub_value, lit, comp, inc, S]
    unfold B
    omega
  apply branch (k:=k) le_rfl H test flag
  · exact both (chain left (i (by rw [F]; unfold k; omega))) (constHit lt (by unfold k; omega))
  · exact both (chain (f low) (i (by rw [F]; unfold k; omega))) (constHit low (by unfold k; omega))
  · intro _
    have m : Nat.pair (a+1) 0 < 16 := by
      have u : a = 0 ∨ a = 1 := by omega
      rcases u with rfl|rfl <;> decide
    simp only [pair, comp, inc, lit, F]
    apply ok (bound H _ ) (cap (k:=k) le_rfl 2048 (by decide))
    exact grow (bound (show B 4 0 from (by decide : 0 < 2^4)) m) (by decide)
  · intro _
    exact both left (chain right (i (by rw [S]; unfold k; omega)))

theorem halves {k x : Nat} (kB : 2^2050 ≤ k) (hx : x ≤ 3) : Hit k (divide 2) x := by
  have t : 2^2049 + x ≤ k := by
    have y := (Nat.pow_le_pow_right (by decide) (by decide : 2050 ≤ 2050)).trans kB
    rw [pow_succ] at y
    omega
  apply chain (both (constHit (by omega) (n:=0) (by omega)) (idHit (by omega)))
  simp only [pair, lit, arg, id_eq]
  apply loopHit _ _ _ (2^2049) _ (show B 256 (Nat.pair 0 0) from (by decide : Nat.pair 0 0 < 2^256))
    (by omega) (by decide) t
  · intro j hj
    have r : ((Scalar.value (divideStep 2))^[j]) (Nat.pair 0 0) = Nat.pair (j/2) (j%2) := by
      have h := divide_value 2 rfl j
      simpa only [divide, comp, repeatStep, pair, lit, arg, id_eq, Nat.unpair_pair, show Nat.pair 0 0 = 0 by rfl] using h
    rw [r]
    exact smallDivision _ _ (by omega) (by omega)
  · intro j hj
    have r : ((Scalar.value (divideStep 2))^[j]) (Nat.pair 0 0) = Nat.pair (j/2) (j%2) := by
      have h := divide_value 2 rfl j
      simpa only [divide, comp, repeatStep, pair, lit, arg, id_eq, Nat.unpair_pair, show Nat.pair 0 0 = 0 by rfl] using h
    rw [r]
    exact bound (show B 128 (j/2) from (by unfold B; omega)) (show B 128 (j%2) from (by unfold B; omega))

private theorem equalHit {k x : Nat} (h : 2^2049 ≤ k) (hx : B 256 x) : Hit k equalFlag x := by
  have X := ok hx (cap h 256 (by decide))
  have t : x + 1 < 2^512 :=
    (Nat.succ_le_of_lt hx).trans_lt (Nat.pow_lt_pow_right (by decide) (by decide : 256 < 512))
  have lt := ok (show B 512 (x+1) from t) (cap h 512 (by decide))
  have low : x < k-1 := by omega
  have flag : B 512 (Scalar.value (comp fst inc) x) := leftB t
  exact branch h (grow hx (by decide)) (chain (i X) (f lt)) flag (constHit X (by omega))
    (constHit low (by omega)) (fun _ => ok (bound (grow hx (by decide : 256 ≤ 1024))
      (small (by decide) (by simp [lit, Nat.pair]))) (cap h 2048 (by decide)))
    (fun _ => constHit X (by omega))

theorem lessHit {k a b : Nat} (h : 2^2049 ≤ k) (ha : B 64 a) (hb : B 64 b) :
    Hit k lessFlag (Nat.pair a b) := by
  have px := bound ha hb
  have X := ok px (cap h 128 (by decide))
  have t : B 128 b.succ :=
    (Nat.succ_le_of_lt hb).trans_lt (Nat.pow_lt_pow_right (by decide) (by decide : 64 < 128))
  have n := chain (s X) (i ((Nat.unpair_right_le _).trans_lt X))
  have pp := bound (grow ha (by decide : 64 ≤ 128)) t
  have p := ok pp (cap h 256 (by decide))
  have r : B 256 (Nat.pair a b.succ).succ := by
    have a' : B 127 a := grow ha (by decide)
    have b' : B 127 b.succ :=
      (Nat.succ_le_of_lt hb).trans_lt (Nat.pow_lt_pow_right (by decide) (by decide : 64 < 127))
    exact (Nat.succ_le_of_lt (bound a' b')).trans_lt
      (Nat.pow_lt_pow_right (by decide) (by decide : 127+127 < 256))
  have up := both (f X) n
  have warn := chain up (i (by simpa only [pair, fst, comp, snd, inc, Nat.unpair_pair] using p))
  have stage := chain warn (s (by
    simpa only [comp, pair, fst, snd, inc, Nat.unpair_pair] using (ok r (cap h 256 (by decide)))))
  have out := both stage n
  apply chain out
  apply equalHit h
  simp only [pair, fst, snd, comp, inc, Nat.unpair_pair]
  have u : B 128 (Nat.pair a b.succ).succ.unpair.2 := by
    let x := (Nat.pair a b.succ).succ
    have bnd := Nat.max_sq_add_min_le_pair x.unpair.1 x.unpair.2
    rw [Nat.pair_unpair] at bnd
    have high : x < (2^128)^2 := by rw [← pow_mul]; exact r
    have l : max x.unpair.1 x.unpair.2 < 2^128 := by
      by_contra! too
      exact (Nat.pow_le_pow_left too 2).not_gt (by omega)
    exact (max_lt_iff.mp l).2
  exact bound u t

#print axioms lessHit
#print axioms addHit
end D5.S0.Rewriting.P4Radix.LoadCheck
