import Leaf
set_option autoImplicit false
set_option exponentiation.threshold 4096
namespace D5.S0.Rewriting.P4Radix.LoadCheck
open Nat.Partrec (Code)
open ImportWord (word bit plus plus_value trim split_word limit_succ)
open private Scalar Scalar.code Scalar.value Scalar.correct fst snd arg lit inc comp pair
  add add_value divide divide_value from D5.S0.Rewriting.TypedSKRunCode
open private ripple ripple_value from BitsAdd

theorem blockB (d p : Nat) (g : Nat → Nat) (h : ∀ j, B p (g j)) :
    B (p * 2^d) (Digits.block d g) := by
  induction d generalizing g with
  | zero => simpa [Digits.block] using h 0
  | succ d ih =>
    rw [Digits.block, pow_succ, ← Nat.mul_assoc, Nat.mul_two]
    exact bound (ih g h) (ih _ (fun j => h _))

theorem bitsB (d : Nat) (h : d ≤ 6) (x : Nat) : B 64 (word d x) := by
  have b := blockB d 1 (bit x) (fun j => Nat.mod_lt _ (by decide))
  exact grow b (by rw [one_mul]; exact Nat.pow_le_pow_right (by decide) h)

theorem b0 (p : Nat) : B p 0 := by unfold B; positivity
theorem b1 (p : Nat) (h : 0 < p) : B p 1 := small h le_rfl
theorem b64 {n : Nat} (h : n ≤ 64) : B 64 n := h.trans_lt (by decide)

theorem left {k x : Nat} {u : Scalar} (h : Hit k u x) (b : Scalar.value u x < k) :
    Hit k (comp fst u) x := chain h (f b)
theorem right {k x : Nat} {u : Scalar} (h : Hit k u x) (b : Scalar.value u x < k) :
    Hit k (comp snd u) x := chain h (s b)
theorem subL {k x : Nat} (h : x < k) : x.unpair.1 < k := (Nat.unpair_left_le _).trans_lt h
theorem subR {k x : Nat} (h : x < k) : x.unpair.2 < k := (Nat.unpair_right_le _).trans_lt h

theorem rippleHit (d x y c : Nat) (depth : d ≤ 6)
    (hx : x < ImportWord.limit d) (hy : y < ImportWord.limit d) (hc : c ≤ 1) :
    Hit (2^2050) (ripple d) (Nat.pair (word d x) (Nat.pair (word d y) c)) := by
  induction d generalizing x y c with
  | zero =>
    let n := Nat.pair (word 0 x) (Nat.pair (word 0 y) c)
    have h : n < 2^2050 := grow (bound (grow (bitsB 0 depth x) (by decide : 64 ≤ 128))
      (bound (bitsB 0 depth y) (b64 (by omega)))) (by decide : 256 ≤ 2050)
    have f1 : Scalar.value fst n ≤ 1 := by
      simp only [n, fst, Nat.unpair_pair, word, Digits.block, bit]
      omega
    have f2 : Scalar.value (comp fst snd) n ≤ 1 := by
      simp only [n, comp, fst, snd, Nat.unpair_pair, word, Digits.block, bit]
      omega
    have f3 : Scalar.value (comp snd snd) n ≤ 1 := by simpa [n, comp, snd] using hc
    have a := addHit (k:=2^2050) (by decide) (f h) (left (s h) (subR h)) (by omega) (by omega)
    have v := addHit (k:=2^2050) (by decide) a (right (s h) (subR h)) (by rw [add_value]; omega) (by omega)
    have b : Scalar.value (add (add fst (comp fst snd)) (comp snd snd)) n ≤ 3 := by
      rw [add_value, add_value]
      omega
    apply chain (chain v (halves le_rfl b))
    have l : Scalar.value (comp (divide 2) (add (add fst (comp fst snd)) (comp snd snd))) n < 2^2050 := by
      simp only [comp] at f2 f3
      simp only [comp, divide_value 2 rfl, add_value]
      exact grow (bound (b64 (by omega)) (b64 (by omega))) (by decide : 128 ≤ 2050)
    exact both (s l) (f l)
  | succ d ih =>
    let n := Nat.pair (word (d+1) x) (Nat.pair (word (d+1) y) c)
    let lo := pair (comp fst fst) (pair (comp fst (comp fst snd)) (comp snd snd))
    let hi := pair (comp snd (comp fst snd)) (pair (comp snd (comp fst (comp snd snd))) (comp snd fst))
    have nd : B 256 n := bound (grow (bitsB _ depth x) (by decide : 64 ≤ 128))
      (bound (bitsB _ depth y) (b64 (by omega)))
    have h : n < 2^2050 := grow nd (by decide)
    have pos := ImportWord.positive d
    have d' : d ≤ 6 := by omega
    have l := both (left (f h) (subL h))
      (both (left (left (s h) (subR h)) (subL (subR h))) (right (s h) (subR h)))
    have lval : Scalar.value lo n = Nat.pair (word d (x%ImportWord.limit d))
        (Nat.pair (word d (y%ImportWord.limit d)) c) := by
      simp only [lo, n, comp, pair, fst, snd, Nat.unpair_pair, split_word, trim]
    have low : Hit (2^2050) (ripple d) (Scalar.value lo n) := by
      rw [lval]
      exact ih _ _ _ d' (Nat.mod_lt _ pos) (Nat.mod_lt _ pos) hc
    have ll := chain l low
    let carry := (x%ImportWord.limit d + y%ImportWord.limit d + c)/ImportWord.limit d
    have cc : carry ≤ 1 := by
      have c1 := Nat.mod_lt x pos
      have c2 := Nat.mod_lt y pos
      unfold carry
      apply Nat.le_of_lt_succ
      rw [Nat.div_lt_iff_lt_mul pos]
      omega
    have v : Scalar.value (comp (ripple d) lo) n =
        Nat.pair (word d (x%ImportWord.limit d + y%ImportWord.limit d + c)) carry := by
      rw [show Scalar.value (comp (ripple d) lo) n = Scalar.value (ripple d) (Scalar.value lo n) from rfl, lval]
      exact ripple_value _ _ _ _ (Nat.mod_lt _ pos) (Nat.mod_lt _ pos)
    have loB : B 128 (Scalar.value (comp (ripple d) lo) n) := by
      rw [v]
      exact bound (bitsB _ d' _) (b64 (by omega))
    have inter : B 512 (Scalar.value (pair (comp (ripple d) lo) arg) n) :=
      bound (grow loB (by decide : 128 ≤ 256)) nd
    have p : Scalar.value (pair (comp (ripple d) lo) arg) n < 2^2050 := grow inter (by decide)
    have t := both (right (left (s p) (subR p)) (subL (subR p)))
      (both (right (left (right (s p) (subR p)) (subR (subR p))) (subL (subR (subR p))))
        (right (f p) (subL p)))
    have equal : Scalar.value hi (Scalar.value (pair (comp (ripple d) lo) arg) n) =
        Nat.pair (word d (x/ImportWord.limit d)) (Nat.pair (word d (y/ImportWord.limit d)) carry) := by
      rw [show Scalar.value (pair (comp (ripple d) lo) arg) n = Nat.pair (Scalar.value (comp (ripple d) lo) n) n from rfl, v]
      simp only [hi, comp, fst, snd, pair, Nat.unpair_pair, n, split_word]
    rw [limit_succ] at hx hy
    have xh := (Nat.div_lt_iff_lt_mul pos).mpr hx
    have yh := (Nat.div_lt_iff_lt_mul pos).mpr hy
    have high : Hit (2^2050) (ripple d) (Scalar.value hi (Scalar.value (pair (comp (ripple d) lo) arg) n)) := by
      rw [equal]
      exact ih _ _ _ d' xh yh cc
    have hiB : B 128 (Scalar.value (comp (ripple d) hi) (Scalar.value (pair (comp (ripple d) lo) arg) n)) := by
      rw [show Scalar.value (comp (ripple d) hi) (Scalar.value (pair (comp (ripple d) lo) arg) n) = Scalar.value (ripple d) (Scalar.value hi (Scalar.value (pair (comp (ripple d) lo) arg) n)) from rfl, equal, ripple_value _ _ _ _ xh yh]
      have c2 : (x / ImportWord.limit d + y / ImportWord.limit d + carry) / ImportWord.limit d ≤ 1 := by
        apply Nat.le_of_lt_succ
        rw [Nat.div_lt_iff_lt_mul pos]
        omega
      exact bound (bitsB _ d' _) (b64 (by omega))
    have q : Nat.pair (Scalar.value (comp (ripple d) lo) n) (Scalar.value (comp (ripple d) hi) (Scalar.value (pair (comp (ripple d) lo) arg) n)) < 2^2050 := grow (bound loB hiB) (by decide : 256 ≤ 2050)
    have all := chain (both ll (idHit h)) (both (f p) (chain t high))
    have qo : Scalar.value (pair fst (comp (ripple d) hi)) (Scalar.value (pair (comp (ripple d) lo) arg) n) < 2^2050 := by
      rw [show Scalar.value (pair fst (comp (ripple d) hi)) (Scalar.value (pair (comp (ripple d) lo) arg) n) = Nat.pair (Scalar.value fst (Scalar.value (pair (comp (ripple d) lo) arg) n)) (Scalar.value (comp (ripple d) hi) (Scalar.value (pair (comp (ripple d) lo) arg) n)) from rfl]
      rw [show Scalar.value fst (Scalar.value (pair (comp (ripple d) lo) arg) n) = Scalar.value (comp (ripple d) lo) n by simp only [fst, pair, Nat.unpair_pair]]
      exact q
    exact chain all (both (both (left (f qo) (subL qo)) (left (s qo) (subR qo))) (right (s qo) (subR qo)))

theorem plusHit (d x y : Nat) (hd : d ≤ 6) :
    Hit (2^2050) (plus d) (Nat.pair (word d x) (word d y)) := by
  let a := Nat.pair (word d x) (word d y)
  have h : a < 2^2050 := grow (bound (bitsB _ hd x) (bitsB _ hd y)) (by decide : 128 ≤ 2050)
  have pre := both (f h) (both (s h) (constHit h (by decide) (n:=0)))
  have z := rippleHit d (x%ImportWord.limit d) (y%ImportWord.limit d) 0 hd
    (Nat.mod_lt _ (ImportWord.positive d)) (Nat.mod_lt _ (ImportWord.positive d)) (by decide)
  rw [trim, trim] at z
  have run := chain pre (by simpa only [pair, fst, snd, lit, a, Nat.unpair_pair] using z)
  apply chain run
  apply f
  simp only [comp, pair, fst, snd, lit, a, Nat.unpair_pair]
  rw [← trim d x, ← trim d y, ripple_value _ _ _ _ (Nat.mod_lt _ (ImportWord.positive d))
    (Nat.mod_lt _ (ImportWord.positive d))]
  have u : (x%ImportWord.limit d + y%ImportWord.limit d + 0)/ImportWord.limit d ≤ 1 := by
    have h1 := Nat.mod_lt x (ImportWord.positive d)
    have h2 := Nat.mod_lt y (ImportWord.positive d)
    apply Nat.le_of_lt_succ
    rw [Nat.div_lt_iff_lt_mul (ImportWord.positive d)]
    omega
  exact grow (bound (bitsB _ hd _) (b64 (by omega))) (by decide : 128 ≤ 2050)

#print axioms plusHit
end D5.S0.Rewriting.P4Radix.LoadCheck
