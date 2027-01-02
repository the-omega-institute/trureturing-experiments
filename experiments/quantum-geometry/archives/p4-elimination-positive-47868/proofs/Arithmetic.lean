import Shift
set_option autoImplicit false
set_option exponentiation.threshold 4096
namespace D5.S0.Rewriting.P4Radix.LoadCheck
open Nat.Partrec (Code)
open ImportWord (word bit plus plus_value trim split_word limit_succ product product_value zero convert convert_value)
open private Scalar Scalar.code Scalar.value Scalar.correct fst snd arg lit inc comp pair
  repeatStep dispatch dispatch_value from D5.S0.Rewriting.TypedSKRunCode
open private slide slide_value from Digits
open private pull drop_value from Window
open private cycle cycle_value product_loop from Product
open private lessFlag lessFlag_value from PairBoundaryCode
open private shell shell_value extend extend_word merge merge_value from Convert01

theorem cycleHit (d x y z : Nat) (h : d ≤ 6) (hy : y < ImportWord.limit d) :
    Hit (2^2050) (cycle d) (Nat.pair (Nat.pair (word d x) (word d y)) (word d z)) := by
  let n := Nat.pair (Nat.pair (word d x) (word d y)) (word d z)
  let L := comp (slide d) (pair (lit 0) (comp fst fst))
  let R := comp (pull d) (pair (comp snd fst) (lit 0))
  let a := dispatch (comp snd R) (lit 0) (comp fst fst)
  have xb := bitsB d h x
  have yb := bitsB d h y
  have zb := bitsB d h z
  have nb : B 256 n := bound (bound xb yb) (grow zb (by decide : 64 ≤ 128))
  have X : n < 2^2050 := grow nb (by decide)
  have high : bit y (2^d) = 0 := by simp [bit, Nat.div_eq_of_lt (show y < 2^(2^d) from hy)]
  have hl : Hit (2^2050) L n := by
    apply chain (both (constHit X (by decide)) (left (f X) (subL X)))
    simp only [n, pair, lit, comp, fst, Nat.unpair_pair, word]
    exact slideHit d h 0 (by decide) _ (fun i => by unfold bit; omega)
  have hr : Hit (2^2050) R n := by
    apply chain (both (right (f X) (subL X)) (constHit X (by decide)))
    simp only [n, pair, lit, comp, fst, snd, Nat.unpair_pair, word]
    rw [← high]
    exact pullHit d h _ (fun i => by unfold bit; omega)
  have leftB' : Scalar.value L n < 2^2050 := by
    simp only [L, n, pair, comp, lit, fst, Nat.unpair_pair, word, slide_value]
    have z' : B 64 (Digits.block d (Digits.place 0 (bit x))) := by
      apply grow (blockB d 1 _ (fun j => ?_)) (by rw [one_mul]; exact Nat.pow_le_pow_right (by decide) h)
      cases j with
      | zero => exact b0 _
      | succ j => exact Nat.mod_lt _ (by decide)
    exact grow (bound z' (b64 (by unfold bit; omega))) (by decide : 128 ≤ 2050)
  have rightB' : Scalar.value R n < 2^2050 := by
    simp only [R, n, pair, comp, lit, fst, snd, Nat.unpair_pair, word, drop_value _ _ _ high]
    have z' : B 64 (Digits.block d (fun i => bit y (i+1))) := by
      apply grow (blockB d 1 _ (fun i => Nat.mod_lt _ (by decide))) (by rw [one_mul]; exact Nat.pow_le_pow_right (by decide) h)
    exact grow (bound z' (b64 (by unfold bit; omega))) (by decide : 128 ≤ 2050)
  have aH : Hit (2^2050) a n := by
    apply dispatchHit (by decide) (grow nb (by decide)) (right hr rightB')
    · simp only [R, n, pair, comp, lit, fst, snd, Nat.unpair_pair, word, drop_value _ _ _ high]
      exact grow (b64 (by unfold bit; omega)) (by decide)
    · intro _
      exact ⟨constHit X (by decide), b0 _⟩
    · intro _
      refine ⟨left (f X) (subL X), ?_⟩
      simp only [comp, fst, n, Nat.unpair_pair]
      exact grow xb (by decide)
  have addend : Scalar.value a n = word d (x*(y%2)) := by
    simp only [a, R, dispatch_value, n, pair, comp, lit, fst, snd, Nat.unpair_pair, word,
      drop_value _ _ _ high, bit, pow_zero, Nat.div_one]
    by_cases e : y%2 = 0
    · simp only [e, ite_true, Nat.mul_zero]
      exact (zero d).symm
    · have e1 : y%2 = 1 := by omega
      simp [e1]
  have plusH : Hit (2^2050) (plus d) (Scalar.value (pair snd a) n) := by
    rw [show Scalar.value (pair snd a) n = Nat.pair (word d z) (Scalar.value a n) by simp only [pair, snd, n, Nat.unpair_pair], addend]
    exact plusHit d _ _ h
  exact both (both (left hl leftB') (left hr rightB')) (chain (both (s X) aH) plusH)

theorem productHit (d x y : Nat) (h : d ≤ 6) (hy : y < ImportWord.limit d) :
    Hit (2^4096) (product d) (Nat.pair (word d x) (word d y)) := by
  let input := Nat.pair (word d x) (word d y)
  let a := Nat.pair input 0
  have b : B 128 input := bound (bitsB _ h _) (bitsB _ h _)
  have ab : B 256 a := bound b (b0 _)
  have X : input < 2^4096 := grow b (by decide)
  have count : 2^d ≤ 64 := Nat.pow_le_pow_right (by decide) h
  have pre := both (both (idHit X) (constHit X (n:=0) (by decide))) (constHit X (n:=2^d) (by omega))
  have run : Hit (2^4096) (repeatStep (cycle d)) (Nat.pair a (2^d)) := by
    apply loopHit _ _ _ (2^2050) _ ab count (by decide) (by omega)
    · intro j _
      rw [show a = _ from rfl, product_loop d x y j hy]
      exact cycleHit _ _ _ _ h ((Nat.div_le_self y (2^j)).trans_lt hy)
    · intro j _
      rw [show a = _ from rfl, product_loop d x y j hy]
      exact bound (bound (bitsB _ h _) (bitsB _ h _)) (grow (bitsB _ h _) (by decide : 64 ≤ 128))
  apply chain (chain pre run)
  apply s
  simp only [comp, pair, arg, lit, id_eq, repeatStep, Nat.unpair_pair, input]
  rw [product_loop d x y _ hy]
  exact grow (bound (bound (bitsB _ h _) (bitsB _ h _)) (grow (bitsB _ h _) (by decide : 64 ≤ 128))) (by decide : 256 ≤ 4096)

#print axioms productHit
end D5.S0.Rewriting.P4Radix.LoadCheck
