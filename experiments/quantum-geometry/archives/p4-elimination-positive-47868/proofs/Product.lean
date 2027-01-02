import BitsAdd
set_option autoImplicit false
namespace D5.S0.Rewriting.P4Radix.ImportWord

open private Scalar Scalar.code Scalar.value Scalar.correct fst snd arg lit inc comp pair
  repeatStep dispatch dispatch_value from D5.S0.Rewriting.TypedSKRunCode
open private slide slide_value from Digits
open private pull drop_value from Window

theorem zero (d : Nat) : word d 0 = 0 := by
  induction d with
  | zero => rfl
  | succ d ih => rw [split_word, Nat.zero_div, ih]; rfl

private theorem timesTwo (x : Nat) : Digits.place 0 (bit x) = bit (2*x) := by
  funext i
  cases i with
  | zero => simp [bit, Digits.place]
  | succ i =>
    simp only [bit, Digits.place, pow_succ', ← Nat.div_div_eq_div_mul, Nat.mul_div_cancel_left _ (by decide : 0 < 2)]

private def cycle (d : Nat) : Scalar :=
  let x := comp fst fst
  let y := comp snd fst
  let lo := comp (slide d) (pair (lit 0) x)
  let hi := comp (pull d) (pair y (lit 0))
  let addend := dispatch (comp snd hi) (lit 0) x
  pair (pair (comp fst lo) (comp fst hi)) (comp (plus d) (pair snd addend))

private theorem cycle_value (d x y z : Nat) (hy : y < limit d) :
    Scalar.value (cycle d) (Nat.pair (Nat.pair (word d x) (word d y)) (word d z)) =
      Nat.pair (Nat.pair (word d (2*x)) (word d (y/2))) (word d (z+x*(y%2))) := by
  have high : bit y (2^d) = 0 := by simp [bit, Nat.div_eq_of_lt (show y < 2^(2^d) from hy)]
  have next : (fun i => bit y (i+1)) = bit (y/2) := by
    funext i
    simp only [bit, pow_succ', Nat.div_div_eq_div_mul]
  have choice : (if bit y 0 = 0 then 0 else word d x) = word d (x*(y%2)) := by
    simp only [bit, pow_zero, Nat.div_one]
    by_cases h : y%2 = 0
    · simp [h, zero]
    · have h1 : y%2 = 1 := by omega
      simp [h1]
  simp only [word] at choice
  simp only [cycle, pair, comp, fst, snd, lit, Nat.unpair_pair, dispatch_value, word,
    slide_value, drop_value _ _ _ high, timesTwo, next, choice]
  exact congrArg (Nat.pair _) (plus_value d z (x*(y%2)))

private theorem product_loop (d x y k : Nat) (hy : y < limit d) :
    ((Scalar.value (cycle d))^[k]) (Nat.pair (Nat.pair (word d x) (word d y)) 0) =
      Nat.pair (Nat.pair (word d (x*2^k)) (word d (y/2^k))) (word d (x*(y%2^k))) := by
  induction k with
  | zero => simp only [Function.iterate_zero_apply, pow_zero, Nat.mul_one, Nat.div_one, Nat.mod_one, Nat.mul_zero, zero]
  | succ k ih =>
    have small := (Nat.div_le_self y (2^k)).trans_lt hy
    rw [Function.iterate_succ_apply', ih, cycle_value _ _ _ _ small, pow_succ,
      ← Nat.div_div_eq_div_mul, Nat.mod_mul]
    simp only [Nat.mul_assoc, Nat.mul_comm 2, Nat.mul_add]

def product (d : Nat) : Scalar :=
  comp snd (comp (repeatStep (cycle d)) (pair (pair arg (lit 0)) (lit (2^d))))

theorem product_value (d x y : Nat) (hy : y < limit d) :
    Scalar.value (product d) (Nat.pair (word d x) (word d y)) = word d (x*y) := by
  simp only [product, comp, snd, repeatStep, pair, lit, arg, id_eq, Nat.unpair_pair,
    product_loop d x y _ hy, Nat.mod_eq_of_lt (show y < 2^(2^d) from hy)]

#print axioms product_value
end D5.S0.Rewriting.P4Radix.ImportWord
