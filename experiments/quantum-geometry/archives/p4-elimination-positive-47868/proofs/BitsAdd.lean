import Ingress
set_option autoImplicit false

namespace D5.S0.Rewriting.P4Radix.ImportWord
open Nat.Partrec (Code)
open private Scalar Scalar.code Scalar.value Scalar.correct fst snd arg lit inc comp pair
  add add_value divide divide_value from D5.S0.Rewriting.TypedSKRunCode

def limit (d : Nat) : Nat := 2 ^ (2^d)
def bit (x i : Nat) : Nat := x / 2^i % 2
def word (d x : Nat) : Nat := Digits.block d (bit x)

theorem split_word (d x : Nat) : word (d+1) x = Nat.pair (word d x) (word d (x / limit d)) := by
  simp only [word, Digits.block, bit, limit, pow_add]
  congr 2
  funext i
  simp only [bit, Nat.div_div_eq_div_mul]

theorem limit_succ (d : Nat) : limit (d+1) = limit d * limit d := by
  simp only [limit, Nat.pow_succ 2, pow_mul, pow_two]

theorem positive (d : Nat) : 0 < limit d := by unfold limit; positivity

theorem trim (d x : Nat) : word d (x % limit d) = word d x := by
  induction d generalizing x with
  | zero => simp [word, Digits.block, bit, limit]
  | succ d ih =>
    rw [split_word, split_word d x, limit_succ, Nat.mod_mul_right_div_self, ih]
    congr 1
    rw [← ih (x % (limit d * limit d)), Nat.mod_mul_right_mod, ih]

/-- Packed low part and a carry, with the least significant half first. -/
private def ripple : Nat → Scalar
  | 0 =>
    let sum := add (add fst (comp fst snd)) (comp snd snd)
    comp (pair snd fst) (comp (divide 2) sum)
  | d+1 =>
    let lo := comp (ripple d) (pair (comp fst fst)
      (pair (comp fst (comp fst snd)) (comp snd snd)))
    let hi := comp (ripple d) (pair (comp snd (comp fst snd))
      (pair (comp snd (comp fst (comp snd snd))) (comp snd fst)))
    let join := pair (pair (comp fst fst) (comp fst snd)) (comp snd snd)
    comp join (comp (pair fst hi) (pair lo arg))

private theorem ripple_value (d x y c : Nat) (hx : x < limit d) (hy : y < limit d) :
    Scalar.value (ripple d) (Nat.pair (word d x) (Nat.pair (word d y) c)) =
      Nat.pair (word d (x+y+c)) ((x+y+c)/limit d) := by
  induction d generalizing x y c with
  | zero =>
    simp only [limit, pow_zero, pow_one] at hx hy
    simp [ripple, comp, pair, fst, snd, divide_value 2 rfl, add_value, word, Digits.block,
      bit, limit, Nat.mod_eq_of_lt hx, Nat.mod_eq_of_lt hy]
  | succ d ih =>
    rw [limit_succ] at hx hy
    have pos := positive d
    have lowx := Nat.mod_lt x pos
    have lowy := Nat.mod_lt y pos
    have highx : x / limit d < limit d := (Nat.div_lt_iff_lt_mul pos).mpr hx
    have highy : y / limit d < limit d := (Nat.div_lt_iff_lt_mul pos).mpr hy
    have addHigh : x / limit d + y / limit d + (x % limit d + y % limit d + c) / limit d =
        (x+y+c) / limit d := by
      rw [Nat.add_comm, ← Nat.add_mul_div_left _ _ pos]
      congr 1
      rw [Nat.mul_add]
      have a := Nat.mod_add_div x (limit d)
      have b := Nat.mod_add_div y (limit d)
      omega
    have addLow : word d (x % limit d + y % limit d + c) = word d (x+y+c) := by
      rw [← trim d (x % limit d + y % limit d + c), ← trim d (x+y+c)]
      congr 1
      simp only [Nat.add_mod, Nat.mod_mod]
    simp only [ripple, comp, pair, fst, snd, arg, id_eq, Nat.unpair_pair, split_word]
    rw [← trim d x, ← trim d y, ih _ _ c lowx lowy, addLow]
    simp only [Nat.unpair_pair]
    rw [ih _ _ _ highx highy, addHigh, limit_succ, ← Nat.div_div_eq_div_mul]
    simp only [Nat.unpair_pair]

def plus (d : Nat) : Scalar := comp fst (comp (ripple d) (pair fst (pair snd (lit 0))))

theorem plus_value (d x y : Nat) :
    Scalar.value (plus d) (Nat.pair (word d x) (word d y)) = word d (x+y) := by
  have a := ripple_value d (x%limit d) (y%limit d) 0 (Nat.mod_lt _ (positive d)) (Nat.mod_lt _ (positive d))
  rw [trim, trim, Nat.add_zero] at a
  simp only [plus, comp, fst, snd, lit, pair, Nat.unpair_pair, a]
  rw [← trim d (x % limit d + y % limit d), ← trim d (x+y), Nat.add_mod x y]

#print axioms plus_value
end D5.S0.Rewriting.P4Radix.ImportWord
