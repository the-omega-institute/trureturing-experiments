import StreamRequest
import Convert01

set_option autoImplicit false
namespace D5.S0.Rewriting.P4WideDigits

open P4Radix
open P4Radix.ImportWord (word bit limit limit_succ positive split_word trim zero plus plus_value convert convert_value)
open private Scalar Scalar.value arg lit fst snd inc comp pair dispatch dispatch_value
  from D5.S0.Rewriting.TypedSKRunCode
open private block_eq slide slide_value from Digits
open private ripple ripple_value from BitsAdd

private theorem bit_eq (n i : Nat) : bit n i = (n.testBit i).toNat := by
  rw [Nat.testBit_eq_decide_div_mod_eq]
  unfold bit
  have rem := Nat.mod_lt (n / 2^i) (by decide : 0 < 2)
  by_cases h : n / 2^i % 2 = 1
  · simp [h]
  · simp [h]; omega

private def inv : Nat → Scalar
  | 0 => dispatch arg (lit 1) (lit 0)
  | d+1 => pair (comp (inv d) fst) (comp (inv d) snd)

private theorem inv_block (d : Nat) (f : Nat → Nat) (bits : ∀ i, f i < 2) :
    Scalar.value (inv d) (Digits.block d f) = Digits.block d (fun i => 1 - f i) := by
  induction d generalizing f with
  | zero =>
    simp only [inv, Digits.block, dispatch_value, arg, id_eq, lit]
    have h := bits 0
    split <;> omega
  | succ d ih =>
    simp only [inv, Digits.block, comp, pair, fst, snd, Nat.unpair_pair]
    rw [ih f bits, ih (fun i => f (2^d+i)) (fun i => bits _)]

private theorem block_congr (d : Nat) (f g : Nat → Nat) (h : ∀ i < 2^d, f i = g i) :
    Digits.block d f = Digits.block d g := by
  induction d generalizing f g with
  | zero => exact h 0 (by decide)
  | succ d ih =>
    simp only [Digits.block]
    congr 1
    · apply ih
      intro i b
      apply h
      rw [pow_succ]
      omega
    · apply ih
      intro i b
      apply h
      rw [pow_succ]
      omega

private theorem inv_word (d n : Nat) (hn : n < limit d) :
    Scalar.value (inv d) (word d n) = word d (limit d-(n+1)) := by
  rw [word, inv_block d (bit n) (fun i => Nat.mod_lt _ (by decide))]
  apply block_congr
  intro i bound
  have shape := Nat.testBit_two_pow_sub_succ hn i
  simp only [bound, decide_true, Bool.true_and] at shape
  rw [bit_eq, bit_eq, limit, shape]
  cases n.testBit i <;> decide

/-- (low difference, carry). The carry is set exactly when subtraction
has no borrow. Both numbers are supplied as bounded binary trees. -/
def subtract (d : Nat) : Scalar := comp (ripple d) (pair fst (pair (comp (inv d) snd) (lit 1)))

theorem subtract_value (d x y : Nat) (hx : x < limit d) (hy : y < limit d) :
    Scalar.value (subtract d) (Nat.pair (word d x) (word d y)) =
      Nat.pair (word d (if y ≤ x then x-y else limit d+x-y)) (if y ≤ x then 1 else 0) := by
  have diffSmall : limit d - (y+1) < limit d := by omega
  simp only [subtract, comp, pair, fst, snd, lit, Nat.unpair_pair, inv_word _ _ hy,
    ripple_value _ _ _ _ hx diffSmall]
  have pos := positive d
  by_cases noBorrow : y ≤ x
  · have sum : x + (limit d - (y+1)) + 1 = x-y+limit d := by omega
    have low : x-y < limit d := by omega
    rw [sum, ite_eq_left noBorrow, ite_eq_left noBorrow, ← trim d (x-y+limit d),
      Nat.add_mod_right, trim, Nat.add_div_right _ pos, Nat.div_eq_of_lt low]
  · have low : x + (limit d - (y+1)) + 1 < limit d := by omega
    have eq : x + (limit d - (y+1)) + 1 = limit d+x-y := by omega
    rw [ite_eq_right noBorrow, ite_eq_right noBorrow, Nat.div_eq_of_lt low, eq]

private theorem shifted (x b : Nat) (hb : b < 2) :
    Digits.place b (bit x) = bit (2*x+b) := by
  funext i
  cases i with
  | zero =>
    simp only [Digits.place, bit, pow_zero, Nat.div_one]
    omega
  | succ i =>
    simp only [Digits.place, bit, pow_succ', ← Nat.div_div_eq_div_mul]
    have f : (2*x+b)/2 = x := by omega
    rw [f]

/-- Shift a single bit into the low end, in the same bounded block. -/
def shiftIn (d : Nat) : Scalar := comp fst (slide d)

theorem shift_value (d x b : Nat) (hb : b < 2) :
    Scalar.value (shiftIn d) (Nat.pair b (word d x)) = word d (2*x+b) := by
  simp only [shiftIn, comp, word, slide_value, fst, Nat.unpair_pair, shifted _ _ hb]

/-- Fixed-index projection, generated from the index and public depth. -/
def readAt : Nat → Nat → Scalar
  | 0, _ => arg
  | d+1, i =>
    if i < 2^d then comp (readAt d i) fst else comp (readAt d (i-2^d)) snd

theorem read_at (d i : Nat) (f : Nat → Nat) (hi : i < 2^d) :
    Scalar.value (readAt d i) (Digits.block d f) = f i := by
  induction d generalizing i f with
  | zero =>
    have : i = 0 := by simpa using hi
    subst i
    rfl
  | succ d ih =>
    rw [pow_succ] at hi
    by_cases low : i < 2^d
    · simp [readAt, low, Digits.block, comp, fst, ih _ _ low]
    · simp only [readAt, low, ite_false, Digits.block, comp, snd, Nat.unpair_pair,
        ih _ _ (show i - 2^d < 2^d by omega)]
      congr 1
      omega

#print axioms subtract_value
#print axioms shift_value
#print axioms read_at
end D5.S0.Rewriting.P4WideDigits
