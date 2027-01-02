import CyclePrepared

set_option autoImplicit false
namespace D5.S0.Rewriting.P4CyclePackedBits

open Nat.Partrec (Code)
open P4Radix
open P4Radix.ImportWord (word bit limit convert convert_value)
open P4WideDigits (readAt read_at)
open private Scalar Scalar.code Scalar.value Scalar.correct comp pair fst snd lit arg
  dispatch dispatch_value sub sub_value from D5.S0.Rewriting.TypedSKRunCode
open private lessFlag lessFlag_value from PairBoundaryCode
open private bit_eq from WideDigits

/-- Read a dynamic position from the balanced bit block. No arithmetic
divides the full numerical mark bitmap. -/
def readIndex : Nat → Scalar
  | 0 => snd
  | d+1 =>
    let left := comp (readIndex d) (pair fst (comp fst snd))
    let right := comp (readIndex d) (pair (sub fst (lit (2^d))) (comp snd snd))
    dispatch (comp lessFlag (pair fst (lit (2^d)))) right left

theorem at_value (d i : Nat) (f : Nat → Nat) (bound : i < 2^d) :
    Scalar.value (readIndex d) (Nat.pair i (Digits.block d f)) = f i := by
  induction d generalizing i f with
  | zero =>
    have : i = 0 := by simpa using bound
    subst i
    simp [readIndex, snd, Digits.block]
  | succ d ih =>
    rw [pow_succ] at bound
    by_cases low : i < 2^d
    · simp only [readIndex, dispatch_value, comp, pair, fst, snd, lit, Digits.block, Nat.unpair_pair,
        lessFlag_value, low, ite_true, Nat.one_ne_zero, ite_false, ih _ _ low]
    · simp only [readIndex, dispatch_value, comp, pair, fst, snd, lit, Digits.block, Nat.unpair_pair,
        lessFlag_value, low, ite_false, ite_true, sub_value,
        ih _ _ (show i - 2^d < 2^d by omega)]
      congr 1
      omega

def marked (d : Nat) : Scalar := comp (readIndex d) (pair fst (comp (convert d) snd))

theorem marked_at (d i bits : Nat) (bound : i < 2^d) (width : bits < limit d) :
    Scalar.value (marked d) (Nat.pair i bits) = (bits.testBit i).toNat := by
  simp only [marked, comp, pair, fst, snd, Nat.unpair_pair, convert_value _ _ width,
    word, at_value _ _ _ bound, bit_eq]

#print axioms marked_at
end D5.S0.Rewriting.P4CyclePackedBits
