import RootWord

set_option autoImplicit false
namespace D5.S0.Rewriting.P4WideNumeral

open Nat.Partrec (Code)
open P4Radix.ImportWord (word limit positive limit_succ bit split_word)
open P4WideDigits (subtract subtract_value)
open P4RootWord (squareShell square_shell)
open private Scalar Scalar.code Scalar.value Scalar.correct arg lit fst snd comp pair
  dispatch dispatch_value from D5.S0.Rewriting.TypedSKRunCode

private def orient (d : Nat) : Scalar :=
  let delta := comp (subtract d) (pair snd fst)
  dispatch (comp snd delta) (pair snd fst) (pair fst (comp fst delta))

private theorem orient_value (d q r : Nat) (safeQ : q < limit d) (safeR : r < limit d) :
    Scalar.value (orient d) (Nat.pair (word d q) (word d r)) =
      if q ≤ r then Nat.pair (word d q) (word d (r-q))
      else Nat.pair (word d r) (word d q) := by
  simp only [orient, dispatch_value, comp, pair, fst, snd, Nat.unpair_pair, subtract_value _ _ _ safeR safeQ]
  by_cases h : q ≤ r <;> simp [h]

/-- Convert any binary word in the fixed width to the actual natural number.
All wider arithmetic is performed in balanced binary trees. The final
primitive pair reconstructs the exact square shell using the two smaller values. -/
def assemble : Nat → Scalar
  | 0 => arg
  | d+1 =>
    let shell := comp (orient (d+1)) (squareShell d)
    let finish := pair (comp (assemble d) (comp fst fst)) (comp (assemble d) (comp fst snd))
    comp finish shell

theorem assemble_value (d n : Nat) (fit : n < limit d) :
    Scalar.value (assemble d) (word d n) = n := by
  induction d generalizing n with
  | zero =>
    have h : n < 2 := fit
    simpa [assemble, arg, id_eq, word, P4Radix.Digits.block, bit] using Nat.mod_eq_of_lt h
  | succ d ih =>
    obtain ⟨q,r,shell,eq,span⟩ := square_shell d n fit
    have qb : q < limit d := by
      by_contra! le
      have order := Nat.pow_le_pow_left le 2
      rw [pow_two (limit d), ← limit_succ] at order
      omega
    have high : limit d ≤ limit (d+1) := by
      rw [limit_succ]
      exact Nat.le_mul_of_pos_right _ (positive d)
    have rb : r < limit (d+1) := by omega
    simp only [assemble, comp, shell, orient_value _ _ _ (qb.trans_le high) rb]
    by_cases h : q ≤ r
    · have s : r-q ≤ q := by omega
      have sb := s.trans_lt qb
      have neither : ¬ q < r-q := Nat.not_lt.mpr s
      simp only [h, ite_true, pair, fst, snd, Nat.unpair_pair, split_word, ih q qb, ih (r-q) sb]
 
      simp only [Nat.pair, neither, ite_false, pow_two] at ⊢ eq
      omega
    · have rel : r < q := by omega
      have rSmall := rel.trans qb
      simp only [h, ite_false, pair, fst, snd, Nat.unpair_pair, split_word, ih q qb, ih r rSmall]
 
      simp only [Nat.pair, rel, ite_true, pow_two] at ⊢ eq
      omega

def code (d : Nat) : Code := Scalar.code (assemble d)

theorem exact (d n : Nat) (fit : n < limit d) :
    (code d).eval (word d n) = Part.some n := by
  rw [code, Scalar.correct, assemble_value _ _ fit]

#print axioms exact
end D5.S0.Rewriting.P4WideNumeral
