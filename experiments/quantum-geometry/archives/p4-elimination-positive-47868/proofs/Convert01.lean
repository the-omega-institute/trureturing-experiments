import Product
set_option autoImplicit false
namespace D5.S0.Rewriting.P4Radix.ImportWord

open private Scalar Scalar.code Scalar.value Scalar.correct fst snd arg lit inc comp pair
  dispatch dispatch_value from D5.S0.Rewriting.TypedSKRunCode
open private lessFlag lessFlag_value from PairBoundaryCode

private theorem extend_word (d x : Nat) (hx : x < limit d) :
    Nat.pair (word d x) 0 = word (d+1) x := by
  rw [split_word, Nat.div_eq_of_lt hx, zero]

private def extend : Scalar := pair arg (lit 0)

/-- Raw pair and the two children's bit blocks enter this stage.
Both limbs are zero-extended before recovering the parent polynomial. -/
private def shell (d : Nat) : Scalar :=
  let a := comp extend (comp fst snd)
  let b := comp extend (comp snd snd)
  dispatch (comp lessFlag fst) (pair a (comp (plus (d+1)) (pair a b))) (pair b a)

private theorem shell_value (d a b : Nat) (ha : a < limit d) (hb : b < limit d) :
    Scalar.value (shell d) (Nat.pair (Nat.pair a b) (Nat.pair (word d a) (word d b))) =
      if a < b then Nat.pair (word (d+1) b) (word (d+1) a)
      else Nat.pair (word (d+1) a) (word (d+1) (a+b)) := by
  simp only [shell, dispatch_value, pair, comp, fst, snd, Nat.unpair_pair, extend, arg, id_eq, lit,
    lessFlag_value, extend_word _ _ ha, extend_word _ _ hb, plus_value]
  by_cases h : a < b <;> simp [h]

private def merge (d : Nat) : Scalar :=
  let sq := comp (product (d+1)) (pair fst fst)
  comp (plus (d+1)) (pair sq snd)

private theorem merge_value (d x y : Nat) (hx : x < limit (d+1)) :
    Scalar.value (merge d) (Nat.pair (word (d+1) x) (word (d+1) y)) =
      word (d+1) (x*x+y) := by
  simp only [merge, comp, pair, fst, snd, Nat.unpair_pair, product_value _ _ _ hx, plus_value]

def convert : Nat → Scalar
  | 0 => arg
  | d+1 =>
    let recoded := pair (comp (convert d) fst) (comp (convert d) snd)
    comp (merge d) (comp (shell d) (pair arg recoded))

theorem convert_value (d n : Nat) (h : n < limit d) :
    Scalar.value (convert d) n = word d n := by
  induction d generalizing n with
  | zero =>
    simp only [convert, arg, id_eq, word, Digits.block, bit, pow_zero, Nat.div_one]
    exact (Nat.mod_eq_of_lt h).symm
  | succ d ih =>
    obtain ⟨a,b,rfl⟩ : ∃ a b, Nat.pair a b = n := ⟨_,_,Nat.pair_unpair n⟩
    have bound : max a b < limit d := by
      have l := Nat.max_sq_add_min_le_pair a b
      rw [limit_succ, ← pow_two] at h
      by_contra! large
      exact (Nat.pow_le_pow_left large 2).not_gt (by omega)
    rw [max_lt_iff] at bound
    have grow : limit d ≤ limit (d+1) := by
      rw [limit_succ]
      exact Nat.le_mul_of_pos_right _ (positive d)
    simp only [convert, comp, pair, arg, id_eq, fst, snd, Nat.unpair_pair, ih a bound.1,
      ih b bound.2, shell_value _ _ _ bound.1 bound.2]
    by_cases less : a < b
    · rw [ite_eq_left less, merge_value d _ _ (bound.2.trans_le grow)]
      simp [Nat.pair, less]
    · rw [ite_eq_right less, merge_value d _ _ (bound.1.trans_le grow)]
      simp [Nat.pair, less, Nat.add_assoc]

#print axioms convert_value
end D5.S0.Rewriting.P4Radix.ImportWord
