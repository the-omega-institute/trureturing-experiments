import NegativeFragmentConsumer

set_option autoImplicit false
namespace D5.S0.Rewriting.P4NegativeWireJoin

open Nat.Partrec (Code)
open private Scalar Scalar.code Scalar.value Scalar.correct
  arg lit fst snd comp pair dispatch dispatch_value add add_value
  from D5.S0.Rewriting.TypedSKRunCode
open private lessFlag lessFlag_value from PairBoundaryCode

/-- Encode a literal from its pairing shell. Its fixed program avoids a large unary literal. -/
private def literal : Nat → Nat → Scalar
  | 0, a => lit a
  | depth + 1, a => if a < 4 then lit a else pair (literal depth a.unpair.1) (literal depth a.unpair.2)

private theorem literal_value (depth a x : Nat) : Scalar.value (literal depth a) x = a := by
  induction depth generalizing a with
  | zero => rfl
  | succ depth ih =>
    rw [literal]
    split
    · rfl
    · simp only [pair, ih, Nat.pair_unpair]

def chunkBits : Nat := 14
def radix : Nat := 2 ^ chunkBits

private def splitAt (mid : Nat) : Scalar := comp lessFlag (pair arg (literal 6 mid))

private theorem split_at (mid x : Nat) :
    Scalar.value (splitAt mid) x = if x < mid then 1 else 0 := by
  simp only [splitAt, comp, pair, arg, id_eq, literal_value, lessFlag_value]

-- Select one of the shifted high chunks using the actual high chunk as input.
-- The tree depends only on the public chunk width, and serves every possible chunk.
private def scale : Nat → Nat → Scalar
  | 0, base => literal 6 (radix * base)
  | n + 1, base =>
    let mid := base + 2 ^ n
    dispatch (splitAt mid) (scale n mid) (scale n base)

private theorem scale_value (depth base x : Nat) (left : base ≤ x) (right : x < base + 2 ^ depth) :
    Scalar.value (scale depth base) x = radix * x := by
  induction depth generalizing base with
  | zero =>
    have eq : base = x := by simp at right; omega
    simp [scale, literal_value, eq]
  | succ depth ih =>
    rw [scale, dispatch_value, split_at]
    by_cases lower : x < base + 2 ^ depth
    · simp only [lower, ite_true, Nat.one_ne_zero, ite_false]
      exact ih base left lower
    · simp only [lower, ite_false, ite_true]
      have shifted : x < base + 2 ^ depth + 2 ^ depth := by
        rw [pow_succ, Nat.mul_two, ← Nat.add_assoc] at right
        exact right
      exact ih _ (Nat.le_of_not_gt lower) shifted

private def joinFor (depth : Nat) : Scalar := add (comp (scale depth 0) snd) fst

private theorem join_for_value (depth lo hi : Nat) (range : hi < 2 ^ depth) :
    Scalar.value (joinFor depth) (Nat.pair lo hi) = lo + radix * hi := by
  simp only [joinFor, add_value, comp, fst, snd, Nat.unpair_pair]
  rw [scale_value depth 0 hi (Nat.zero_le _) (by simpa using range), Nat.add_comm]

attribute [irreducible] joinFor

/-- Input (low,high). The only unary addition runs on the low chunk. -/
private opaque implementation : { obj : Scalar // ∀ (lo hi : Nat), hi < radix →
    Scalar.value obj (Nat.pair lo hi) = lo + radix * hi } :=
  ⟨joinFor chunkBits, join_for_value chunkBits⟩

def joinChunks : Scalar := implementation.val

theorem join_value (lo hi : Nat) (range : hi < radix) :
    Scalar.value joinChunks (Nat.pair lo hi) = lo + radix * hi :=
  implementation.property lo hi range

def join : Code := Scalar.code joinChunks

theorem join_exact (lo hi : Nat) (range : hi < radix) :
    join.eval (Nat.pair lo hi) = Part.some (lo + radix * hi) := by
  rw [join, Scalar.correct, join_value _ _ range]

#print axioms join_exact
end D5.S0.Rewriting.P4NegativeWireJoin
