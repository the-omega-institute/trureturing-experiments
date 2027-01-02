import Batteries.Tactic.OpenPrivate
import D5.S0.Rewriting.TypedSKRunCode

set_option autoImplicit false

namespace D5.S0.Rewriting.P4PairBoundary

open Nat.Partrec (Code)
open private Scalar Scalar.code Scalar.value Scalar.correct arg lit inc fst snd comp pair choose
  from D5.S0.Rewriting.TypedSKRunCode

private theorem successorPair (a b : Nat) :
    (Nat.pair a b + 1).unpair =
      if a + 1 < b then (a + 1, b)
      else if a < b then (b, 0)
      else if a = b then (0, b + 1)
      else (a, b + 1) := by
  by_cases left : a + 1 < b
  · have ab : a < b := by omega
    have exactPair : Nat.pair a b + 1 = Nat.pair (a + 1) b := by
      simp [Nat.pair, ab, left, Nat.add_assoc]
    simp only [ite_eq_left left, exactPair, Nat.unpair_pair]
  · by_cases ab : a < b
    · have hb : b = a + 1 := by omega
      have positive : ¬ b < 0 := by omega
      have exactPair : Nat.pair a b + 1 = Nat.pair b 0 := by
        simp only [Nat.pair, ite_eq_left ab, ite_eq_right positive]
        omega
      simp only [ite_eq_right left, ite_eq_left ab, exactPair, Nat.unpair_pair]
    · by_cases same : a = b
      · subst a
        have zero : 0 < b + 1 := by omega
        have exactPair : Nat.pair b b + 1 = Nat.pair 0 (b + 1) := by
          simp [Nat.pair, zero, Nat.mul_add, Nat.add_mul]
          omega
        simp only [ite_eq_right left, ite_eq_right ab, ite_true, eq_self, exactPair, Nat.unpair_pair]
      · have notMore : ¬ a < b + 1 := by omega
        have exactPair : Nat.pair a b + 1 = Nat.pair a (b + 1) := by
          simp [Nat.pair, ab, notMore, Nat.add_assoc]
        simp only [ite_eq_right left, ite_eq_right ab, ite_eq_right same, exactPair, Nat.unpair_pair]

private def equalFlag : Scalar := choose (comp fst inc) (lit 1) (lit 0)

private theorem equalFlag_value (a b : Nat) :
    Scalar.value equalFlag (Nat.pair a b) = if a = b then 1 else 0 := by
  simp only [equalFlag, choose, comp, fst, inc, lit, successorPair]
  split_ifs with left both same
  all_goals omega

private def bNext : Scalar := comp inc snd
private def raisedPair : Scalar := pair fst bNext
private def afterPair : Scalar := comp snd (comp inc raisedPair)
private def lessFlag : Scalar := comp equalFlag (pair afterPair bNext)

private theorem lessFlag_value (a b : Nat) :
    Scalar.value lessFlag (Nat.pair a b) = if a < b then 1 else 0 := by
  simp only [lessFlag, comp, pair, bNext, afterPair, raisedPair, fst, snd, inc, Nat.unpair_pair,
    equalFlag_value, successorPair]
  split_ifs <;> omega

/-- Operations on the actual paired input. Both use fixed syntax. -/
def compareBits : Code := Scalar.code (pair equalFlag lessFlag)

theorem compare_bits (a b : Nat) :
    compareBits.eval (Nat.pair a b) =
      Part.some (Nat.pair (if a = b then 1 else 0) (if a < b then 1 else 0)) := by
  rw [compareBits, Scalar.correct]
  simp only [pair, equalFlag_value, lessFlag_value]

#print axioms compare_bits

private def cases : List (Nat × Nat × Nat) :=
  [(0,0,2), (0,1,1), (1,0,0), (57,58,1), (58,57,0), (58,58,2),
   (702807,1439349079,1), (1439349079,702807,0),
   (1439349079,1439349079,2), (2^511,2^511+1,1)]

def main : IO Unit := do
  for (a,b,expected) in cases do
    let out := Code.evaln (2^4096) compareBits (Nat.pair a b)
    unless out = some expected do throw (IO.userError s!"bad comparison {a}, {b}: {out} expected {expected}")
  IO.println s!"actual object evaluated {cases.length} exact input pairs including two original field magnitudes and a 512-bit pair"

end D5.S0.Rewriting.P4PairBoundary

def main : IO Unit := D5.S0.Rewriting.P4PairBoundary.main
