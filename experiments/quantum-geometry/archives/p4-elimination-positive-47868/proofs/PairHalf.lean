import PairBoundaryCode
import Batteries.Tactic.OpenPrivate

set_option autoImplicit false
namespace D5.S0.Rewriting.P4PairHalf

open Nat.Partrec (Code)
open private Scalar Scalar.code Scalar.value Scalar.correct
  arg lit fst snd comp pair repeatStep add add_value divide divide_value dispatch dispatch_value
  from D5.S0.Rewriting.TypedSKRunCode
open private lessFlag lessFlag_value from PairBoundaryCode

private def addRow : Scalar := pair (add fst snd) snd

private theorem addRow_value (a m : Nat) :
    Scalar.value addRow (Nat.pair a m) = Nat.pair (a + m) m := by
  simp [addRow, pair, snd, add_value, fst]

private theorem rows (m k added : Nat) :
    ((Scalar.value addRow)^[k]) (Nat.pair added m) = Nat.pair (added + m * k) m := by
  induction k generalizing added with
  | zero => simp
  | succ k ih =>
    rw [Function.iterate_succ_apply, addRow_value]
    rw [ih]
    rw [Nat.mul_succ]
    congr 1
    omega

private def multiply : Scalar :=
  comp fst (comp (repeatStep addRow) (pair (pair (lit 0) fst) snd))

private theorem multiply_value (m k : Nat) :
    Scalar.value multiply (Nat.pair m k) = m * k := by
  simp only [multiply, comp, fst, snd, pair, lit, repeatStep, Nat.unpair_pair, rows, Nat.zero_add]

/-- A paired natural is the square of the shell coordinate plus the
bounded offset within the shell. -/
private def shell : Scalar :=
  dispatch lessFlag (pair fst (add fst snd)) (pair snd fst)

private theorem shell_value (a b : Nat) :
    Scalar.value shell (Nat.pair a b) = if a < b then Nat.pair b a else Nat.pair a (a + b) := by
  by_cases h : a < b <;> simp [shell, dispatch_value, lessFlag_value, pair, fst, snd, add_value, h]

private def finish : Scalar := pair (add fst (comp fst snd)) (comp snd snd)

private def productAndTail : Scalar :=
  let squareHalf := comp multiply (pair (comp fst fst) (comp fst snd))
  let rem := comp snd fst
  let m := comp fst fst
  let small := dispatch (comp snd snd) rem (add rem m)
  comp finish (pair squareHalf (comp (divide 2) small))

private def splitShell : Scalar :=
  comp productAndTail (pair arg (comp (divide 2) fst))

private theorem split_value (m offset : Nat) :
    Scalar.value splitShell (Nat.pair m offset) =
      Nat.pair ((m * m + offset) / 2) ((m * m + offset) % 2) := by
  have eq : m * m + offset = 2 * (m * (m / 2)) + (offset + (m % 2) * m) := by
    conv_lhs => enter [1, 2]; rw [← Nat.mod_add_div m 2]
    ring
  have remainder : m % 2 < 2 := Nat.mod_lt _ (by decide)
  have offset_eq : (if m % 2 = 0 then offset else offset + m) = offset + m % 2 * m := by
    split_ifs with zero
    · simp [zero]
    · have one : m % 2 = 1 := by omega
      simp [one]
  simp only [splitShell, productAndTail, finish, comp, arg, id_eq, pair, fst, snd,
    Nat.unpair_pair, divide_value 2 rfl, dispatch_value, add_value, multiply_value, offset_eq]
  rw [eq]
  congr 1 <;> omega

/-- Compute quotient and remainder with unary loop counters bounded by the
pairing shell. This does not run the old division on the entire input. -/
def halve : Scalar := comp splitShell shell

theorem halve_value (n : Nat) :
    Scalar.value halve n = Nat.pair (n / 2) (n % 2) := by
  obtain ⟨a,b,rfl⟩ : ∃ a b, Nat.pair a b = n :=
    ⟨n.unpair.1,n.unpair.2,Nat.pair_unpair n⟩
  simp only [halve, comp, shell_value]
  by_cases lt : a < b
  · rw [ite_eq_left lt, split_value, show Nat.pair a b = b * b + a by simp [Nat.pair, lt]]
  · rw [ite_eq_right lt, split_value, show Nat.pair a b = a * a + (a + b) by
          simp [Nat.pair, lt, Nat.add_assoc]]

def code : Code := Scalar.code halve

theorem code_eval (n : Nat) : code.eval n = Part.some (Nat.pair (n / 2) (n % 2)) := by
  rw [code, Scalar.correct, halve_value]

#print axioms code_eval

end D5.S0.Rewriting.P4PairHalf
