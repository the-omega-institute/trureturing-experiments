import CompactFields
import PairHalf
import PairBoundaryCode
import FactoredRules
import Batteries.Tactic.OpenPrivate

set_option autoImplicit false
namespace D5.S0.Rewriting.P4CompactRowRead

open Nat.Partrec (Code)
open TypedSK (Ty)
open P4CompactFields (packed unpack packed_lt unpack_packed)
open P4FactoredRules (row row_length row_fit)
open private Scalar Scalar.code Scalar.value Scalar.correct arg lit inc fst snd comp pair
  repeatStep choose add add_value sub sub_value from D5.S0.Rewriting.TypedSKRunCode
open private lessFlag lessFlag_value from PairBoundaryCode
open private powerOfTwo power_value multiply from BitmapRoundCode

private def divTwo : Scalar := comp fst P4PairHalf.halve

private theorem half (n : Nat) : Scalar.value divTwo n = n / 2 := by
  simp only [divTwo, comp, fst, P4PairHalf.halve_value, Nat.unpair_pair]

private def takeQuotient : Scalar := repeatStep divTwo

private theorem quotient (value width : Nat) :
    Scalar.value takeQuotient (Nat.pair value width) = value / 2 ^ width := by
  simp only [takeQuotient, repeatStep, Nat.unpair_pair]
  induction width with
  | zero => simp
  | succ width ih =>
    rw [Function.iterate_succ_apply', ih, half, Nat.div_div_eq_div_mul, Nat.pow_succ]

-- Input: raw, width; run two fixed projections over the same shift.
private def fieldRest : Scalar := comp multiply (pair takeQuotient (comp powerOfTwo snd))
private def lowField : Scalar := sub fst fieldRest

private theorem low_value (value width : Nat) :
    Scalar.value lowField (Nat.pair value width) = value % (2 ^ width) := by
  simp only [lowField, sub_value, fst, snd, comp, fieldRest, pair, multiply, Nat.unpair_pair,
    quotient, power_value]
  exact Nat.mod_eq_sub_div_mul.symm

-- Input: (((width,count),raw),index).
private def header : Scalar := comp fst fst
private def widthArg : Scalar := comp fst header
private def countArg : Scalar := comp snd header
private def payload : Scalar := comp snd fst
private def inRange : Scalar := comp lessFlag (pair snd countArg)
private def offset : Scalar := comp multiply (pair widthArg snd)
private def shifted : Scalar := comp takeQuotient (pair payload offset)
private def kept : Scalar := comp inc (comp lowField (pair shifted widthArg))
private def select : Scalar := choose inRange (lit 0) kept

/-- Positive return values represent the exact field plus one. Zero
means the requested position is beyond the declared count. -/
def read : Code := Scalar.code select

theorem reads (width count raw i : Nat) :
    read.eval (Nat.pair (Nat.pair (Nat.pair width count) raw) i) =
      Part.some (if i < count then raw / (2 ^ (width * i)) % (2 ^ width) + 1 else 0) := by
  rw [read, Scalar.correct]
  simp only [select, choose, inRange, countArg, header, comp, pair, snd, fst, Nat.unpair_pair,
    lessFlag_value, lit, kept, inc, shifted, payload, offset, widthArg, multiply, quotient, low_value]
  by_cases fits : i < count <;> simp [fits]

private theorem unpack_index (width count raw : Nat) (i : Nat) :
    (unpack width count raw)[i]? =
      if i < count then some (raw / (2 ^ (width * i)) % (2 ^ width)) else none := by
  induction count generalizing raw i with
  | zero => simp [unpack]
  | succ count ih =>
    cases i with
    | zero => simp [unpack]
    | succ i =>
      simp only [unpack, List.getElem?_cons_succ, Nat.succ_lt_succ_iff, ih]
      rw [Nat.div_div_eq_div_mul, ← Nat.pow_add, Nat.mul_succ]
      simp [Nat.add_comm]

/-- The concrete packing and read operation agree on every fixed-width
list, including a zero-width field and explicit terminal zero. -/
theorem reads_fields (width : Nat) (fields : List Nat) (i : Nat)
    (fits : ∀ a ∈ fields, a < 2 ^ width) :
    read.eval (Nat.pair (Nat.pair (Nat.pair width fields.length) (packed width fields)) i) =
      Part.some ((fields[i]?.map (·+1)).getD 0) := by
  have indexed := unpack_index width fields.length (packed width fields) i
  rw [unpack_packed width fields fits] at indexed
  rw [reads, indexed]
  split <;> rfl

private theorem rankFits (formulas : List Ty) (goal : Ty) :
    ∀ a ∈ row formulas goal, a < 2 ^ formulas.length := by
  intro a ha
  exact Nat.lt_of_le_of_lt (row_fit _ _ a ha) Nat.lt_two_pow_self

def wire (formulas : List Ty) (goal : Ty) : Nat :=
  Nat.pair (Nat.pair formulas.length (formulas.length + 2))
    (packed formulas.length (row formulas goal))

theorem reads_row (formulas : List Ty) (goal : Ty) (i : Nat) :
    read.eval (Nat.pair (wire formulas goal) i) =
      Part.some (((row formulas goal)[i]?.map (·+1)).getD 0) := by
  simpa only [wire, row_length] using reads_fields formulas.length (row formulas goal) i (rankFits _ _)

theorem row_payload (formulas : List Ty) (goal : Ty) :
    packed formulas.length (row formulas goal) < 2 ^ ((formulas.length + 2) * formulas.length) := by
  simpa only [row_length] using packed_lt formulas.length (row formulas goal) (rankFits _ _)

#print axioms reads
#print axioms reads_row
#print axioms row_payload
end D5.S0.Rewriting.P4CompactRowRead
