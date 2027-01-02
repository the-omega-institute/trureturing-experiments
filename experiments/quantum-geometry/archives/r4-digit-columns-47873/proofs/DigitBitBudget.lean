import ReadoutAllPayload

set_option autoImplicit false

namespace Roadmap45.ReadoutWork

open D5.S0.Computability.WordNetwork
open D5.S3.Quantum.Algebra.AffineWalsh
open BiTagTM0Ring (TapeLists)
open BiTagUniversalReduction (sourceLetters sourceNativeStates sourceControl)
open BiTagUniversalNumbering (alphabetIndex readNumbered)
open BiTagUniversalSource (mainCell)
open Turing PartrecToTM2
open private readPresent decodeDigits from D5.S0.Computability.WordNetwork.BiTagUniversalSource

/-- One binary column per operand position plus a final carry column.
This charges an explicitly stated addition model, independent of Lean's runtime. -/
def additionColumns (x y : Nat) : Nat := max x.size y.size + 1

/-- Use the original additions and record their charged column allowance. -/
def parseDigitColumns : List Γ' → Option (Nat × Nat)
  | [.cons] => some (0, 0)
  | .bit0 :: tail => (parseDigitColumns tail).map fun (v,cols) =>
    (v + v, cols + additionColumns v v)
  | .bit1 :: tail => (parseDigitColumns tail).map fun (v,cols) =>
    (v + v + 1, cols + additionColumns v v + additionColumns (v+v) 1)
  | _ => none

theorem parseDigitColumns_result (input : List Γ') :
    (parseDigitColumns input).map Prod.fst = decodeDigits input := by
  fun_induction parseDigitColumns input
  case case2 tail ih =>
    simp only [decodeDigits]
    rw [← ih]
    cases parseDigitColumns tail <;> rfl
  case case3 tail ih =>
    simp only [decodeDigits]
    rw [← ih]
    cases parseDigitColumns tail <;> rfl
  all_goals simp [decodeDigits]

private theorem double_width (v k : Nat) (fit : v.size ≤ k) :
    (v+v).size ≤ k+1 := by
  have lt := Nat.size_le.mp fit
  apply Nat.size_le.mpr
  rw [Nat.pow_succ]
  omega

private theorem square_succ (n : Nat) :
    (n+1)*(n+1) = n*n + (2*n+1) := by
  simp only [Nat.add_mul, Nat.mul_add, Nat.one_mul, Nat.mul_one]
  omega

theorem parseDigitColumns_bound (input : List Γ') (value cols : Nat)
    (measured : parseDigitColumns input = some (value,cols)) :
    cols ≤ (input.length + 1) * (input.length + 1) := by
  fun_induction parseDigitColumns input generalizing value cols with
  | case1 =>
    simp_all; omega
  | case2 tail ih =>
    cases run : parseDigitColumns tail with
    | none => simp [run] at measured
    | some pair =>
      obtain ⟨v,spent⟩ := pair
      simp [run] at measured
      obtain ⟨rfl,rfl⟩ := measured
      have fit : v.size ≤ tail.length := Nat.size_le.mpr
        (decodeDigits_value tail v (by rw [←parseDigitColumns_result, run]; rfl))
      have prev := ih v spent run
      simp only [additionColumns,max_self,List.length_cons]
      rw [square_succ (tail.length+1)]
      omega
  | case3 tail ih =>
    cases run : parseDigitColumns tail with
    | none => simp [run] at measured
    | some pair =>
      obtain ⟨v,spent⟩ := pair
      simp [run] at measured
      obtain ⟨rfl,rfl⟩ := measured
      have fit : v.size ≤ tail.length := Nat.size_le.mpr
        (decodeDigits_value tail v (by rw [←parseDigitColumns_result, run]; rfl))
      have dbl := double_width v tail.length fit
      have prev := ih v spent run
      have other : max (v+v).size (1:Nat).size ≤ tail.length+1 := by
        exact max_le dbl (by change 1 ≤ tail.length+1; omega)
      simp only [additionColumns,max_self,List.length_cons]
      rw [square_succ (tail.length+1)]
      omega
  | case4 => simp_all

def numberDigits (native : TapeLists (Fin 1250)) : List Γ' :=
  (readPresent (((native.head :: native.right).map alphabetIndex.symm).map mainCell)).reverse

theorem readNumbered_digitColumns (native : TapeLists (Fin 1250)) (value : Nat)
    (read : readNumbered native = some value) :
    ∃ cols, parseDigitColumns (numberDigits native) = some (value,cols) ∧
      cols ≤ (native.right.length + 2) * (native.right.length + 2) := by
  have identity := parseDigitColumns_result (numberDigits native)
  change (parseDigitColumns (numberDigits native)).map Prod.fst = readNumbered native at identity
  obtain ⟨_,_,count,_,_⟩ := readNumbered_work native
  change (numberDigits native).length ≤ native.right.length+1 at count
  cases parsed : parseDigitColumns (numberDigits native) with
  | none => simp [parsed,read] at identity
  | some pair =>
    obtain ⟨v,cols⟩ := pair
    rw [parsed,read] at identity
    have same : v = value := Option.some.inj identity
    subst v
    have cap := parseDigitColumns_bound _ _ _ parsed
    exact ⟨cols,rfl,Nat.le_trans cap (Nat.mul_le_mul (by omega) (by omega))⟩

/-- Apply the digit allowance to the exact native tape recovered by the
original word reader and retain the original result value. -/
theorem readValue_digitColumns (t : Tape) (value : Nat)
    (read : BiTagSixStateUniversal.readValue t = some value) :
    ∃ (tag : Fin (sourceControl+2)) (letters : List (Fin sourceLetters))
      (c : BiTagClockwise.Config sourceLetters sourceControl)
      (native : TapeLists (Fin 1250)) (cols : Nat),
      BiTagTerminalReadout.decodeWords sourceLetters (sourceControl+2) t = some (tag,letters) ∧
      BiTagClockwise.decodeHalt ([],tag,letters) = some c ∧
      BiTagTM0Ring.decodeClockwise (g:=1250) (k:=sourceNativeStates) c = some native ∧
      readNumbered native = some value ∧
      parseDigitColumns (numberDigits native) = some (value,cols) ∧
      cols ≤ t.right.length * t.right.length := by
  obtain ⟨tag,letters,c,native,decoded,halted,recovered,numbered,_,size,fit⟩ := readValue_parts t value read
  obtain ⟨cols,actual,cap⟩ := readNumbered_digitColumns native value numbered
  have bound : native.right.length+2 ≤ t.right.length := by omega
  exact ⟨tag,letters,c,native,cols,decoded,halted,recovered,numbered,actual,Nat.le_trans cap (Nat.mul_le_mul bound bound)⟩

example : parseDigitColumns [.bit1,.bit1,.cons] = some (3,8) := by decide
example : parseDigitColumns [.bit0,.bit1,.cons] = some (2,5) := by decide
example : parseDigitColumns [.bit1,.bit1] = none := by decide

#eval parseDigitColumns [.bit1,.bit1,.cons]
#eval parseDigitColumns [.bit0,.bit1,.cons]
#eval parseDigitColumns [.bit1,.bit1]

#print axioms parseDigitColumns_result
#print axioms parseDigitColumns_bound
#print axioms readValue_digitColumns

end Roadmap45.ReadoutWork
