import ReadoutParser

set_option autoImplicit false
namespace Roadmap45.ReadoutWork

open D5.S0.Computability.WordNetwork
open BiTagTM0Ring (Letter)
open BiTagTM0Ring (TapeLists)
open private readCells splitEdges from D5.S0.Computability.WordNetwork.BiTagTM0Ring
open private readPresent decodeDigits from D5.S0.Computability.WordNetwork.BiTagUniversalSource
open Turing PartrecToTM2

theorem readCells_length {Γ : Type} (xs : List (Letter Γ)) (ys : List Γ)
    (read : readCells xs = some ys) : ys.length = xs.length := by
  induction xs generalizing ys with
  | nil => simpa [readCells] using congrArg List.length (Option.some.inj read).symm
  | cons x xs ih =>
    cases x <;> (try simp [readCells] at read)
    rename_i x
    cases x <;> (try simp [readCells] at read)
    cases h : readCells xs <;> simp [h] at read
    subst ys
    simp [ih _ h]

theorem splitEdges_length {Γ : Type} (xs : List (Letter Γ)) (l r : List Γ)
    (read : splitEdges xs = some (l,r)) : l.length + r.length + 2 = xs.length := by
  fun_induction splitEdges xs generalizing l r with
  | case1 rest =>
    cases h : readCells rest <;> simp [h] at read
    obtain ⟨rfl,rfl⟩ := read
    simp [readCells_length _ _ h, Nat.add_assoc]
  | case2 a rest ih =>
    cases h : splitEdges rest <;> simp [h] at read
    rename_i out
    obtain ⟨a',b'⟩ := out
    simp at read
    obtain ⟨rfl,rfl⟩ := read
    have count := ih _ _ h
    simp
    omega
  | case3 =>
    simp_all

theorem ringOutput_length {Γ : Type} (ring : List (Letter Γ)) (t : TapeLists Γ)
    (read : BiTagTM0Ring.decodeOutput ring = some t) :
    t.left.length + t.right.length + 3 = ring.length := by
  unfold BiTagTM0Ring.decodeOutput at read
  split at read
  · rename_i a rest rev
    cases h : splitEdges rest <;> simp [h] at read
    rename_i out
    obtain ⟨l,r⟩ := out
    subst t
    have len := splitEdges_length _ _ _ h
    have same := congrArg List.length rev
    simp only [List.length_reverse, List.length_cons] at same ⊢
    omega
  · simp at read

theorem readPresent_bound (xs : List (Option Γ')) : (readPresent xs).length ≤ xs.length := by
  induction xs with
  | nil => exact Nat.le_refl _
  | cons x xs ih =>
    cases x <;> simp [readPresent, ih]

/-- Arithmetic steps used when a bit causes the original doubling circuit. -/
def countDigits : List Γ' → Nat × Option Nat
  | [.cons] => (0, some 0)
  | .bit0 :: rest =>
    let after := countDigits rest
    (after.1 + 1, after.2.map fun n => n + n)
  | .bit1 :: rest =>
    let after := countDigits rest
    (after.1 + 1, after.2.map fun n => n + n + 1)
  | _ => (0, none)

theorem countDigits_result (xs : List Γ') : (countDigits xs).2 = decodeDigits xs := by
  fun_induction countDigits xs <;> simp_all (config := {zetaDelta := true}) [decodeDigits]

theorem countDigits_bound (xs : List Γ') : (countDigits xs).1 ≤ xs.length := by
  fun_induction countDigits xs <;> simp_all (config := {zetaDelta := true})
/-- A successful numerical read from a recovered ring cannot increase its
explicit payload length. The missing positions are the output marker and
the two adjacent edge markers. -/
theorem clockwise_cells {g k : Nat} (c : BiTagClockwise.Config (BiTagTM0Ring.letters g)
    (BiTagTM0Ring.controls g k)) (t : TapeLists (Fin g))
    (read : BiTagTM0Ring.decodeClockwise c = some t) :
    t.left.length + t.right.length + 3 = c.ring.length := by
  unfold BiTagTM0Ring.decodeClockwise at read
  split at read
  · have result := ringOutput_length _ _ read
    simpa only [List.length_map] using result
  · simp at read

/-- The original readNumbered projects exactly one alphabet value per input
position, then traverses the present main track prefix and reads its bits. -/
theorem readNumbered_work (t : TapeLists (Fin 1250)) :
    let xs := (t.head :: t.right).map BiTagUniversalNumbering.alphabetIndex.symm
    let marks := xs.map BiTagUniversalSource.mainCell
    let digits := (readPresent marks).reverse
    xs.length = t.right.length + 1 ∧
    marks.length = xs.length ∧
    digits.length ≤ t.right.length + 1 ∧
    (countDigits digits).2 = BiTagUniversalNumbering.readNumbered t ∧
    (countDigits digits).1 ≤ t.right.length + 1 := by
  dsimp
  simp only [List.length_map,List.length_cons,List.length_reverse]
  have letters := readPresent_bound
    (((t.head :: t.right).map BiTagUniversalNumbering.alphabetIndex.symm).map BiTagUniversalSource.mainCell)
  simp only [List.length_map, List.length_cons] at letters
  have digitWork := countDigits_bound
    (readPresent (((t.head :: t.right).map BiTagUniversalNumbering.alphabetIndex.symm).map BiTagUniversalSource.mainCell)).reverse
  rw [List.length_reverse] at digitWork
  refine ⟨trivial,trivial,letters,?_,Nat.le_trans digitWork letters⟩
  rw [countDigits_result, BiTagUniversalNumbering.readNumbered, BiTagUniversalSource.decodeOutput]

theorem decodeDigits_value (xs : List Γ') (n : Nat) (value : decodeDigits xs = some n) :
    n < 2 ^ xs.length := by
  induction xs generalizing n with
  | nil => simp [decodeDigits] at value
  | cons b rest ih =>
    cases b <;> (try simp [decodeDigits] at value)
    · cases rest <;> simp [decodeDigits] at value
      subst n; decide
    · cases result : decodeDigits rest <;> simp [result] at value
      have bound := ih _ result
      simp only [List.length_cons, Nat.pow_succ]
      omega
    · cases result : decodeDigits rest <;> simp [result] at value
      have bound := ih _ result
      simp only [List.length_cons, Nat.pow_succ]
      omega

#print axioms ringOutput_length
#print axioms clockwise_cells
#print axioms readNumbered_work
#print axioms decodeDigits_value
end Roadmap45.ReadoutWork
