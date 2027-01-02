import ReadoutNumerical
import ReadoutLetterLength

set_option autoImplicit false

namespace Roadmap45.ReadoutWork

open D5.S0.Computability.WordNetwork
open D5.S3.Quantum.Algebra.AffineWalsh
open BiTagTM0Ring (TapeLists)
open BiTagUniversalReduction (sourceLetters sourceNativeStates sourceControl)
open private observePayload from
  D5.S3.Quantum.Algebra.AffineWalsh.BiTagSixStateUniversal
open private readPresent from D5.S0.Computability.WordNetwork.BiTagUniversalSource

theorem halt_ring_exact {q n : Nat} (tag : Fin (n+2)) (letters : List (Fin q))
    (c : BiTagClockwise.Config q n)
    (read : BiTagClockwise.decodeHalt ([], tag, letters) = some c) :
    c.ring = letters := by
  cases letters with
  | nil => simp [BiTagClockwise.decodeHalt] at read
  | cons first rest =>
    simp only [BiTagClockwise.decodeHalt] at read
    split at read
    · have same := Option.some.inj read
      subst c
      rfl
    · simp at read

/-- This observation uses the original word, ring and numbered-tape readers,
and retains the field matching facts needed to charge each list traversal. -/
theorem readValue_parts (t : Tape) (value : Nat)
    (read : BiTagSixStateUniversal.readValue t = some value) :
    ∃ (tag : Fin (sourceControl+2)) (letters : List (Fin sourceLetters))
      (c : BiTagClockwise.Config sourceLetters sourceControl) (native : TapeLists (Fin 1250)),
      BiTagTerminalReadout.decodeWords sourceLetters (sourceControl+2) t = some (tag, letters) ∧
      BiTagClockwise.decodeHalt ([], tag, letters) = some c ∧
      BiTagTM0Ring.decodeClockwise (g:=1250) (k:=sourceNativeStates) c = some native ∧
      BiTagUniversalNumbering.readNumbered native = some value ∧
      c.ring = letters ∧
      native.left.length + native.right.length + 3 = letters.length ∧
      letters.length ≤ t.right.length := by
  unfold BiTagSixStateUniversal.readValue at read
  cases original : BiTagTerminalReadout.decodeWords sourceLetters (sourceControl+2) t with
  | none => simp [original] at read
  | some payload =>
    obtain ⟨tag,letters⟩ := payload
    simp only [original, Option.bind_some, observePayload] at read
    cases halted : BiTagClockwise.decodeHalt ([], tag, letters) with
    | none => simp [halted] at read
    | some c =>
      cases decoded : BiTagTM0Ring.decodeClockwise (g:=1250) (k:=sourceNativeStates) c with
      | none => simp [halted, decoded] at read
      | some native =>
        simp [halted, decoded] at read
        have ring := halt_ring_exact _ _ _ halted
        have lengths := clockwise_cells _ _ decoded
        rw [ring] at lengths
        exact ⟨tag, letters, c, native, rfl, halted, decoded, read, ring, lengths,
          decodeWords_length_le _ _ _ _ _ original⟩

/-- Charge the decoded ring map, its reversal, and up to two inspections
per position during the ring scan. Charge up to seven visits per native
head/right position for right reversal, alphabet and main track maps,
presence filtering, digit-list reversal and up to two digit inspections. -/
def postLetterAllowance (letters nativeHeadRight : Nat) : Nat :=
  4 * letters + 7 * nativeHeadRight

theorem readValue_allowance (t : Tape) (value : Nat)
    (read : BiTagSixStateUniversal.readValue t = some value) :
    ∃ (tag : Fin (sourceControl+2)) (letters : List (Fin sourceLetters))
      (c : BiTagClockwise.Config sourceLetters sourceControl) (native : TapeLists (Fin 1250)),
      BiTagTerminalReadout.decodeWords sourceLetters (sourceControl+2) t = some (tag, letters) ∧
      BiTagClockwise.decodeHalt ([], tag, letters) = some c ∧
      BiTagTM0Ring.decodeClockwise (g:=1250) (k:=sourceNativeStates) c = some native ∧
      BiTagUniversalNumbering.readNumbered native = some value ∧
      (inspectWordTerminal sourceLetters (sourceControl+2) t).1 +
        postLetterAllowance letters.length (native.right.length + 1) ≤
        t.size + 14 * t.right.length + 1 ∧
      value.size ≤ native.right.length + 1 := by
  obtain ⟨tag,letters,c,native,decoded,halted,recovered,numbered,_,lengths,fits⟩ := readValue_parts t value read
  refine ⟨tag,letters,c,native,decoded,halted,recovered,numbered,?_,?_⟩
  · have front := inspectWordTerminal_le sourceLetters (sourceControl+2) t
    unfold postLetterAllowance
    omega
  · let xs := (native.head :: native.right).map BiTagUniversalNumbering.alphabetIndex.symm
    let digits := (readPresent (xs.map BiTagUniversalSource.mainCell)).reverse
    have ⟨_,_,len,eq,_⟩ := readNumbered_work native
    change digits.length ≤ native.right.length + 1 at len
    change (countDigits digits).2 = BiTagUniversalNumbering.readNumbered native at eq
    rw [countDigits_result, numbered] at eq
    exact Nat.le_trans (Nat.size_le.mpr (decodeDigits_value digits value eq)) len

#print axioms readValue_parts
#print axioms readValue_allowance

end Roadmap45.ReadoutWork
