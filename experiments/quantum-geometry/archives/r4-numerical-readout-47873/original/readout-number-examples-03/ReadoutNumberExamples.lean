import ReadoutAllPayload

set_option autoImplicit false

namespace Roadmap45.ReadoutWork

open Turing PartrecToTM2
open D5.S0.Computability.WordNetwork
open D5.S3.Quantum.Algebra.AffineWalsh
open BiTagTM0Ring (Letter TapeLists letterIndex)
open BiTagUniversalReduction (sourceLetters sourceNativeStates sourceControl)
open BiTagUniversalNumbering (alphabetIndex)
open private readPresent from D5.S0.Computability.WordNetwork.BiTagUniversalSource

private def numberCell (main : Option Γ') : Fin 1250 :=
  alphabetIndex (false, fun k => if k = K'.main then main else none)

private def native : TapeLists (Fin 1250) :=
  ⟨[], numberCell (some .cons), [numberCell (some .bit1), numberCell (some .bit1)]⟩

private def noMarker : TapeLists (Fin 1250) :=
  ⟨[], numberCell (some .bit0), [numberCell (some .bit1), numberCell (some .bit1)]⟩

private def terminalLetters (output : TapeLists (Fin 1250)) :
    List (BiTagTerminalReadout.Letter (BiTagTM0Ring.letters 1250)) :=
  (BiTagTM0Ring.haltedRing output).map (fun label => ⟨letterIndex 1250 label,false⟩)

private def asWord (output : TapeLists (Fin 1250)) : Tape :=
  encodeTape (BiTagTerminalReadout.terminalTape (sourceControl+2) 1 0 [] []
    (terminalLetters output))

private theorem numberNative :
    BiTagUniversalNumbering.readNumbered native = some 3 := by decide +kernel

private theorem numberBroken :
    BiTagUniversalNumbering.readNumbered noMarker = none := by decide +kernel

private theorem correct_payload (output : TapeLists (Fin 1250)) :
    BiTagTerminalReadout.decodeWords sourceLetters (sourceControl+2) (asWord output) =
      some (⟨sourceControl+1, by omega⟩,
        (BiTagTM0Ring.haltedRing output).map (letterIndex 1250)) := by
  rw [asWord, BiTagTerminalReadout.decodeWords, decode_encode_tape]
  have read := BiTagTerminalReadout.decode_terminal (sourceControl+2) 1 (by omega)
    (by decide) 0 [] [] (terminalLetters output)
  simpa [terminalLetters, List.map_map, Function.comp_def] using read
open private observePayload from
  D5.S3.Quantum.Algebra.AffineWalsh.BiTagSixStateUniversal

private theorem read_example (output : TapeLists (Fin 1250)) :
    BiTagSixStateUniversal.readValue (asWord output) =
      BiTagUniversalNumbering.readNumbered output := by
  unfold BiTagSixStateUniversal.readValue
  rw [correct_payload]
  simp only [Option.bind_some, observePayload]
  let raw := (BiTagTM0Ring.haltedRing output).map (letterIndex 1250)
  have rawNonempty : raw ≠ [] := by
    simp [raw, BiTagTM0Ring.haltedRing]
  cases h : raw with
  | nil => exact False.elim (rawNonempty h)
  | cons first rest =>
    let state : Fin (sourceControl+2) := ⟨sourceControl+1, by omega⟩
    let c : BiTagClockwise.Config sourceLetters sourceControl := ⟨state,first,rest⟩
    have term : state = BiTagClockwise.terminal sourceControl := rfl
    change (BiTagClockwise.decodeHalt ([], state, raw)).bind
      (fun cfg => (BiTagTM0Ring.decodeClockwise (g:=1250) (k:=sourceNativeStates) cfg).bind
        BiTagUniversalNumbering.readNumbered) = _
    have decode : BiTagClockwise.decodeHalt ([], state, raw) = some c := by
      simp [c,h,BiTagClockwise.decodeHalt,term]
    rw [decode, Option.bind_some]
    have ring : c.ring = raw := h.symm
    have outputEq : BiTagTM0Ring.decodeClockwise (g:=1250) (k:=sourceNativeStates) c = some output := by
      unfold BiTagTM0Ring.decodeClockwise
      rw [ite_eq_left term, ring]
      simp only [raw,List.map_map]
      rw [show (letterIndex 1250).symm ∘ letterIndex 1250 = id by
        funext x; exact (letterIndex 1250).symm_apply_apply x]
      rw [List.map_id, BiTagTM0Ring.decode_halt]
    rw [outputEq,Option.bind_some]

example : BiTagSixStateUniversal.readValue (asWord native) = some 3 :=
  (read_example native).trans numberNative

example : BiTagSixStateUniversal.readValue (asWord noMarker) = none :=
  (read_example noMarker).trans numberBroken

example : ∀ t n, BiTagSixStateUniversal.readValue t = some n → ∃ units,
    readerBudget t n units ∧ units ≤ 15 * t.size + 1 :=
  readValue_budget

#eval BiTagSixStateUniversal.readValue (asWord native)
#eval BiTagSixStateUniversal.readValue (asWord noMarker)
#print axioms read_example
#print axioms numberNative
#print axioms numberBroken

end Roadmap45.ReadoutWork
