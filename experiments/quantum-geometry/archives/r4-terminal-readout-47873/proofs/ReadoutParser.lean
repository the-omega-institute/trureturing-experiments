import ReadoutWork

set_option autoImplicit false
namespace Roadmap45.ReadoutWork

open D5.S0.Computability.WordNetwork
open BiTagTerminalReadout (readLetter)
open private blocks isBlank from D5.S0.Computability.WordNetwork.BiTagTerminalReadout

/-- Count inspected symbol positions. The separator case may inspect the
following position to distinguish the two-separator delimiter. -/
def inspectBlocks (q h : Nat) :
    List Complexity.Symbol → Nat → List (Fin q) → Nat × Option (List (Fin q))
  | [], _, _ => (0, none)
  | .bit false :: rest, n, xs =>
    let after := inspectBlocks q h rest (n + 1) xs
    (1 + after.1, after.2)
  | .sep :: .sep :: _, n, xs => (2, if n = 0 then none else some xs)
  | .sep :: rest, n, xs =>
    let inspected := if rest.isEmpty then 1 else 2
    match readLetter q h n with
    | none => (inspected, none)
    | some a =>
      let after := inspectBlocks q h rest 0 (a :: xs)
      (inspected + after.1, after.2)
  | _ :: _, _, _ => (1, none)

theorem inspectBlocks_result (q h : Nat) (symbols : List Complexity.Symbol) (n : Nat)
    (xs : List (Fin q)) :
    (inspectBlocks q h symbols n xs).2 = blocks q h symbols n xs := by
  fun_induction inspectBlocks q h symbols n xs <;>
    simp_all (config := { zetaDelta := true }) [blocks]

theorem inspectBlocks_le (q h : Nat) (symbols : List Complexity.Symbol) (n : Nat)
    (xs : List (Fin q)) :
    (inspectBlocks q h symbols n xs).1 ≤ 2 * symbols.length := by
  fun_induction inspectBlocks q h symbols n xs <;>
    simp_all (config := { zetaDelta := true }) <;> (try split) <;> omega

/-- Count each leading blank and the first nonblank, when present.
The inspected nonblank is retained for the header parser. -/
def inspectBlanks : List Complexity.Symbol → Nat × List Complexity.Symbol
  | [] => (0, [])
  | .blank :: rest =>
    let after := inspectBlanks rest
    (1 + after.1, after.2)
  | letter :: rest => (1, letter :: rest)

theorem inspectBlanks_result (symbols : List Complexity.Symbol) :
    (inspectBlanks symbols).2 = symbols.dropWhile isBlank := by
  induction symbols with
  | nil => rfl
  | cons first rest ih =>
    cases first <;> simp [inspectBlanks, isBlank, List.dropWhile, ih]

theorem inspectBlanks_le (symbols : List Complexity.Symbol) :
    (inspectBlanks symbols).1 + (inspectBlanks symbols).2.length ≤ symbols.length + 1 := by
  induction symbols with
  | nil => decide
  | cons first rest ih =>
    cases first <;> simp [inspectBlanks] <;> omega

/-- This gives the exact letter payload of the fixed terminal parser and
counts reversal, header and delimited symbol inspections. Header
positions may also have been inspected while finding the first nonblank. -/
def inspectTerminal (q h : Nat) (t : Complexity.Tape) : Nat × Option (Fin h × List (Fin q)) :=
  if hh : 0 < h then
    let trimmed := inspectBlanks t.right.reverse
    match trimmed.2 with
    | .bit false :: .bit false :: .bit false :: .sep :: rest =>
      let after := inspectBlocks q h rest 0 []
      (t.right.length + trimmed.1 + 4 + after.1,
        after.2.map fun xs => (⟨h - 1, by omega⟩, xs))
    | other => (t.right.length + trimmed.1 + min 4 other.length, none)
  else (0, none)

theorem inspectTerminal_result (q h : Nat) (t : Complexity.Tape) :
    (inspectTerminal q h t).2 = BiTagTerminalReadout.decode q h t := by
  unfold inspectTerminal BiTagTerminalReadout.decode
  split
  · rw [← inspectBlanks_result]
    split <;> simp_all [inspectBlocks_result]
  · rfl

theorem inspectTerminal_le (q h : Nat) (t : Complexity.Tape) :
    (inspectTerminal q h t).1 ≤ 3 * t.right.length + 1 := by
  unfold inspectTerminal
  split
  · have bound := inspectBlanks_le t.right.reverse
    rw [List.length_reverse] at bound
    dsimp
    split
    · rename_i rest shape
      have n := inspectBlocks_le q h rest 0 []
      rw [shape] at bound
      simp only [List.length_cons] at bound
      dsimp
      omega
    · rename_i other mismatch
      have n : min 4 other.length ≤ other.length := Nat.min_le_right _ _
      dsimp
      omega
  · simp

/-- Visits only through the original terminal letter payload. -/
def inspectWordTerminal (q h : Nat) (t : Tape) : Nat × Option (Fin h × List (Fin q)) :=
  let initial := tapePass t
  match initial.2 with
  | none => (initial.1, none)
  | some decoded =>
    let final := inspectTerminal q h decoded
    (initial.1 + final.1, final.2)

theorem inspectWordTerminal_result (q h : Nat) (t : Tape) :
    (inspectWordTerminal q h t).2 = BiTagTerminalReadout.decodeWords q h t := by
  unfold inspectWordTerminal BiTagTerminalReadout.decodeWords
  dsimp
  rw [tapePass_result]
  cases decodeTape t <;> simp [inspectTerminal_result]

theorem inspectWordTerminal_le (q h : Nat) (t : Tape) :
    (inspectWordTerminal q h t).1 ≤ t.size + 3 * t.right.length + 1 := by
  unfold inspectWordTerminal
  dsimp
  rw [tapePass_result]
  cases observed : decodeTape t with
  | none =>
    dsimp
    have count := tapePass_le t
    omega
  | some decoded =>
    dsimp
    have count := (tapePass_success t decoded observed).1
    have same := (tapePass_success t decoded observed).2
    have extra := inspectTerminal_le q h decoded
    omega

#print axioms inspectWordTerminal_result
#print axioms inspectWordTerminal_le
end Roadmap45.ReadoutWork
