import TerminalLayout
import Batteries.Tactic.OpenPrivate

set_option autoImplicit false
set_option maxRecDepth 8192
set_option maxHeartbeats 140000

namespace D5.S0.Computability.WordNetwork.Q6After500

open BiTagInput BiTagPhases
open TerminalOnlyObstruction (afterMoves)
open private atPrintRight printLeftStart markedRightLetter right_writes_end scanRightLeft_eq
  print_left_prefix markedRightLetter_scannable
  from D5.S0.Computability.WordNetwork.BiTagPhaseIndexPrint
open private load_left_text dividers_decompose load_terminal_divider_count raw_data_edge
  from D5.S0.Computability.WordNetwork.BiTagPhaseTerminal

def rightPrintEntry (marks data : List Complexity.Symbol) : Configuration :=
  atPrintRight ((.blank :: marks) ++ [b, g, .blank]) (data ++ [b])

private theorem loadedCountedRightEntry {q h : Nat} (p : Input q h)
    (tags : 2 ≤ h) (atHead : p.beforeTag = []) (terminal : p.tag.val + 1 = h) :
    ∃ (blocks : List (List Complexity.Symbol)) (marks data : List Complexity.Symbol),
      blocks.length + 1 = 8 * q * (h + 1) + 5 ∧
      afterMoves (indexTicks (List.replicate (2 * p.spacerBlocks) g) blocks + 1) (load p) =
        some (rightPrintEntry marks data) := by
  obtain ⟨text, indexable, leftText⟩ := load_left_text p
  obtain ⟨first, blocks, top, behind, split⟩ := dividers_decompose text [b, g, .blank] indexable
  let rows := first :: blocks
  let expandedRows : List (List Complexity.Symbol) := [] :: [] :: rows
  let used := List.replicate (2 * p.spacerBlocks) g
  let symbols := p.afterTag.flatMap aData ++ [b]
  have leftEq : (load p).tape.left = used ++ sep :: dividers [b, g, .blank] expandedRows := by
    rw [leftText]
    change used ++ sep :: sep :: sep :: (text ++ sep :: [b, g, .blank]) = _
    rw [split]; rfl
  have rowGreen (block : List Complexity.Symbol) (mem : block ∈ rows) : isGreen block := by
    rcases List.mem_cons.mp mem with rfl | tail
    · exact top
    · exact behind block tail
  have countEq : expandedRows.length + 1 = 8 * q * (h + 1) + 5 := by
    have count := load_terminal_divider_count p tags
    have greenUsed (word : Complexity.Symbol) (mem : word ∈ used) : word = g := List.eq_of_mem_replicate mem
    have originalLeft : (load p).tape.left = used ++ sep :: sep :: sep :: dividers [b, g, .blank] rows := leftEq
    have sepCount (tail : List Complexity.Symbol) : countDividers (sep :: tail) = countDividers tail + 1 :=
      List.countP_cons_of_pos rfl
    rw [originalLeft] at count
    simp only [dividers_count_add, green_count used greenUsed, Nat.zero_add, sepCount,
      dividers_count rows [b, g, .blank] rowGreen] at count
    change rows.length + 0 + 1 + 1 + 1 = _ at count
    change rows.length + 1 + 1 + 1 = _
    omega
  have start : load p = ⟨0, ⟨used ++ sep :: dividers [b, g, .blank] expandedRows,
      List.replicate (expandedRows.length + 1) b ++ sep :: symbols⟩⟩ := by
    have rightEq : (load p).tape.right =
        List.replicate (8 * q * (h + 1) + 5) b ++ sep :: symbols := by
      simp [load, dataTape, eData, terminal, atHead, symbols, List.append_assoc]
    change (⟨0, ⟨(load p).tape.left, (load p).tape.right⟩⟩ : Configuration) = _
    rw [leftEq, rightEq, countEq]
  have green (block : List Complexity.Symbol) (mem : block ∈ expandedRows) : isGreen block := by
    change block ∈ [] :: [] :: first :: blocks at mem
    simp only [List.mem_cons] at mem
    rcases mem with rfl | rfl | rfl | tail
    · intro a impossible; cases impossible
    · intro a impossible; cases impossible
    · exact top
    · exact behind block tail
  have usedValid (word : Complexity.Symbol) (mem : word ∈ used) : word = g ∨ word = .blank :=
    Or.inl (List.eq_of_mem_replicate mem)
  have indexed := index_production_prefix expandedRows used [b, g, .blank] (sep :: symbols) usedValid green
  have startPrint : afterMoves 1 ⟨0, ⟨covered used expandedRows ++ [b, g, .blank], sep :: symbols⟩⟩ =
      some (atPrintRight ((.blank :: covered used expandedRows) ++ [b, g, .blank]) symbols) := rfl
  rw [start]
  exact ⟨expandedRows, _, p.afterTag.flatMap aData, countEq,
    afterMoves_add indexed startPrint⟩

open private terminal_shape from TerminalLayout

theorem terminalTagCountedRightEntry (t : NumberTape) (u : Nat) :
    ∃ (blocks : List (List Complexity.Symbol)) (marks data : List Complexity.Symbol),
      blocks.length + 1 =
        8 * BiTagUniversalReduction.sourceLetters * (BiTagUniversalReduction.sourceControl + 3) + 5 ∧
      afterMoves (indexTicks (List.replicate (2 * u) g) blocks + 1)
        (tagReady originalInput u finalTag (finalPayload t)) =
          some (rightPrintEntry marks data) := by
  obtain ⟨blocks, marks, data, count, path⟩ := loadedCountedRightEntry (terminalInput t u)
    (by omega) (by rfl) (by simp [terminalInput, finalTag, BiTagClockwise.terminal])
  exact ⟨blocks, marks, data, count, (terminal_shape t u) ▸ path⟩

#print axioms terminalTagCountedRightEntry
end D5.S0.Computability.WordNetwork.Q6After500
