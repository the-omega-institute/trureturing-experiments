import ReadoutWork

set_option autoImplicit false
namespace Roadmap45.ReadoutWork

open D5.S0.Computability.WordNetwork

private def good : Tape := ⟨[0, 3], [0, 1, 2, 2]⟩
private def badLeft : Tape := ⟨[0, 4], good.right⟩
private def badRight : Tape := ⟨good.left, [0, 1, 4, 2]⟩

private def terminal : Tape :=
  encodeTape (BiTagTerminalReadout.terminalTape 2 3 1 [.blank, .sep] []
    ([⟨1, false⟩] : List (BiTagTerminalReadout.Letter 4)))

example : (tapePass good).1 = 6 ∧ (tapePass good).2 = decodeTape good ∧
    frontVisits good = 10 := by decide

example : (tapePass badLeft).1 = 2 ∧ decodeTape badLeft = none ∧
    BiTagTerminalReadout.decodeWords 4 2 badLeft = none := by decide

example : (tapePass badRight).1 = 5 ∧ decodeTape badRight = none ∧
    BiTagTerminalReadout.decodeWords 4 2 badRight = none := by decide

example : BiTagTerminalReadout.decodeWords 4 2 terminal = some (1, [1]) := by
  rw [terminal, BiTagTerminalReadout.decodeWords, decode_encode_tape]
  exact BiTagTerminalReadout.decode_terminal 2 3 (by decide) (by decide) 1
    [.blank, .sep] [] ([⟨1, false⟩] : List (BiTagTerminalReadout.Letter 4))

example : (tapePass terminal).1 = terminal.size ∧ frontVisits terminal = 48 := by decide

private def longSource : Complexity.Tape :=
  ⟨List.replicate 43 .blank, List.replicate 256 (.bit false)⟩

private def long : Tape := encodeTape longSource

example : (tapePass long).1 = 299 ∧ frontVisits long = 555 := by
  have read : decodeTape long = some longSource := decode_encode_tape longSource
  have count := (tapePass_success _ _ read).1
  unfold frontVisits
  rw [count]
  simp only [long, longSource, Tape.size, encodeTape,
    List.length_map, List.length_replicate]
  decide

#eval (tapePass good).1
#eval ((tapePass badLeft).1, (tapePass badRight).1)
#eval (terminal.size, terminal.right.length, frontVisits terminal)
#eval (long.size, long.right.length, frontVisits long)

end Roadmap45.ReadoutWork
