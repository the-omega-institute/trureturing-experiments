import ShortRun
set_option autoImplicit false
namespace D5.S0.Rewriting.P4Radix.Checker
open D5.S0.Computability.WordNetwork
open Nat.Partrec (Code)
open private Scalar Scalar.code Scalar.value Scalar.correct fst snd arg lit inc comp pair
  choose from D5.S0.Rewriting.TypedSKRunCode
open private lessFlag lessFlag_value equalFlag equalFlag_value from PairBoundaryCode
open private tail push length head state head_value tail_value push_value from Six03
open private constant_value from SharedROM
open private dispatch_value comp_eval from D5.S0.Rewriting.TypedSKRunCode
open private command cellData from ShortTick

/-- A measured continuation for the original row encoding opcode 11.
The state is taken from the ROM result. Reject all other opcodes here. -/
private def body (d : Nat) : Scalar :=
  let l := comp fst snd
  let r := comp snd snd
  pair (pair (comp (pair (lit 0) fst) fst) (comp (push d) (pair (lit 3) l)))
    (comp (tail d) r)

private def acceptRight (d : Nat) : Scalar :=
  let l := comp fst snd
  choose (comp lessFlag (pair (length l) (lit (2^d)))) (lit (Six.stop 3)) (body d)

private def rightRow (d : Nat) : Scalar :=
  let opcode := comp snd fst
  choose (comp equalFlag (pair opcode (lit 11))) (lit (Six.stop 3)) (acceptRight d)

def rightCode (net : Program 4008) (d : Nat) : Code :=
  .comp (Scalar.code (rightRow d)) (Scalar.code (pair (command net d) cellData))

theorem right_exact (net : Program 4008) (d : Nat) (c : Config) (q : Fin 4008) (h : Six.fits d c.tape)
    (l : c.tape.left.length < 2^d)
    (cmd : Scalar.value (command net d) (Six.start d c) = Nat.pair q.val 11) :
    (rightCode net d).eval (Six.start d c) =
      Part.some (Six.start d ⟨Fin.castLE net.fits q,c.tape.update 3 .right⟩) := by
  rw [rightCode, comp_eval, Scalar.correct, Part.bind_some, Scalar.correct]
  have left : (Digits.pack d c.tape.left).unpair.1 = c.tape.left.length := by
    simp [Digits.pack]
  rw [show Scalar.value (pair (command net d) cellData) (Six.start d c) = Nat.pair (Nat.pair q.val 11) (cells d c.tape) by
    rw [show Scalar.value (pair (command net d) cellData) (Six.start d c) = Nat.pair (Scalar.value (command net d) (Six.start d c)) (Scalar.value cellData (Six.start d c)) from rfl, cmd]
    simp only [cellData, comp, pair, fst, snd, Six.start, Six.frame, Nat.unpair_pair, cells]]
  simp only [rightRow, acceptRight, body, choose, cells, comp, pair, fst, snd, lit, length,
    Six.start, Six.frame, Nat.unpair_pair, equalFlag_value, ite_true, one_ne_zero, ite_false,
    left, lessFlag_value, l, tail_value _ _ h.2, Tape.update]
  have put := push_value d (3 : Word) c.tape.left
  have put' : Scalar.value (push d) (Nat.pair 3 (Digits.pack d c.tape.left)) =
      Digits.pack d ((3 : Word)::c.tape.left) := put
  rw [put']
  rfl

theorem right_tick (net : Program 4008) (d : Nat) (c : Config) (q : Fin 4008) (h : Six.fits d c.tape)
    (l : c.tape.left.length < 2^d) (s : Fin 4)
    (hs : c.tape.scan.val = s.val) (hq : c.state.val < 4008)
    (row : net.rom[c.state.val][s.val] = .move 3 .right q) :
    (rightCode net d).eval (Six.start d c) = Part.some (Six.observe d (Six.clip d (tick net c))) := by
  have scan : c.tape.scan.val < 4 := hs ▸ s.isLt
  have entry : Scalar.value (command net d) (Six.start d c) = Nat.pair q.val 11 := by
    have src := lookup_value net ⟨_,hq⟩ s
    simp only [command, dispatch_value, comp, pair, fst, snd, lit, state, Six.start, Six.frame,
      Nat.unpair_pair, head_value, constant_value, lessFlag_value, hq, ite_true, one_ne_zero, ite_false]
    rw [show (c.tape.right.headD 0).val = s.val from hs]
    simp only [s.isLt, ite_true, one_ne_zero, ite_false]
    rw [src]
    simp only [Program.wordTable, Vector.getElem_map, row, Instruction.toWords, Fin.val_castLE]
    rfl
  rw [right_exact net d c q h l entry]
  have ok : Six.fits d (c.tape.update 3 .right) := by
    have r := h.2
    simp only [Six.fits, Tape.update, List.length_cons, List.length_tail]
    omega
  have R : net.rom[c.state.val][c.tape.scan.val] = .move 3 .right q := by
    simpa only [hs] using row
  rw [tick, dite_eq_left hq, dite_eq_left scan, R]
  simp only [Six.clip, ok, ite_true, Six.observe]
  rfl

#print axioms right_exact
#print axioms right_tick
end D5.S0.Rewriting.P4Radix.Checker
