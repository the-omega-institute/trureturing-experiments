import Moves02
set_option autoImplicit false
namespace D5.S0.Rewriting.P4Radix.Checker
open D5.S0.Computability.WordNetwork
open Nat.Partrec (Code)
open private Scalar Scalar.code Scalar.value Scalar.correct fst snd arg lit inc comp pair
  dispatch dispatch_value from D5.S0.Rewriting.TypedSKRunCode
open private constant constant_value from SharedROM
open private lessFlag lessFlag_value from PairBoundaryCode
open private state tag head head_value from Six03

/-- Only the small address is sent into the 4008-row selector.
Opcodes 14 and 15 are local fault signals outside the source table. -/
private def command (net : Program 4008) (d : Nat) : Scalar :=
  let scan := comp (head d) snd
  let checked := dispatch (comp lessFlag (pair fst (constant 4008))) (lit (Nat.pair 0 14))
    (dispatch (comp lessFlag (pair snd (lit 4))) (lit (Nat.pair 0 15)) (lookup net))
  comp checked (pair state scan)

private def cellData : Scalar := pair (comp snd fst) snd
private def active (net : Program 4008) (d : Nat) : Scalar :=
  comp (applyToken d) (pair (command net d) cellData)

private theorem active_value (net : Program 4008) (d : Nat) (c : Config) (h : Six.fits d c.tape) :
    Scalar.value (active net d) (Six.start d c) = Six.observe d (Six.clip d (tick net c)) := by
  simp only [active, comp, pair, cellData, command, dispatch_value, state, fst, snd, lit,
    Six.start, Six.frame, Nat.unpair_pair, head_value, lessFlag_value, constant_value]
  rw [tick]
  by_cases q : c.state.val < 4008
  · rw [dite_eq_left q]
    by_cases s : c.tape.scan.val < 4
    · rw [dite_eq_left s]
      simp only [Tape.scan] at s
      simp only [q, s, ite_true, one_ne_zero, ite_false]
      have sel := lookup_value net ⟨_,q⟩ ⟨_,s⟩
      rw [sel]
      simp only [Program.wordTable, Vector.getElem_map, Tape.scan]
      have next := apply_value net d c.tape h net.rom[c.state.val][(c.tape.right.headD 0).val]
      simp only [cells, output] at next
      cases e : net.rom[c.state.val][(c.tape.right.headD 0).val] <;> rw [e] at next <;> exact next
    · rw [dite_eq_right s]
      simp only [Tape.scan] at s
      simp only [q, s, ite_true, one_ne_zero, ite_false, eq_self, Six.clip, Six.observe]
      rw [applyToken, chooseAt_value 4 0 _ _ _ (Nat.zero_le _) (by simp [comp, snd, fst])]
      simp [comp, fst, snd, token, lit]
  · rw [dite_eq_right q]
    simp only [q, ite_false, eq_self, ite_true, Six.clip, Six.observe]
    rw [applyToken, chooseAt_value 4 0 _ _ _ (Nat.zero_le _) (by simp [comp, snd, fst])]
    simp [comp, fst, snd, token, lit]

def advance (net : Program 4008) (d : Nat) : Scalar := dispatch tag (active net d) arg

theorem advance_value (net : Program 4008) (d : Nat) (c : Config) (h : Six.fits d c.tape) :
    Scalar.value (advance net d) (Six.start d c) = Six.observe d (Six.clip d (tick net c)) := by
  rw [advance, dispatch_value, show Scalar.value tag (Six.start d c) = 0 by
    simp [tag, comp, fst, Six.start, Six.frame], ite_eq_left rfl]
  exact active_value net d c h

def drive (net : Program 4008) (d : Nat) : Code := Scalar.code (advance net d)
def step : Code := drive p 6

theorem drive_exact (net : Program 4008) (d : Nat) (c : Config) (h : Six.fits d c.tape) :
    (drive net d).eval (Six.start d c) = Part.some (Six.observe d (Six.clip d (tick net c))) := by
  rw [drive, Scalar.correct, advance_value net d _ h]

theorem step_exact (c : Config) (h : Six.fits 6 c.tape) :
    step.eval (Six.start 6 c) = Part.some (Six.observe 6 (Six.clip 6 (tick p c))) :=
  drive_exact p 6 c h

#print axioms step_exact
end D5.S0.Rewriting.P4Radix.Checker
