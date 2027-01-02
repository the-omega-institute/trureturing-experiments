import NormalPathBridge
import NormalMoveCertificate

set_option autoImplicit false
set_option exponentiation.threshold 4096
set_option maxRecDepth 8192

namespace Roadmap45.NormalPathWitness

open D5.S0.Computability.WordNetwork
open D5.S0.Computability.BinaryMachine.ControlQuotient
open D5.S0.Rewriting
open TypedSKExecutableAcceptance (normalizingTarget)
open Roadmap45.IndexedWindow.L2 (fixture LiveTrace initialWindow)
open Roadmap45.IndexedWindow (NormalPath)
open Roadmap45.RandomAccessTape (Window)

private theorem compile_cell_move (m : Complexity.Machine) (fit : m.states+1 ≤ 4096)
    (q : Fin (m.states+1)) (s : Fin 4) (b : Complexity.Symbol) (d : Complexity.Move)
    (q' : Fin (m.states+1)) (h : m.code q (symbolOfCode s) = .step b d q') :
    (compile m fit).rom[q.val][s.val] = .move (symbolCode b) (encodeDirection d) q' := by
  simp only [compile, Vector.getElem_ofFn]
  exact congrArg (fun cmd => match cmd with
    | Complexity.Instruction.halt b => Instruction.halt b
    | Complexity.Instruction.step s d q => Instruction.move (symbolCode s) (encodeDirection d) q) h

private theorem rep1229 : TypedSKSharedLoop.certificate.representative 1229 =
    ⟨14627, by decide +kernel⟩ := by apply Fin.ext; decide +kernel
private theorem rep1243 : TypedSKSharedLoop.certificate.representative 1243 =
    ⟨14628, by decide +kernel⟩ := by apply Fin.ext; decide +kernel
private theorem rep1260 : TypedSKSharedLoop.certificate.representative 1260 =
    ⟨303, by decide +kernel⟩ := by apply Fin.ext; decide +kernel

def tailState0 : Word := 1229
def tailTape0 : Tape := ⟨[0], [3, 2, 2, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 2, 1, 1, 1, 1, 1, 1, 2, 2, 2, 2, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 2, 2, 2, 2, 1, 2, 1, 2, 1, 1, 2, 1, 1, 2, 1, 2, 3, 3, 3, 3, 3, 0, 0, 0, 0, 0]⟩
def tailWindow0 : Window := Window.place tailTape0 256 128

private theorem tailRow0 : normalizingTarget.program.rom[1229][3] = .move 3 .left 1229 := by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1229 3 (.sep) (.left) 1229
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1229)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1229]
  rfl

def tailState1 : Word := 1229
def tailTape1 : Tape := ⟨[], [0, 3, 2, 2, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 2, 1, 1, 1, 1, 1, 1, 2, 2, 2, 2, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 2, 2, 2, 2, 1, 2, 1, 2, 1, 1, 2, 1, 1, 2, 1, 2, 3, 3, 3, 3, 3, 0, 0, 0, 0, 0]⟩
def tailWindow1 : Window := Window.place tailTape1 256 127

private theorem tailRow1 : normalizingTarget.program.rom[1229][0] = .move 0 .right 1243 := by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1229 0 (.blank) (.right) 1243
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1229)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1229]
  rfl

def tailState2 : Word := 1243
def tailTape2 : Tape := ⟨[0], [3, 2, 2, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 2, 1, 1, 1, 1, 1, 1, 2, 2, 2, 2, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 2, 2, 2, 2, 1, 2, 1, 2, 1, 1, 2, 1, 1, 2, 1, 2, 3, 3, 3, 3, 3, 0, 0, 0, 0, 0]⟩
def tailWindow2 : Window := Window.place tailTape2 256 128

private theorem tailRow2 : normalizingTarget.program.rom[1243][3] = .move 3 .stay 1260 := by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1243 3 (.sep) (.stay) 1260
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1243)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1243]
  rfl

def tailState3 : Word := 1260
def tailTape3 : Tape := ⟨[0], [3, 2, 2, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 2, 1, 1, 1, 1, 1, 1, 2, 2, 2, 2, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 2, 2, 2, 2, 1, 2, 1, 2, 1, 1, 2, 1, 1, 2, 1, 2, 3, 3, 3, 3, 3, 0, 0, 0, 0, 0]⟩
def tailWindow3 : Window := Window.place tailTape3 256 128

private theorem tailRow3 : normalizingTarget.program.rom[1260][3] = .move 3 .right 1275 := by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1260 3 (.sep) (.right) 1275
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1260)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1260]
  rfl

private theorem at_place (q q' : Word) (t u : Tape) (h g : Nat)
    (left : t.left.length ≤ h) (right : h+t.right.length ≤ 256)
    (left' : u.left.length ≤ g) (right' : g+u.right.length ≤ 256)
    (qok : q.val < 3596) (q'ok : q'.val < 3596)
    (a : Fin 4) (scan : (Window.place t 256 h).scan.val = a.val)
    (s : Fin 4) (d : Direction)
    (row : normalizingTarget.program.rom[q.val][a.val] = .move s d ⟨q'.val,q'ok⟩)
    (room : (Window.place t 256 h).Room d)
    (head : ((Window.place t 256 h).move s d).pos = g)
    (tape : t.update s d = u) :
    RandomAccessTape.IndexedProgram.tick normalizingTarget.program q (Window.place t 256 h) =
      .next q' (Window.place u 256 g) := by
  have hs : (Window.place t 256 h).scan.val < 4 := scan.trans_lt a.isLt
  have scanEq : (⟨(Window.place t 256 h).scan.val, hs⟩ : Fin 4) = a := Fin.ext scan
  have actualRow := (congrArg (fun c : Fin 4 => normalizingTarget.program.rom[q.val][c.val]) scanEq).trans row
  exact checked_move normalizingTarget.program q _ _
    (Window.place_invariant _ _ _ left right) (Window.place_invariant _ _ _ left' right')
    qok hs s d ⟨q'.val,q'ok⟩ actualRow room head (by simp [Window.place])
    (by rw [Window.place_exact _ _ _ left right, Window.place_exact _ _ _ left' right', tape])

private theorem transition0 :
    RandomAccessTape.IndexedProgram.tick normalizingTarget.program tailState0 tailWindow0 =
      .next tailState1 tailWindow1 :=
  at_place tailState0 tailState1 tailTape0 tailTape1 128 127
    (by decide +kernel) (by decide +kernel) (by decide +kernel) (by decide +kernel)
    (by decide +kernel) (by decide +kernel) 3 (by decide +kernel) 3 .left
    tailRow0 (by decide +kernel) (by decide +kernel) (by rfl)

private theorem transition1 :
    RandomAccessTape.IndexedProgram.tick normalizingTarget.program tailState1 tailWindow1 =
      .next tailState2 tailWindow2 :=
  at_place tailState1 tailState2 tailTape1 tailTape2 127 128
    (by decide +kernel) (by decide +kernel) (by decide +kernel) (by decide +kernel)
    (by decide +kernel) (by decide +kernel) 0 (by decide +kernel) 0 .right
    tailRow1 (by decide +kernel) (by decide +kernel) (by rfl)

private theorem transition2 :
    RandomAccessTape.IndexedProgram.tick normalizingTarget.program tailState2 tailWindow2 =
      .next tailState3 tailWindow3 :=
  at_place tailState2 tailState3 tailTape2 tailTape3 128 128
    (by decide +kernel) (by decide +kernel) (by decide +kernel) (by decide +kernel)
    (by decide +kernel) (by decide +kernel) 3 (by decide +kernel) 3 .stay
    tailRow2 (by decide +kernel) (by decide +kernel) (by rfl)

private theorem transition3 :
    RandomAccessTape.IndexedProgram.tick normalizingTarget.program tailState3 tailWindow3 =
      .next finalState finalWindow :=
  at_place tailState3 finalState tailTape3 finalTape 128 129
    (by decide +kernel) (by decide +kernel) (by decide +kernel) (by decide +kernel)
    (by decide +kernel) (by decide +kernel) 3 (by decide +kernel) 3 .right
    tailRow3 (by decide +kernel) (by decide +kernel) (by rfl)

/-- Four original live moves from the exact retained late checkpoint. -/
theorem terminal_tail :
    LiveTrace normalizingTarget.program 4 tailState0 tailWindow0 finalState finalWindow :=
  .more transition0 (.more transition1 (.more transition2 (.more transition3 (.zero _ _))))

theorem normal_path_of_prefix
    (before : LiveTrace normalizingTarget.program 103488 (normalizingTarget.initial fixture).state
      (initialWindow fixture) tailState0 tailWindow0) :
    NormalPath finalState finalWindow :=
  normal_path_of_trace (live_append before terminal_tail)

#print axioms terminal_tail
#print axioms normal_path_of_prefix
end Roadmap45.NormalPathWitness
