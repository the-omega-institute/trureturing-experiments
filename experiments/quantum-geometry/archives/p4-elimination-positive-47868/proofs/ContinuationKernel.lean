import PrefixFirstBlock
import Batteries.Tactic.OpenPrivate

set_option autoImplicit false
set_option maxRecDepth 8192

namespace Roadmap45.NormalFullContinuation

open D5.S0.Computability.WordNetwork
open D5.S0.Rewriting.TypedSKExecutableAcceptance (normalizingTarget)
open Roadmap45.RandomAccessTape (Window)
open Roadmap45.IndexedWindow.L2 (LiveTrace)
open Roadmap45.NormalPrefixFirstBlock (checked_step movedHead)
open private compile_cell_move from NormalTail

abbrev Snapshot := Fin 3596 × Nat × List Word × List Word

def Snapshot.tape (s : Snapshot) : Tape := ⟨s.2.2.1, s.2.2.2⟩

def Snapshot.source (s : Snapshot) : Roadmap45.NormalPrefixFirstBlock.Snapshot :=
  ⟨Fin.castLE (by decide : 3596 ≤ 4096) s.1, s.2.1, s.tape⟩

structure Move where
  state : Fin 3596
  scanned : Fin 4
  written : Fin 4
  direction : Direction
  next : Fin 3596

def Move.Valid (m : Move) : Prop :=
  (normalizingTarget.program.rom.get m.state).get m.scanned =
    .move m.written m.direction m.next

structure CertifiedMove where
  move : Move
  row : move.Valid

/-- Only the original two explicit tape sides are carried in the checker. -/
def Snapshot.after (s : Snapshot) (m : Move) : Snapshot :=
  let t := s.tape.update m.written m.direction
  (m.next, movedHead s.2.1 m.direction, t.left, t.right)

def fits (s : Snapshot) : Prop :=
  s.2.2.1.length ≤ s.2.1 ∧ s.2.1 + s.2.2.2.length ≤ 256

instance (s : Snapshot) : Decidable (fits s) := by unfold fits; infer_instance

def leftRoom (head : Nat) : Direction → Prop
  | .left => 0 < head
  | .stay | .right => True

instance (head : Nat) (d : Direction) : Decidable (leftRoom head d) := by
  cases d <;> unfold leftRoom <;> infer_instance

def admissible (s : Snapshot) (m : Move) : Prop :=
  s.1 = m.state ∧ s.tape.scan.val = m.scanned.val ∧ fits s ∧
    s.2.1 < 256 ∧ leftRoom s.2.1 m.direction ∧ fits (s.after m)

instance (s : Snapshot) (m : Move) : Decidable (admissible s m) := by
  unfold admissible
  infer_instance

def check (s : Snapshot) (ms : List CertifiedMove) : Option Snapshot :=
  match ms with
  | [] => some s
  | m :: tail => if admissible s m.move then check (s.after m.move) tail else none

private theorem tick_at (s : Snapshot) (m : CertifiedMove)
    (good : admissible s m.move) :
    RandomAccessTape.IndexedProgram.tick normalizingTarget.program s.source.state s.source.window =
      .next (s.after m.move).source.state (s.after m.move).source.window := by
  obtain ⟨state, scan, left, headIn, leftIn, right⟩ := good
  have a : s.source.Valid := ⟨left.1, left.2, s.1.isLt⟩
  have b : (s.after m.move).source.Valid := ⟨right.1, right.2, m.move.next.isLt⟩
  have row : (normalizingTarget.program.rom.get ⟨s.source.state.val, a.2.2⟩).get m.move.scanned =
      .move m.move.written m.move.direction ⟨(s.after m.move).source.state.val,b.2.2⟩ := by
    change (normalizingTarget.program.rom.get s.1).get m.move.scanned =
      .move m.move.written m.move.direction m.move.next
    rw [state]
    exact m.row
  have left' (h : m.move.direction = .left) : 0 < s.2.1 := by
    rw [h] at leftIn
    exact leftIn
  exact checked_step s.source (s.after m.move).source a b m.move.scanned m.move.written
    m.move.direction row scan headIn left' rfl rfl

theorem checked (s t : Snapshot) (ms : List CertifiedMove)
    (run : check s ms = some t) :
    LiveTrace normalizingTarget.program ms.length s.source.state s.source.window
      t.source.state t.source.window := by
  induction ms generalizing s with
  | nil =>
    change some s = some t at run
    cases run
    exact .zero _ _
  | cons m tail ih =>
    by_cases good : admissible s m.move
    · have next : check (s.after m.move) tail = some t :=
        by simpa only [check, ite_eq_left good] using run
      exact .more (tick_at s m good) (ih _ next)
    · simp [check, good] at run

#print axioms checked
end Roadmap45.NormalFullContinuation
