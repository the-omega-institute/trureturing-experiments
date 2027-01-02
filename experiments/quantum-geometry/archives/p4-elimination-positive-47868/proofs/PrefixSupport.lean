import NormalTail
import Batteries.Tactic.OpenPrivate

set_option autoImplicit false
set_option maxRecDepth 8192

namespace Roadmap45.NormalPrefixFirstBlock

open D5.S0.Computability.WordNetwork
open D5.S0.Rewriting.TypedSKExecutableAcceptance (normalizingTarget)
open Roadmap45.RandomAccessTape (Window)
open private at_place from NormalTail

structure Snapshot where
  state : Word
  head : Nat
  tape : Tape

def Snapshot.window (s : Snapshot) : Window := Window.place s.tape 256 s.head

def Snapshot.Valid (s : Snapshot) : Prop :=
  s.tape.left.length ≤ s.head ∧ s.head + s.tape.right.length ≤ 256 ∧ s.state.val < 3596

def movedHead (h : Nat) : Direction → Nat
  | .left => h-1
  | .stay => h
  | .right => h+1

theorem checked_step (a b : Snapshot) (av : a.Valid) (bv : b.Valid)
    (scanned written : Fin 4) (direction : Direction)
    (row : (normalizingTarget.program.rom.get ⟨a.state.val, av.2.2⟩).get scanned =
      .move written direction ⟨b.state.val,bv.2.2⟩)
    (reads : a.tape.scan.val = scanned.val)
    (headIn : a.head < 256)
    (leftIn : direction = .left → 0 < a.head)
    (headOut : movedHead a.head direction = b.head)
    (tapeOut : a.tape.update written direction = b.tape) :
    RandomAccessTape.IndexedProgram.tick normalizingTarget.program a.state a.window =
      .next b.state b.window := by
  have tape : a.window.toTape = a.tape := Window.place_exact _ _ _ av.1 av.2.1
  have scan : a.window.scan.val = scanned.val := by
    rw [Window.scan_exact, tape]
    exact reads
  have room : a.window.Room direction := by
    cases direction with
    | left => exact ⟨leftIn rfl, by simpa only [Snapshot.window, Window.place, Array.size_ofFn] using headIn⟩
    | right => simpa only [Snapshot.window, Window.Room, Window.place, Array.size_ofFn] using headIn
    | stay => simpa only [Snapshot.window, Window.Room, Window.place, Array.size_ofFn] using headIn
  have head : (a.window.move written direction).pos = b.head := by
    cases direction <;> exact headOut
  exact at_place a.state b.state a.tape b.tape a.head b.head
    av.1 av.2.1 bv.1 bv.2.1 av.2.2 bv.2.2 scanned scan written direction row room head tapeOut

#print axioms checked_step
end Roadmap45.NormalPrefixFirstBlock
