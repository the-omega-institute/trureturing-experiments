import NormalTerminal
import Batteries.Tactic.OpenPrivate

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

private theorem compile_halt (m : Complexity.Machine) (fit : m.states + 1 ≤ 4096)
    (q : Fin (m.states + 1)) (s : Fin 4)
    (h : m.code q (symbolOfCode s) = .halt true) :
    (compile m fit).rom[q.val][s.val] = .halt true := by
  simp only [compile, Vector.getElem_ofFn]
  exact congrArg (fun cmd => match cmd with
    | Complexity.Instruction.halt b => Instruction.halt b
    | Complexity.Instruction.step s d q => Instruction.move (symbolCode s) (encodeDirection d) q) h

private theorem representative : TypedSKSharedLoop.certificate.representative 1275 =
    ⟨15255, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

private theorem source_entry : TypedSKSharedLoop.original.code
    ⟨15255, by decide +kernel⟩ (.bit true) = .halt true := by
  rfl

theorem terminal_instruction : normalizingTarget.program.rom[1275][2] = .halt true := by
  have source : TypedSKSharedLoop.compact.code 1275 (symbolOfCode 2) = .halt true := by
    change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1275)
      (.bit true)).mapState TypedSKSharedLoop.certificate.image = _
    rw [representative, source_entry]
    rfl
  exact compile_halt TypedSKSharedLoop.compact (by decide) 1275 2 source

private theorem indexed_halt_of_row {n : Nat} (p : Program n) (q : Word) (w : Window)
    (hq : q.val < n) (hs : w.scan.val < 4)
    (row : p.rom[q.val][w.scan.val] = .halt true) :
    RandomAccessTape.IndexedProgram.tick p q w = .halt true w := by
  simp only [RandomAccessTape.IndexedProgram.tick, dite_eq_left hq, dite_eq_left hs, row]

theorem terminal_halt :
    RandomAccessTape.IndexedProgram.tick normalizingTarget.program finalState finalWindow =
      .halt true finalWindow := by
  have hs : finalWindow.scan.val < 4 := by rw [scanned]; decide
  have coord : (⟨finalWindow.scan.val, hs⟩ : Fin 4) = 2 := Fin.ext (congrArg (fun a : Word => a.val) scanned)
  refine indexed_halt_of_row _ _ _ (by decide +kernel) hs ?_
  exact (congrArg (fun a : Fin 4 => normalizingTarget.program.rom[1275][a.val]) coord).trans
    terminal_instruction

theorem normal_path_of_trace
    (moves : LiveTrace normalizingTarget.program 103492 (normalizingTarget.initial fixture).state
      (initialWindow fixture) finalState finalWindow) : NormalPath finalState finalWindow :=
  ⟨moves, terminal_halt, present, symbols, delimiter⟩

#print axioms representative
#print axioms source_entry
#print axioms terminal_instruction
#print axioms terminal_halt
#print axioms normal_path_of_trace
end Roadmap45.NormalPathWitness
