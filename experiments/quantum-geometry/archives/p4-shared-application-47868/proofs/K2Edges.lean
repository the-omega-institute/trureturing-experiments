import K2Bridge
import IndexedWindow
import Batteries.Tactic.OpenPrivate

set_option autoImplicit false
set_option exponentiation.threshold 4096

namespace Roadmap45.IndexedWindow.K2Witness
open D5.S0.Computability.WordNetwork
open D5.S0.Rewriting
open TypedSKExecutableAcceptance (checkingTarget)
open Roadmap45.SharedApplicationP1 (A Γ root)
open TypedSKCodec (encodeResult encodeInput)
open RandomAccessTape (Window IndexedAdvances)
open LoadedCap (bits)
open private read_place from WindowLoad

open private compact compact_fits original candidate certificate from D5.S0.Rewriting.TypedSKCheckNetwork

private def key (i : Instruction 4008) : Nat × Nat × Nat :=
  match i with
  | .halt _ => (4,0,0)
  | .move s d q => (s.val, (match d with | .left => 0 | .stay => 1 | .right => 2), q.val)

private theorem key_eq (i : Instruction 4008) (s : Fin 4) (d : Direction) (q : Fin 4008)
    (h : key i = key (.move s d q)) : i = .move s d q := by
  cases i with
  | halt => simp [key] at h; omega
  | move a b c =>
    cases b <;> cases d <;> simp [key] at h <;> rw [Fin.ext h.1, Fin.ext h.2]

private theorem entry (r : Fin 4008) (a : Fin 4) (s : Fin 4) (d : Direction) (q : Fin 4008)
    (h : key (match (original.code (candidate.representative r) (symbolOfCode a)).mapState candidate.image with
        | .halt b => .halt b
        | .step v m t => .move (symbolCode v) (encodeDirection m) t) = key (.move s d q)) :
    checkingTarget.program.rom[r.val][a.val] = .move s d q := by
  change (compile compact compact_fits).rom[r.val][a.val] = _
  simp only [compile, Vector.getElem_ofFn]
  have hc : compact.code ⟨r.val, by exact r.isLt⟩ (symbolOfCode ⟨a.val, a.isLt⟩) =
      (original.code (candidate.representative r) (symbolOfCode a)).mapState candidate.image := by
    rfl
  rw [hc]
  apply key_eq
  revert h
  cases (original.code (candidate.representative r) (symbolOfCode a)).mapState candidate.image <;> intro h <;> exact h

private theorem stepAt (p : Program 4008) (w : Window) (r : Word) (a : Fin 4)
    (s : Fin 4) (d : Direction) (q : Fin 4008) (bound : r.val < 4008)
    (scan : w.scan.val = a.val) (room : w.Room d)
    (h : p.rom[r.val][a.val] = .move s d q) :
    RandomAccessTape.tick p r w = .next ⟨q.val, Nat.lt_of_lt_of_le q.isLt p.fits⟩ (w.move s d) := by
  rw [RandomAccessTape.tick, dite_eq_left bound, dite_eq_left (by rw [scan]; exact a.isLt)]
  simp only [scan,h,ite_eq_left room]

def afterFirst : Window := (initialWindow bits).move 2 .left
def beforeLast : Window := Window.place ⟨[0], 3 :: endTape.right⟩ 256 127


theorem rowFirst : checkingTarget.program.rom[0][2] = .move 2 .left 1 :=
  entry 0 2 2 .left 1 (by decide +kernel)
theorem rowLast : checkingTarget.program.rom[2815][3] = .move 3 .right 2833 :=
  entry 2815 3 3 .right 2833 (by decide +kernel)
#print axioms rowFirst
#print axioms rowLast
end Roadmap45.IndexedWindow.K2Witness
