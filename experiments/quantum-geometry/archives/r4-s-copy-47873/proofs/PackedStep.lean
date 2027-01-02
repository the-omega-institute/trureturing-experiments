import PackedTape
import Batteries.Tactic.OpenPrivate

set_option autoImplicit false

namespace Roadmap45.PackedReplay

open D5.S0.Computability
open Complexity (Machine Config Move Instruction)
open WordNetwork (symbolCode symbolOfCode)
open D5.S0.Computability.BinaryMachine.ControlQuotient (Checked)
open Roadmap45.IdentityCertificate (gathered gathered_eq rowOK)
open private unpackCode lookup verified_edge edge from RowCertificate

private def fetch (pages : Array Nat) (c : Position) : Nat :=
  let i := 4 * c.state + peek c.tape.right
  (pages[i/64]?.getD 0 >>> (16*(i%64))) % 65536

private def direction (tag : Nat) : Move :=
  if tag < 4 then .stay else if tag < 8 then .left else .right

private def applyRaw (states raw : Nat) (c : Position) : Option Result :=
  if raw = 0 then none else
    let v := raw - 1
    let tag := v % 16
    let next := v / 16
    if tag = 12 then some (.inl (false,c.tape))
    else if tag = 13 then some (.inl (true,c.tape))
    else if tag < 12 then
      if next < states then
        some (.inr ⟨next, shift (direction tag) (write (tag % 4) c.tape)⟩)
      else none
    else none

def step (states : Nat) (pages : Array Nat) (c : Position) : Option Result :=
  applyRaw states (fetch pages c) c

private theorem code_value (s : Fin 4) : (symbolCode (symbolOfCode s)).val = s.val := by
  have all : ∀ t : Fin 4, (symbolCode (symbolOfCode t)).val = t.val := by decide +kernel
  exact all s

private def stepBy {m : Machine} (c : Config m) (i : Instruction (m.states+1)) :
    (Bool × Complexity.Tape) ⊕ Config m :=
  match i with
  | .halt b => .inl (b,c.tape)
  | .step sym dir q => .inr ⟨q, (c.tape.write sym).move dir⟩

private theorem applying {m : Machine} (c : Config m) (raw : Nat) :
    applyRaw (m.states+1) raw (packConfig c) =
      (unpackCode (m.states+1) raw).map (fun i => packResult (stepBy c i)) := by
  unfold applyRaw unpackCode
  split
  · rfl
  · dsimp only
    split
    · rfl
    · split
      · rfl
      · split
        · split
          · simp only [Option.map_some, direction, stepBy, packResult, packConfig,
              ← shift_pack, ← write_pack, code_value]
          · rfl
        · rfl

theorem step_sound (m : Machine) (pages : Array Nat)
    (checked : Checked (rowOK m pages) 0 (m.states+1))
    (c : Config m) (out : Result)
    (seen : step (m.states+1) pages (packConfig c) = some out) :
    packResult (Complexity.step m c) = out := by
  unfold step at seen
  rw [applying] at seen
  have row : unpackCode (m.states+1) (fetch pages (packConfig c)) =
      lookup pages c.state c.tape.read := by
    unfold fetch lookup Roadmap45.IdentityCertificate.rowKey
    simp only [packConfig, packTape, peek_side, Complexity.Tape.read]
  rw [row] at seen
  cases h : lookup pages c.state c.tape.read with
  | none => simp only [h, Option.map_none, reduceCtorEq] at seen
  | some i =>
    have actual := verified_edge m pages checked c.state c.tape.read
    simp only [edge, h, decide_eq_true_eq] at actual
    simp only [h, Option.map_some] at seen
    unfold Complexity.step
    rw [actual]
    exact Option.some.inj seen

#print axioms step_sound

end Roadmap45.PackedReplay
