import BinaryReplay
import D5.S0.Computability.BinaryMachine.ControlQuotient
import Batteries.Tactic.OpenPrivate

set_option autoImplicit false

namespace Roadmap45.IdentityCertificate

open D5.S0.Computability
open WordNetwork (symbolCode symbolOfCode)
open Complexity (Machine Symbol Move Instruction)
open D5.S0.Computability.BinaryMachine.ControlQuotient (Checked)
open private checked_at from D5.S0.Computability.BinaryMachine.ControlQuotient

def rawCode {n : Nat} : Instruction n → Nat
  | .halt false => 13
  | .halt true => 14
  | .step w d next =>
    let offset := match d with
      | .stay => 0
      | .left => 4
      | .right => 8
    1 + next.val * 16 + (symbolCode w).val + offset

def rowKey {n : Nat} (q : Fin n) (s : Symbol) : Nat := 4 * q.val + (symbolCode s).val

private def unpackCode (n raw : Nat) : Option (Instruction n) :=
  if raw = 0 then none else
    let v := raw - 1
    let tag := v % 16
    let next := v / 16
    if tag = 12 then some (.halt false)
    else if tag = 13 then some (.halt true)
    else if tag < 12 then
      if h : next < n then
        let dir := if tag < 4 then .stay else if tag < 8 then .left else .right
        some (.step (symbolOfCode ⟨tag % 4, Nat.mod_lt _ (by decide)⟩) dir ⟨next,h⟩)
      else none
    else none

private def lookup {n : Nat} (pages : Array Nat) (q : Fin n) (s : Symbol) :
    Option (Instruction n) :=
  let i := rowKey q s
  unpackCode n ((pages[i/64]?.getD 0 >>> (16*(i%64))) % 65536)

private def edge (m : Machine) (pages : Array Nat) (q : Fin (m.states+1)) (s : Symbol) :
    Bool :=
  match lookup pages q s with
  | none => true
  | some i => decide (m.code q s = i)

def rowOK (m : Machine) (pages : Array Nat) (i : Nat) : Bool :=
  if h : i < m.states+1 then
    let q : Fin (m.states+1) := ⟨i,h⟩
    edge m pages q .blank && edge m pages q (.bit false) &&
      edge m pages q (.bit true) && edge m pages q .sep
  else false

def gathered (m : Machine) (pages : Array Nat) : Machine :=
  { m with code := fun q s => (lookup pages q s).getD (m.code q s) }

private theorem verified_edge (m : Machine) (pages : Array Nat)
    (checked : Checked (rowOK m pages) 0 (m.states+1))
    (q : Fin (m.states+1)) (s : Symbol) :
    edge m pages q s = true := by
  have row := checked_at checked q.val q.isLt
  simp only [Nat.zero_add, rowOK, dite_eq_left q.isLt, Fin.eta, Bool.and_eq_true] at row
  cases s with
  | blank => exact row.1.1.1
  | bit b =>
    cases b
    · exact row.1.1.2
    · exact row.1.2
  | sep => exact row.2

theorem gathered_eq (m : Machine) (pages : Array Nat)
    (checked : Checked (rowOK m pages) 0 (m.states+1)) :
    gathered m pages = m := by
  have codeEq : ∀ (q : Fin (m.states+1)) (s : Symbol),
      (lookup pages q s).getD (m.code q s) = m.code q s := by
    intro q s
    have good := verified_edge m pages checked q s
    cases h : lookup pages q s with
    | none => rfl
    | some i =>
      simp only [edge, h, decide_eq_true_eq] at good
      exact good.symm
  unfold gathered
  rw [show (fun q s => (lookup pages q s).getD (m.code q s)) = m.code from funext fun q => funext (codeEq q)]

#print axioms gathered_eq

end Roadmap45.IdentityCertificate
