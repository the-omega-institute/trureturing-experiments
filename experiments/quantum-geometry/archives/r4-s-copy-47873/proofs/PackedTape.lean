import RowCertificate
import Batteries.Tactic.OpenPrivate

set_option autoImplicit false

namespace Roadmap45.PackedReplay

open D5.S0.Computability
open Complexity (Symbol Tape Move Machine Config)
open WordNetwork (symbolCode symbolOfCode)

def push (a s : Nat) : Nat := a + 4 * s
def peek (s : Nat) : Nat := if s = 1 then 0 else s % 4
def pop (s : Nat) : Nat := if s = 1 then 1 else s / 4

/-- The final digit 1 preserves the exact list length, including trailing blanks. -/
def side : List Symbol → Nat
  | [] => 1
  | a :: as => push (symbolCode a).val (side as)

private theorem codeVal_lt (a : Symbol) : (symbolCode a).val < 4 := (symbolCode a).isLt

private theorem positive (s : List Symbol) : 0 < side s := by
  induction s with
  | nil => decide
  | cons a s ih =>
    unfold side push
    omega

private theorem cons_not_one (a : Symbol) (s : List Symbol) : side (a :: s) ≠ 1 := by
  have hs := positive s
  unfold side push
  omega

theorem peek_side (s : List Symbol) :
    peek (side s) = (symbolCode (s.headD .blank)).val := by
  cases s with
  | nil => rfl
  | cons a as =>
    have hi := codeVal_lt a
    simp only [List.headD_cons, peek, ite_eq_right (cons_not_one a as)]
    change ((symbolCode a).val + 4 * side as) % 4 = _
    omega

theorem pop_side (s : List Symbol) :
    pop (side s) = side s.tail := by
  cases s with
  | nil => rfl
  | cons a as =>
    have hi := codeVal_lt a
    simp only [List.tail_cons, pop, ite_eq_right (cons_not_one a as)]
    change ((symbolCode a).val + 4 * side as) / 4 = _
    omega

private theorem symbol_exact (a b : Symbol)
    (same : (symbolCode a).val = (symbolCode b).val) : a = b := by
  have hi : symbolCode a = symbolCode b := Fin.ext same
  have back (g : Symbol) : symbolOfCode (symbolCode g) = g := by
    cases g with
    | bit b => cases b <;> rfl
    | blank | sep => rfl
  exact (back a).symm.trans ((congrArg symbolOfCode hi).trans (back b))

theorem side_exact {a b : List Symbol} (same : side a = side b) : a = b := by
  induction a generalizing b with
  | nil =>
    cases b with
    | nil => rfl
    | cons a s => exact (cons_not_one a s same.symm).elim
  | cons a as ih =>
    cases b with
    | nil => exact (cons_not_one a as same).elim
    | cons b bs =>
      have h := (peek_side (a::as)).symm.trans
        ((congrArg peek same).trans (peek_side (b::bs)))
      have tail := (pop_side (a::as)).symm.trans
        ((congrArg pop same).trans (pop_side (b::bs)))
      simp only [List.headD_cons] at h
      simp only [List.tail_cons] at tail
      rw [symbol_exact a b h, ih tail]

structure Sides where
  left : Nat
  right : Nat
  deriving DecidableEq, Repr

def packTape (t : Tape) : Sides := ⟨side t.left, side t.right⟩

theorem tape_exact {a b : Tape} (same : packTape a = packTape b) : a = b := by
  cases a
  cases b
  exact congrArg₂ Tape.mk
    (side_exact (congrArg Sides.left same)) (side_exact (congrArg Sides.right same))

def write (a : Nat) (t : Sides) : Sides := ⟨t.left,push a (pop t.right)⟩

theorem write_pack (a : Symbol) (t : Tape) :
    write (symbolCode a).val (packTape t) = packTape (t.write a) := by
  cases t with
  | mk l r =>
    unfold write packTape Tape.write
    rw [pop_side, List.drop_one]
    rfl

def shift (d : Move) (t : Sides) : Sides :=
  match d with
  | .stay => t
  | .left => ⟨pop t.left, push (peek t.left) t.right⟩
  | .right => ⟨push (peek t.right) t.left, pop t.right⟩

theorem shift_pack (d : Move) (t : Tape) :
    shift d (packTape t) = packTape (t.move d) := by
  rcases t with ⟨l,r⟩
  cases d with
  | stay => rfl
  | left =>
    cases l with
    | nil => rfl
    | cons a rest =>
      change Sides.mk (pop (side (a::rest))) (push (peek (side (a::rest))) (side r)) = _
      rw [pop_side, peek_side]
      rfl
  | right =>
    cases r with
    | nil => rfl
    | cons a rest =>
      change Sides.mk (push (peek (side (a::rest))) (side l)) (pop (side (a::rest))) = _
      rw [pop_side, peek_side]
      rfl

structure Position where
  state : Nat
  tape : Sides
  deriving DecidableEq, Repr

def packConfig {m : Machine} (c : Config m) : Position :=
  ⟨c.state.val, packTape c.tape⟩

theorem config_exact {m : Machine} {a b : Config m} (same : packConfig a = packConfig b) :
    a = b := by
  cases a
  cases b
  exact congrArg₂ Config.mk
    (Fin.ext (congrArg Position.state same)) (tape_exact (congrArg Position.tape same))

abbrev Result := (Bool × Sides) ⊕ Position

def packResult {m : Machine} : (Bool × Tape) ⊕ Config m → Result
  | .inl (d,t) => .inl (d,packTape t)
  | .inr q => .inr (packConfig q)

#print axioms write_pack
#print axioms shift_pack
#print axioms tape_exact
#print axioms config_exact

end Roadmap45.PackedReplay
