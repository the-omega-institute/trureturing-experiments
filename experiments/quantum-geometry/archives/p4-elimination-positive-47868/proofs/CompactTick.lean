import CompactTape
import Batteries.Tactic.OpenPrivate

set_option autoImplicit false
namespace D5.S0.Rewriting.P4CompactReplay

open Nat.Partrec (Code)
open D5.S0.Computability.WordNetwork
open private Scalar Scalar.code Scalar.value Scalar.correct fst snd lit arg comp pair
  below below_value dispatch dispatch_value indexLit indexLit_value select select_value
  from D5.S0.Rewriting.TypedSKRunCode
open private head tail cons from CompactTape

private def cells (t : Tape) : Nat := Nat.pair (side t.left) (side t.right)
private def running (c : Config) : Nat := Nat.pair 0 (Nat.pair c.state.val (cells c.tape))
private def result : Outcome → Nat
  | .next c => running c
  | .invalid .state => Nat.pair 1 0
  | .invalid .symbol => Nat.pair 2 0
  | .halt false t => Nat.pair 4 (cells t)
  | .halt true t => Nat.pair 5 (cells t)

private theorem head_value (xs : List Word) :
    Scalar.value head (side xs) = (xs.headD 0).val := by
  simpa only [popHead, Scalar.correct, Part.some_inj] using head_exact xs

private theorem tail_value (xs : List Word) :
    Scalar.value tail (side xs) = side xs.tail := by
  simpa only [popTail, Scalar.correct, Part.some_inj] using tail_exact xs

private theorem cons_value (w : Word) (xs : List Word) :
    Scalar.value cons (Nat.pair w.val (side xs)) = side (w :: xs) := by
  simpa only [push, Scalar.correct, Part.some_inj] using push_exact w xs

private def instruction {states : Nat} (i : Instruction states) : Scalar :=
  let left := fst
  let right := snd
  match i with
  | .halt b => pair (lit (if b then 5 else 4)) arg
  | .move s d q =>
    let put := comp cons (pair (lit s.val) (comp tail right))
    let nextTape := match d with
      | .stay => pair left put
      | .left => pair (comp tail left) (comp cons (pair (comp head left) put))
      | .right => pair (comp cons (pair (lit s.val) left)) (comp tail right)
    pair (lit 0) (pair (indexLit 12 q.val) nextTape)

private theorem instruction_value {states : Nat} (p : Program states)
    (i : Instruction states) (t : Tape) :
    Scalar.value (instruction i) (cells t) =
      result (match i with
        | .halt b => .halt b t
        | .move s d q => .next ⟨Fin.castLE p.fits q, t.update s d⟩) := by
  cases i with
  | halt b => cases b <;> rfl
  | move s d q =>
    have fits : q.val < 2 ^ 12 := q.isLt.trans_le p.fits
    let w : Word := Fin.castLE (by decide) s
    have bit (xs : List Word) : Scalar.value cons (Nat.pair s.val (side xs)) =
        side (w :: xs) := cons_value w xs
    cases d <;>
      simp only [instruction, pair, lit, fst, snd, comp, indexLit_value _ _ _ fits,
        result, running, cells, Nat.unpair_pair, Tape.update, tail_value, head_value, bit,
        cons_value, w, Fin.val_castLE]

private def row {states : Nat} (p : Program states) (q : Fin states) : Scalar :=
  select 2 (List.ofFn fun s : Fin 4 => instruction p.rom[q.val][s.val])

private def table {states : Nat} (p : Program states) : Scalar :=
  select 12 (List.ofFn (row p))

private def oneTick {states : Nat} (p : Program states) : Scalar :=
  let scan := comp head (comp snd snd)
  let next := comp (table p) (pair fst (pair scan snd))
  below fst (indexLit 13 states)
    (below scan (lit 4) next (lit (Nat.pair 2 0))) (lit (Nat.pair 1 0))

private theorem tick_value {states : Nat} (p : Program states) (c : Config) :
    Scalar.value (oneTick p) (Nat.pair c.state.val (cells c.tape)) = result (tick p c) := by
  have fits : states < 2 ^ 13 := by have := p.fits; norm_num; omega
  simp only [oneTick, below_value, fst, snd, lit, comp, indexLit_value _ _ _ fits, pair,
    Nat.unpair_pair, head_value, cells]
  split_ifs with hstate hsymbol
  · have hq : c.state.val < (List.ofFn (row p)).length := by simpa
    have hs : (c.tape.right.headD 0).val <
        (List.ofFn fun s : Fin 4 => instruction p.rom[c.state.val][s.val]).length := by
      simpa only [List.length_ofFn] using hsymbol
    have len : (List.ofFn (row p)).length ≤ 2 ^ 12 := by simpa using p.fits
    have scan : c.tape.scan.val < 4 := hsymbol
    rw [tick, dite_eq_left hstate, dite_eq_left scan]
    simp only [table, select_value _ _ len _ hq, List.getElem_ofFn, row,
      select_value 2 _ (by simp) _ hs]
    exact instruction_value p _ c.tape
  · have scan : ¬ c.tape.scan.val < 4 := hsymbol
    rw [tick, dite_eq_left hstate, dite_eq_right scan]
    rfl
  · simp [tick, hstate, result]

private def advance {states : Nat} (p : Program states) : Scalar :=
  dispatch fst (comp (oneTick p) snd) arg

def drive {states : Nat} (p : Program states) : Code := Scalar.code (advance p)
def start (c : Config) : Nat := running c
def observe (o : Outcome) : Nat := result o

theorem drive_exact {states : Nat} (p : Program states) (c : Config) :
    (drive p).eval (start c) = Part.some (observe (tick p c)) := by
  rw [drive, Scalar.correct]
  simpa [advance, dispatch_value, fst, snd, comp, start, running, observe] using tick_value p c

theorem frozen {states : Nat} (p : Program states) (tag payload : Nat) (h : tag ≠ 0) :
    (drive p).eval (Nat.pair tag payload) = Part.some (Nat.pair tag payload) := by
  rw [drive, Scalar.correct]
  simp [advance, dispatch_value, fst, arg, h]

#print axioms drive_exact
#print axioms frozen
end D5.S0.Rewriting.P4CompactReplay
