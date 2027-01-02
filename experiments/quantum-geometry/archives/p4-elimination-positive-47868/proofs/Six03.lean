import Window
import CompactFinish
import Batteries.Tactic.OpenPrivate

set_option autoImplicit false
namespace D5.S0.Rewriting.P4Radix.Six
open D5.S0.Computability.WordNetwork
open Nat.Partrec (Code)
open private Scalar Scalar.code Scalar.value Scalar.correct fst snd arg lit inc pred comp pair
  dispatch dispatch_value select select_value repeatStep
  from D5.S0.Rewriting.TypedSKRunCode
open private lessFlag lessFlag_value from PairBoundaryCode
open private read slide from Digits
open private pull from Window

def table : Program 6 := compile biTagReference (by decide)

def fits (d : Nat) (t : Tape) : Prop :=
  t.left.length ≤ 2^d ∧ t.right.length ≤ 2^d
instance (d : Nat) (t : Tape) : Decidable (fits d t) :=
  inferInstanceAs (Decidable (_ ∧ _))

/-- The right side is the outer coordinate. Only the small state is
paired with the left side before the two sides are combined. -/
def frame (d tag q : Nat) (t : Tape) : Nat :=
  Nat.pair (Nat.pair (Nat.pair tag q) (Digits.pack d t.left)) (Digits.pack d t.right)
def start (d : Nat) (c : Config) : Nat := frame d 0 c.state.val c.tape
def stop (tag : Nat) : Nat := Nat.pair (Nat.pair (Nat.pair tag 0) 0) 0
def observe (d : Nat) : Option Outcome → Nat
  | none => stop 3
  | some (.next c) => start d c
  | some (.invalid .state) => stop 1
  | some (.invalid .symbol) => stop 2
  | some (.halt b t) => frame d (if b then 5 else 4) 0 t

/-- A failed capacity check is separate from the two source faults. -/
def clip (d : Nat) : Outcome → Option Outcome
  | .next c => if fits d c.tape then some (.next c) else none
  | o => some o

private def head (d : Nat) : Scalar := comp (read d) snd
private def tail (d : Nat) : Scalar :=
  pair (comp pred fst) (comp fst (comp (pull d) (pair snd (lit 0))))
private def push (d : Nat) : Scalar :=
  pair (comp inc (comp fst snd)) (comp fst (comp (slide d) (pair fst (comp snd snd))))

private theorem head_value (d : Nat) (ws : List Word) :
    Scalar.value (head d) (Digits.pack d ws) = (ws.headD 0).val := by
  simpa only [head, Digits.popHead, Scalar.correct, Part.some_inj] using Digits.head_exact d ws

private theorem tail_value (d : Nat) (ws : List Word) (h : ws.length ≤ 2^d) :
    Scalar.value (tail d) (Digits.pack d ws) = Digits.pack d ws.tail := by
  simpa only [tail, Digits.popTail, Scalar.correct, Part.some_inj] using Digits.tail_exact d ws h

private theorem push_value (d : Nat) (w : Word) (ws : List Word) :
    Scalar.value (push d) (Nat.pair w.val (Digits.pack d ws)) = Digits.pack d (w::ws) := by
  simpa only [push, Digits.push, Scalar.correct, Part.some_inj] using Digits.push_exact d w ws

private def length (s : Scalar) : Scalar := comp fst s
private def cells (d : Nat) (t : Tape) : Nat := Nat.pair (Digits.pack d t.left) (Digits.pack d t.right)

/-- Check the length of the growing side before executing either push. -/
private def instruction (d : Nat) (i : Instruction 6) : Scalar :=
  match i with
  | .halt b => pair (pair (lit (Nat.pair (if b then 5 else 4) 0)) fst) snd
  | .move s dir q =>
    let rest := comp (tail d) snd
    let write := comp (push d) (pair (lit s.val) rest)
    let next := fun (l r : Scalar) => pair (pair (lit (Nat.pair 0 q.val)) l) r
    let cap := lit (2^d)
    let limit := fun (n body : Scalar) =>
      dispatch (comp lessFlag (pair n cap)) (lit (stop 3)) body
    match dir with
    | .stay => next fst write
    | .left => limit (comp inc (comp pred (length snd)))
        (next (comp (tail d) fst) (comp (push d) (pair (comp (head d) fst) write)))
    | .right => limit (length fst) (next (comp (push d) (pair (lit s.val) fst)) rest)

private def applyInst (i : Instruction 6) (t : Tape) : Outcome :=
  match i with
  | .halt b => .halt b t
  | .move s dir q => .next ⟨Fin.castLE table.fits q, t.update s dir⟩

private theorem instruction_value (d : Nat) (i : Instruction 6) (t : Tape) (h : fits d t) :
    Scalar.value (instruction d i) (cells d t) = observe d (clip d (applyInst i t)) := by
  cases i with
  | halt b => simp only [instruction, applyInst, clip, observe, frame, cells, pair, lit, fst, snd, Nat.unpair_pair]
  | move s dir q =>
    let w : Word := Fin.castLE (by decide) s
    have put (xs : List Word) : Scalar.value (push d) (Nat.pair s.val (Digits.pack d xs)) =
        Digits.pack d (w::xs) := push_value d w xs
    have l := h.1
    have r := h.2
    have cap : 0 < 2^d := by positivity
    cases dir <;> simp only [instruction, applyInst, cells, comp, fst, snd, lit, pair, inc,
      Nat.unpair_pair, dispatch_value, lessFlag_value, length, pred, tail_value _ _ l,
      tail_value _ _ r, head_value, put, push_value, clip, fits, Tape.update, List.length_tail,
      List.length_cons, w]
    · rw [ite_eq_left (by constructor <;> omega)]
      rfl
    · simp only [Digits.pack, Nat.unpair_pair]
      by_cases ok : (t.right.length-1).succ < 2^d
      · simp only [ok, ite_true, one_ne_zero, ite_false, ite_eq_left (show t.left.length - 1 ≤ 2^d ∧ t.right.length - 1 + 1 + 1 ≤ 2^d by omega)]
        rfl
      · simp only [ok, ite_false, eq_self, ite_true, ite_eq_right (show ¬(t.left.length - 1 ≤ 2^d ∧ t.right.length - 1 + 1 + 1 ≤ 2^d) by omega)]
        rfl
    · simp only [Digits.pack, Nat.unpair_pair]
      by_cases ok : t.left.length < 2^d
      · simp only [ok, ite_true, one_ne_zero, ite_false, ite_eq_left (show t.left.length + 1 ≤ 2^d ∧ t.right.length - 1 ≤ 2^d by omega)]
        rfl
      · simp only [ok, ite_false, eq_self, ite_true, ite_eq_right (show ¬(t.left.length + 1 ≤ 2^d ∧ t.right.length - 1 ≤ 2^d) by omega)]
        rfl

/-- Compile the actual two-word entries, with holes for unused pair addresses. -/
private def slot (d : Nat) (k : Fin 36) : Scalar :=
  let (q,s) := k.val.unpair
  if hq : q < 6 then
    if hs : s < 4 then
      match Instruction.ofWords table.wordTable[q][s] with
      | some i => instruction d i
      | none => lit (stop 2)
    else lit (stop 2)
  else lit (stop 1)

private def rom (d : Nat) : Scalar := select 6 (List.ofFn (slot d))

private theorem rom_value (d : Nat) (q : Fin 6) (s : Fin 4) (t : Tape) (h : fits d t) :
    Scalar.value (rom d) (Nat.pair (Nat.pair q.val s.val) (cells d t)) =
      observe d (clip d (applyInst table.rom[q.val][s.val] t)) := by
  have addr : Nat.pair q.val s.val < 36 := by
    apply (Nat.pair_lt_max_add_one_sq _ _).trans_le
    have hx := q.isLt
    have hy := s.isLt
    exact Nat.pow_le_pow_left (show max q.val s.val + 1 ≤ 6 by omega) 2
  have len : (List.ofFn (slot d)).length ≤ 2^6 := by simp
  have ix : Nat.pair q.val s.val < (List.ofFn (slot d)).length := by simpa
  rw [rom, select_value 6 _ len _ ix, List.getElem_ofFn]
  have raw := table.wordTable_read q s
  change Instruction.ofWords table.wordTable[q.val][s.val] = some table.rom[q.val][s.val] at raw
  simp only [slot, Nat.unpair_pair, dite_eq_left q.isLt, dite_eq_left s.isLt, raw]
  exact instruction_value d _ t h

private def state : Scalar := comp snd (comp fst fst)
private def tag : Scalar := comp fst (comp fst fst)
private def tickCode (d : Nat) : Scalar :=
  let read := comp (head d) snd
  let args := pair (pair state read) (pair (comp snd fst) snd)
  let row := comp (rom d) args
  dispatch (comp lessFlag (pair state (lit 6))) (lit (stop 1))
    (dispatch (comp lessFlag (pair read (lit 4))) (lit (stop 2)) row)

private def advance (d : Nat) : Scalar := dispatch tag (tickCode d) arg

private theorem advance_value (d : Nat) (c : Config) (h : fits d c.tape) :
    Scalar.value (advance d) (start d c) = observe d (clip d (tick table c)) := by
  simp only [advance, tickCode, dispatch_value, tag, state, comp, fst, snd, lit, pair,
    start, frame, Nat.unpair_pair, head_value, lessFlag_value, eq_self, ite_true]
  by_cases q : c.state.val < 6
  · rw [tick, dite_eq_left q]
    by_cases s : c.tape.scan.val < 4
    · rw [dite_eq_left s]
      simp only [Tape.scan] at s
      simp only [q, s, ite_true, one_ne_zero, ite_false]
      have val := rom_value d ⟨_,q⟩ ⟨_,s⟩ c.tape h
      simp only [cells, applyInst] at val
      simp only [Tape.scan]
      cases eq : table.rom[c.state.val][(c.tape.right.headD 0).val] <;> rw [eq] at val <;> exact val
    · rw [dite_eq_right s]
      simp only [Tape.scan] at s
      simp only [q, s, ite_true, one_ne_zero, ite_false, eq_self, clip, observe]
  · rw [tick, dite_eq_right q]
    simp [q, clip, observe]

def step (d : Nat) : Code := Scalar.code (advance d)

theorem step_exact (d : Nat) (c : Config) (h : fits d c.tape) :
    (step d).eval (start d c) = Part.some (observe d (clip d (tick table c))) := by
  rw [step, Scalar.correct, advance_value d c h]

#print axioms step_exact
end D5.S0.Rewriting.P4Radix.Six
