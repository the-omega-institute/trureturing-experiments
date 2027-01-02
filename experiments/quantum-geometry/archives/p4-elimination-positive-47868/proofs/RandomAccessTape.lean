import D5.S0.Computability.WordNetwork.Tape
import Init.Data.List.OfFn
import Init.Data.Array.Lemmas
import Lean.Elab.Tactic.Omega

set_option autoImplicit false

namespace Roadmap45.RandomAccessTape

open D5.S0.Computability.WordNetwork

/-- Fixed array coordinates. The left length excludes the head; the right
length includes it when explicit. The head may be one cell past the array
only while it is an implicit blank. -/
structure Window where
  cells : Array Word
  pos : Nat
  leftLen : Nat
  rightLen : Nat

namespace Window

def read (w : Window) (i : Nat) : Word := w.cells[i]?.getD 0

def left (w : Window) : List Word :=
  List.ofFn fun i : Fin w.leftLen => w.read (w.pos - (i.val + 1))

def right (w : Window) : List Word :=
  List.ofFn fun i : Fin w.rightLen => w.read (w.pos + i.val)

def toTape (w : Window) : Tape := ⟨w.left, w.right⟩

/-- Padding outside the represented interval is implicitly zero. This
permits materializing a neighboring blank without a second array write. -/
def Fits (w : Window) : Prop :=
  w.leftLen ≤ w.pos ∧ w.pos + w.rightLen ≤ w.cells.size

def Padded (w : Window) : Prop :=
  ∀ i, i < w.pos - w.leftLen ∨ w.pos + w.rightLen ≤ i → w.read i = 0

def Invariant (w : Window) : Prop := w.Fits ∧ w.Padded

def scan (w : Window) : Word := if w.rightLen = 0 then 0 else w.read w.pos

def Room (w : Window) : Direction → Prop
  | .left => 0 < w.pos ∧ w.pos < w.cells.size
  | .stay | .right => w.pos < w.cells.size

instance (w : Window) (d : Direction) : Decidable (w.Room d) := by
  cases d <;> unfold Room <;> infer_instance

def symbol (s : Fin 4) : Word := Fin.castLE (by decide : 4 ≤ 4096) s

/-- Exactly one indexed write at the old head. Changes in the head position
or in either explicit length never shift the array. -/
def move (w : Window) (s : Fin 4) (d : Direction) : Window :=
  let cells := w.cells.setIfInBounds w.pos (symbol s)
  match d with
  | .stay => ⟨cells, w.pos, w.leftLen, max 1 w.rightLen⟩
  | .left => ⟨cells, w.pos - 1, w.leftLen - 1, max 1 w.rightLen + 1⟩
  | .right => ⟨cells, w.pos + 1, w.leftLen + 1, w.rightLen - 1⟩

private theorem headD_get (xs : List Word) : xs.headD 0 = xs[0]?.getD 0 := by
  cases xs <;> rfl

theorem scan_exact (w : Window) : w.scan = w.toTape.scan := by
  change (if w.rightLen = 0 then 0 else w.read w.pos) = w.right.headD 0
  rw [headD_get]
  by_cases empty : w.rightLen = 0
  · have noneAt : w.right[0]? = none := List.getElem?_eq_none_iff.mpr (by simp [right, empty])
    simp [empty, noneAt]
  · have hi : 0 < w.right.length := by simp [right, Nat.pos_of_ne_zero empty]
    rw [ite_eq_right empty, List.getElem?_eq_getElem hi]
    simp [right, List.getElem_ofFn]

theorem cells_exact (w : Window) (s : Fin 4) (d : Direction) :
    (w.move s d).cells = w.cells.setIfInBounds w.pos (symbol s) := by
  cases d <;> rfl

theorem capacity_exact (w : Window) (s : Fin 4) (d : Direction) :
    (w.move s d).cells.size = w.cells.size := by
  rw [cells_exact, Array.size_setIfInBounds]

theorem read_move (w : Window) (s : Fin 4) (d : Direction) (i : Nat)
    (head : w.pos < w.cells.size) :
    (w.move s d).read i = if w.pos = i then symbol s else w.read i := by
  simp only [read, cells_exact, Array.getElem?_setIfInBounds]
  by_cases same : w.pos = i
  · subst i
    simp [head]
  · simp [same]

private theorem left_at (w : Window) (i : Nat) (bound : i < w.left.length) :
    w.left[i] = w.read (w.pos - (i+1)) :=
  List.getElem_ofFn bound

private theorem right_at (w : Window) (i : Nat) (bound : i < w.right.length) :
    w.right[i] = w.read (w.pos+i) :=
  List.getElem_ofFn bound

private theorem left_head (w : Window) :
    w.left.headD 0 = if w.leftLen = 0 then 0 else w.read (w.pos-1) := by
  rw [headD_get]
  by_cases empty : w.leftLen = 0
  · have noneAt : w.left[0]? = none := List.getElem?_eq_none_iff.mpr (by simp [left, empty])
    simp [empty, noneAt]
  · have hi : 0 < w.left.length := by simp [left, Nat.pos_of_ne_zero empty]
    simp [empty, List.getElem?_eq_getElem hi, left_at w 0 hi]

private theorem stay_left (w : Window) (s : Fin 4) (fits : w.Fits) (room : w.Room .stay) :
    (w.move s .stay).left = w.left := by
  apply List.ext_getElem (by simp [left, move])
  intro i ho hn
  rw [left_at, left_at, read_move _ _ _ _ room]
  have within : i < w.leftLen := by simpa [left] using hn
  have leftFits := fits.1
  have atLeft : w.pos ≠ w.pos - (i+1) := by omega
  simp only [move, atLeft, ite_false]

private theorem right_tail (w : Window) (s : Fin 4) (room : w.Room .right) :
    (w.move s .right).right = w.right.tail := by
  apply List.ext_getElem (by simp [right, move])
  intro i ho hn
  rw [right_at, List.getElem_tail, right_at, read_move _ _ _ _ room]
  have away : w.pos ≠ w.pos + 1 + i := by omega
  simp only [move, away, ite_false]
  rw [show w.pos + 1 + i = w.pos + (i+1) by omega]

private theorem right_left (w : Window) (s : Fin 4) (fits : w.Fits)
    (room : w.Room .right) :
    (w.move s .right).left = symbol s :: w.left := by
  apply List.ext_getElem (by simp [left, move])
  intro i ho hn
  rw [left_at, read_move _ _ _ _ room]
  cases i with
  | zero => simp [move]
  | succ j =>
    have within : j < w.leftLen := by simpa [left] using hn
    have leftFits := fits.1
    have shift : w.pos + 1 - (j + 1 + 1) = w.pos - (j+1) := by omega
    have away : w.pos ≠ w.pos - (j+1) := by omega
    simp only [move, shift, away, ite_false, List.getElem_cons_succ, left_at]

private theorem left_tail (w : Window) (s : Fin 4)
    (room : w.Room .left) :
    (w.move s .left).left = w.left.tail := by
  apply List.ext_getElem (by simp [left, move])
  intro i ho hn
  rw [left_at, List.getElem_tail, left_at, read_move _ _ _ _ room.2]
  have positive := room.1
  have shift : w.pos - 1 - (i + 1) = w.pos - (i + 1 + 1) := by omega
  have away : w.pos ≠ w.pos - (i + 1 + 1) := by omega
  simp only [move, shift, away, ite_false]

private theorem stay_right (w : Window) (s : Fin 4) (room : w.Room .stay) :
    (w.move s .stay).right = symbol s :: w.right.tail := by
  apply List.ext_getElem (by
    simp only [right, move, List.length_ofFn, List.length_cons, List.length_tail]
    omega)
  intro i ho hn
  rw [right_at, read_move _ _ _ _ room]
  cases i with
  | zero => simp [move]
  | succ j =>
    rw [List.getElem_cons_succ, List.getElem_tail, right_at]
    have away : w.pos ≠ w.pos + (j+1) := by omega
    simp only [move, away, ite_false]

private theorem left_right (w : Window) (s : Fin 4) (padding : w.Padded)
    (room : w.Room .left) :
    (w.move s .left).right = w.left.headD 0 :: symbol s :: w.right.tail := by
  apply List.ext_getElem (by
    simp only [right, move, List.length_ofFn, List.length_cons, List.length_tail]
    omega)
  intro i ho hn
  rw [right_at, read_move _ _ _ _ room.2]
  have positive := room.1
  cases i with
  | zero =>
    have away : w.pos ≠ w.pos - 1 := by omega
    simp only [move, Nat.add_zero, away, ite_false, List.getElem_cons_zero, left_head]
    by_cases empty : w.leftLen = 0
    · have beyond : w.pos - 1 < w.pos - w.leftLen := by omega
      simp [empty, padding _ (.inl beyond)]
    · simp [empty]
  | succ j =>
    have shift : w.pos - 1 + (j+1) = w.pos + j := by omega
    simp only [move, shift, List.getElem_cons_succ]
    cases j with
    | zero => simp
    | succ k =>
      rw [List.getElem_cons_succ, List.getElem_tail, right_at]
      have away : w.pos ≠ w.pos + (k+1) := by omega
      simp only [away, ite_false]

/-- Exact original lists, including every explicit blank, for all three
directions. The fixed-window premise is local to the action. -/
theorem move_exact (w : Window) (s : Fin 4) (d : Direction)
    (h : w.Invariant) (room : w.Room d) :
    (w.move s d).toTape = w.toTape.update s d := by
  change w.Fits ∧ w.Padded at h
  cases d with
  | stay =>
    simp only [toTape, Tape.update]
    rw [stay_left w s h.1 room, stay_right w s room]
    rfl
  | left =>
    simp only [toTape, Tape.update]
    rw [left_tail w s room, left_right w s h.2 room]
    rfl
  | right =>
    simp only [toTape, Tape.update]
    rw [right_left w s h.1 room, right_tail w s room]
    rfl

theorem move_invariant (w : Window) (s : Fin 4) (d : Direction)
    (h : w.Invariant) (room : w.Room d) :
    (w.move s d).Invariant := by
  have leftFits := h.1.1
  have rightFits := h.1.2
  have head : w.pos < w.cells.size := by
    cases d <;> simp [Room] at room ⊢
    all_goals omega
  constructor
  · unfold Fits
    rw [capacity_exact]
    cases d <;> simp [move, Room] at room ⊢ <;> omega
  · intro i padding
    rw [read_move _ _ _ _ head]
    have useOld : i < w.pos - w.leftLen ∨ w.pos + w.rightLen ≤ i := by
      cases d <;> simp [move, Room] at room padding <;> omega
    have away : w.pos ≠ i := by
      cases d <;> simp [move, Room] at room padding <;> omega
    rw [ite_eq_right away, h.2 _ useOld]

/-- A read outside an explicit right interval is the implicit blank. A zero
inside the explicit interval still contributes to the decoded tape lengths. -/
theorem explicit_blank_lengths (w : Window) :
    w.toTape.left.length = w.leftLen ∧ w.toTape.right.length = w.rightLen := by
  simp [toTape, left, right]

end Window

inductive WindowOutcome where
  | next (q : Word) (w : Window)
  | halt (b : Bool) (w : Window)
  | invalid (fault : Fault)
  | outsideWindow

/-- The ROM is the original typed table. State failure is checked before the
scanned symbol. Capacity is considered only for a live move. -/
def tick (p : Program 4008) (q : Word) (w : Window) : WindowOutcome :=
  if hq : q.val < 4008 then
    if hs : w.scan.val < 4 then
      match p.rom[q.val][w.scan.val] with
      | .halt b => .halt b w
      | .move s d next =>
        if w.Room d then
          .next ⟨next.val, Nat.lt_of_lt_of_le next.isLt p.fits⟩ (w.move s d)
        else .outsideWindow
    else .invalid .symbol
  else .invalid .state

def agreeing (c : Outcome) : WindowOutcome → Prop
  | .next q w => c = .next ⟨q,w.toTape⟩ ∧ w.Invariant
  | .halt b w => c = .halt b w.toTape
  | .invalid fault => c = .invalid fault
  | .outsideWindow => False

/-- The only extra outcome is fixed-window exhaustion on a successful
original move. All other outcomes agree on the entire tape. -/
theorem tick_exact (p : Program 4008) (q : Word) (w : Window) (h : w.Invariant) :
    let source := D5.S0.Computability.WordNetwork.tick p ⟨q,w.toTape⟩
    match tick p q w with
    | .outsideWindow =>
      ∃ (s : Fin 4) (d : Direction) (next : Fin 4008),
        source = .next ⟨⟨next.val, Nat.lt_of_lt_of_le next.isLt p.fits⟩,
          w.toTape.update s d⟩ ∧ ¬ w.Room d
    | result => agreeing source result := by
  have scanned := w.scan_exact
  unfold tick
  by_cases hq : q.val < 4008
  · rw [dite_eq_left hq]
    by_cases hs : w.scan.val < 4
    · rw [dite_eq_left hs]
      have source :
          D5.S0.Computability.WordNetwork.tick p ⟨q,w.toTape⟩ =
            match p.rom[q.val][w.scan.val] with
            | .halt b => .halt b w.toTape
            | .move s d next =>
              .next ⟨⟨next.val, Nat.lt_of_lt_of_le next.isLt p.fits⟩, w.toTape.update s d⟩ := by
        simp only [D5.S0.Computability.WordNetwork.tick, dite_eq_left hq, ← scanned, dite_eq_left hs]
        cases p.rom[q.val][w.scan.val] <;> rfl
      rw [source]
      cases selected : p.rom[q.val][w.scan.val] with
      | halt b => rfl
      | move s d next =>
        dsimp only
        by_cases room : w.Room d
        · rw [ite_eq_left room]
          exact ⟨by rw [Window.move_exact w s d h room], Window.move_invariant w s d h room⟩
        · rw [ite_eq_right room]
          exact ⟨s,d,next,rfl,room⟩
    · rw [dite_eq_right hs]
      simp [agreeing, D5.S0.Computability.WordNetwork.tick, hq, ← scanned, hs]
  · rw [dite_eq_right hq]
    simp [agreeing, D5.S0.Computability.WordNetwork.tick, hq]

#print axioms Window.move_exact
#print axioms Window.move_invariant
#print axioms tick_exact
end Roadmap45.RandomAccessTape
