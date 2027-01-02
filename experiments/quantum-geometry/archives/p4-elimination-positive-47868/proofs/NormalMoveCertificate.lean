import NormalSegments

set_option autoImplicit false

namespace Roadmap45.NormalPathWitness

open D5.S0.Computability.WordNetwork
open Roadmap45.RandomAccessTape (Window)
open Roadmap45.IndexedWindow.L2 (LiveTrace)

private theorem left_at (w : Window) (i : Nat) (low : w.pos - w.leftLen ≤ i) (hi : i < w.pos) :
    w.left[w.pos-(i+1)]?.getD 0 = w.read i := by
  have within : w.pos-(i+1) < w.leftLen := by omega
  have idx : w.pos-(i+1) < w.left.length := by simpa only [Window.left, List.length_ofFn] using within
  rw [List.getElem?_eq_getElem idx]
  simp only [Window.left, List.getElem_ofFn, Option.getD_some]
  congr 1
  omega

private theorem right_at (w : Window) (i : Nat) (lo : w.pos ≤ i) (hi : i < w.pos+w.rightLen) :
    w.right[i-w.pos]?.getD 0 = w.read i := by
  have within : i-w.pos < w.rightLen := by omega
  have idx : i-w.pos < w.right.length := by simpa only [Window.right, List.length_ofFn] using within
  rw [List.getElem?_eq_getElem idx]
  simp only [Window.right, List.getElem_ofFn, Option.getD_some]
  congr 1
  omega

/-- With the invariant, the explicit sides, head, and capacity determine
all cells. This permits compact certificates to omit the padded array. -/
theorem window_eq_of_full_tape {a b : Window} (ai : a.Invariant) (bi : b.Invariant)
    (head : a.pos = b.pos) (cap : a.cells.size = b.cells.size)
    (tape : a.toTape = b.toTape) : a = b := by
  have left : a.left = b.left := congrArg Tape.left tape
  have right : a.right = b.right := congrArg Tape.right tape
  have leftLen : a.leftLen = b.leftLen := by
    simpa only [Window.left, List.length_ofFn] using congrArg List.length left
  have rightLen : a.rightLen = b.rightLen := by
    simpa only [Window.right, List.length_ofFn] using congrArg List.length right
  have readEq (i : Nat) : a.read i = b.read i := by
    by_cases before : i < a.pos
    · by_cases low : a.pos-a.leftLen ≤ i
      · rw [← left_at a i low before, ← left_at b i (by omega) (by omega), left, head]
      · rw [ai.2 i (Or.inl (by omega)), bi.2 i (Or.inl (by omega))]
    · by_cases hi : i < a.pos+a.rightLen
      · rw [← right_at a i (by omega) hi, ← right_at b i (by omega) (by omega), right, head]
      · rw [ai.2 i (Or.inr (by omega)), bi.2 i (Or.inr (by omega))]
  have cells : a.cells = b.cells := by
    apply Array.ext cap
    intro i ha hb
    have one := readEq i
    simpa only [Window.read, Array.getElem?_eq_getElem ha, Array.getElem?_eq_getElem hb,
      Option.getD_some] using one
  cases a
  cases b
  simp_all

/-- A local certificate may prove the explicit tape update, while the
original indexed machine still supplies the ROM and Room checks. -/
theorem checked_move {n : Nat} (p : Program n) (q : Word) (a b : Window)
    (ai : a.Invariant) (bi : b.Invariant)
    (hq : q.val < n) (hs : a.scan.val < 4)
    (s : Fin 4) (d : Direction) (next : Fin n)
    (row : p.rom[q.val][a.scan.val] = .move s d next) (room : a.Room d)
    (head : (a.move s d).pos = b.pos)
    (capacity : a.cells.size = b.cells.size)
    (tape : a.toTape.update s d = b.toTape) :
    RandomAccessTape.IndexedProgram.tick p q a =
      .next ⟨next.val, next.isLt.trans_le p.fits⟩ b := by
  have move := window_eq_of_full_tape (Window.move_invariant a s d ai room) bi head
    ((Window.capacity_exact a s d).trans capacity)
    ((Window.move_exact a s d ai room).trans tape)
  simp only [RandomAccessTape.IndexedProgram.tick, dite_eq_left hq, dite_eq_left hs, row,
    ite_eq_left room, move]

#print axioms window_eq_of_full_tape
#print axioms checked_move
end Roadmap45.NormalPathWitness
