import K2Edges
import IndexedWindow
import Batteries.Tactic.OpenPrivate

set_option autoImplicit false
set_option exponentiation.threshold 4096

namespace Roadmap45.IndexedWindow.K2Witness
open D5.S0.Computability.WordNetwork
open D5.S0.Rewriting
open TypedSKExecutableAcceptance (checkingTarget)
open P4PreparedEliminationRoot (A Γ root)
open TypedSKCodec (encodeResult encodeInput)
open RandomAccessTape (Window IndexedAdvances)
open LoadedCap (bits)
open private read_place from WindowLoad

private theorem stepAt (p : Program 4008) (w : Window) (r : Word) (a : Fin 4)
    (s : Fin 4) (d : Direction) (q : Fin 4008) (bound : r.val < 4008)
    (scan : w.scan.val = a.val) (room : w.Room d)
    (h : p.rom[r.val][a.val] = .move s d q) :
    RandomAccessTape.tick p r w = .next ⟨q.val, Nat.lt_of_lt_of_le q.isLt p.fits⟩ (w.move s d) := by
  rw [RandomAccessTape.tick, dite_eq_left bound, dite_eq_left (by rw [scan]; exact a.isLt)]
  simp only [scan,h,ite_eq_left room]

theorem first : RandomAccessTape.tick checkingTarget.program (checkingTarget.initial bits).state
    (initialWindow bits) = .next 1 afterFirst := by
  have s : (initialWindow bits).scan.val = (2 : Fin 4).val := by
    rw [Window.scan_exact]
    have eq : (initialWindow bits).toTape = (checkingTarget.initial bits).tape :=
      Window.place_exact _ _ _ (by change 0 ≤ 128; decide) (by rw [seed.2.2.1]; decide +kernel)
    rw [eq, seed.2.2.1]
    rfl
  rw [seed.2.1]
  exact stepAt checkingTarget.program (initialWindow bits) 0 2 2 .left 1 (by decide) s
    (by rw [Window.Room,seed.2.2.2.1,seed.2.2.2.2.1]; decide) (rowFirst)

theorem lastMove : RandomAccessTape.tick checkingTarget.program 2815 beforeLast = .next lastQ finish := by
  have s : beforeLast.scan.val = (3 : Fin 4).val := by
    rw [Window.scan_exact]
    unfold beforeLast
    rw [Window.place_exact _ _ _ (by decide +kernel) (by decide +kernel)]
    rfl
  have h := stepAt checkingTarget.program beforeLast 2815 3 3 .right 2833
    (by decide) s (by simp [Window.Room,beforeLast,Window.place])
    (rowLast)
  have cells : (beforeLast.move 3 .right).cells = finish.cells := by
    apply Array.ext
    · rw [Window.capacity_exact]
      simp [beforeLast,finish,Window.place]
    · intro i hi hj
      have bound : i < 256 := by simpa [finish, Window.place] using hj
      have sameRead : (beforeLast.move 3 .right).read i = finish.read i := by
        rw [Window.read_move _ _ _ _ (by simp [beforeLast,Window.place])]
        unfold beforeLast finish
        rw [read_place _ _ _ _ bound, read_place _ _ _ _ bound]
        change (if 127 = i then Window.symbol 3 else
            if i < 127 then ([0] : List Word)[127-(i+1)]?.getD 0
            else (3 :: endTape.right)[i-127]?.getD 0) =
          if i < 128 then ([3,0] : List Word)[128-(i+1)]?.getD 0
          else endTape.right[i-128]?.getD 0
        by_cases e : i = 127
        · subst i; rfl
        rw [ite_eq_right (by omega)]
        by_cases lo : i < 127
        · rw [ite_eq_left lo, ite_eq_left (by omega), show 128-(i+1) = 127-(i+1)+1 by omega]
          rfl
        · rw [ite_eq_right lo, ite_eq_right (by omega), show i-127 = i-128+1 by omega]
          rw [List.getElem?_cons_succ]
      simp only [Window.read, getElem?_pos, hi, hj, Option.getD_some] at sameRead
      exact sameRead
  have same : beforeLast.move 3 .right = finish := by
    have ext (a b : Window) (c : a.cells = b.cells) (p : a.pos = b.pos)
        (l : a.leftLen = b.leftLen) (r : a.rightLen = b.rightLen) : a = b := by
      cases a; cases b; simp_all only
    exact ext _ _ cells rfl rfl rfl
  rw [same] at h
  exact h

/-- A compressed certificate only needs the open interval between the two fixed moves. -/
theorem reduce (middle : IndexedAdvances checkingTarget.program 133422 1 afterFirst 2815 beforeLast) :
    FixedTrace := by
  have extend {p : Program 4008} {n : Nat} {q r s : Word} {w x y : Window}
      (path : IndexedAdvances p n q w r x) (step : RandomAccessTape.tick p r x = .next s y) :
      IndexedAdvances p (n+1) q w s y := by
    induction path with
    | zero => exact .more step (.zero _ _)
    | more one _ ih => exact .more one (ih step)
  exact .more first (extend middle lastMove)

theorem fromMiddle (middle : IndexedAdvances checkingTarget.program 133422 1 afterFirst 2815 beforeLast) :
    (∃ q w, CheckerPath q w ∧ q 133424 = lastQ ∧ w 133424 = finish) ∧
    checkOnly.evaln GuardBounds.cap GuardBounds.subject = some GuardBounds.checkReceipt ∧
    (∀ k ≤ 133424, run checkingTarget.program k (checkingTarget.initial bits) = none) ∧
    (∀ extra : Nat, run checkingTarget.program (133425+extra) (checkingTarget.initial bits) =
        some (.inr (true,endTape))) := by
  have path := reduce middle
  exact ⟨checkerPath path, checkedOnly path, physical path⟩

#print axioms fromMiddle
#print axioms first
#print axioms lastMove
#print axioms reduce
end Roadmap45.IndexedWindow.K2Witness
