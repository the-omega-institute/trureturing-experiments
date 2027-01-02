import WindowLoad

set_option autoImplicit false

namespace Roadmap45.RandomAccessTape.IndexedProgram

open D5.S0.Computability.WordNetwork

/-- The ROM is the original typed table. State failure is checked before the
scanned symbol. Capacity is considered only for a live move. -/
def tick {states : Nat} (p : Program states) (q : Word) (w : Window) : WindowOutcome :=
  if hq : q.val < states then
    if hs : w.scan.val < 4 then
      match p.rom[q.val][w.scan.val] with
      | .halt b => .halt b w
      | .move s d next =>
        if w.Room d then
          .next ⟨next.val, Nat.lt_of_lt_of_le next.isLt p.fits⟩ (w.move s d)
        else .outsideWindow
    else .invalid .symbol
  else .invalid .state

/-- The only extra outcome is fixed-window exhaustion on a successful
original move. All other outcomes agree on the entire tape. -/
theorem tick_exact {states : Nat} (p : Program states) (q : Word) (w : Window) (h : w.Invariant) :
    let source := D5.S0.Computability.WordNetwork.tick p ⟨q,w.toTape⟩
    match tick p q w with
    | .outsideWindow =>
      ∃ (s : Fin 4) (d : Direction) (next : Fin states),
        source = .next ⟨⟨next.val, Nat.lt_of_lt_of_le next.isLt p.fits⟩,
          w.toTape.update s d⟩ ∧ ¬ w.Room d
    | result => agreeing source result := by
  have scanned := w.scan_exact
  unfold tick
  by_cases hq : q.val < states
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

/-- The specialization returns the same full outcome as the existing 4008-state entry. -/
theorem at_4008 (p : Program 4008) (q : Word) (w : Window) :
    tick p q w = Roadmap45.RandomAccessTape.tick p q w := by
  by_cases hq : q.val < 4008
  · by_cases hs : w.scan.val < 4
    · simp only [tick, Roadmap45.RandomAccessTape.tick, dite_eq_left hq, dite_eq_left hs]
      cases p.rom[q.val][w.scan.val] <;> rfl
    · simp [tick, Roadmap45.RandomAccessTape.tick, hq, hs]
  · simp [tick, Roadmap45.RandomAccessTape.tick, hq]

#print axioms tick_exact
#print axioms at_4008

end Roadmap45.RandomAccessTape.IndexedProgram
