import WindowLoad
import D5.S0.Computability.WordNetwork.Simulation

set_option autoImplicit false

namespace Roadmap45.RandomAccessTape

open D5.S0.Computability.WordNetwork

/-- One witnessed live move has an unchanged original ROM entry and enough
room for that particular direction. -/
def Ready (p : Program 4008) (q : Word) (w : Window) : Prop :=
  ∃ (hq : q.val < 4008) (hs : w.scan.val < 4)
    (s : Fin 4) (d : Direction) (next : Fin 4008),
    p.rom[q.val][w.scan.val] = .move s d next ∧ w.Room d

theorem next_ready {p : Program 4008} {q q' : Word} {w w' : Window}
    (step : tick p q w = .next q' w') : Ready p q w := by
  by_cases hq : q.val < 4008
  · by_cases hs : w.scan.val < 4
    · simp only [tick, dite_eq_left hq, dite_eq_left hs] at step
      cases hentry : p.rom[q.val][w.scan.val] with
      | halt b => rw [hentry] at step; cases step
      | move s d next =>
        by_cases room : w.Room d
        · exact ⟨hq, hs, s, d, next, hentry, room⟩
        · rw [hentry] at step
          dsimp only at step
          rw [ite_eq_right room] at step
          cases step
    · simp [tick, hq, hs] at step
  · simp [tick, hq] at step

/-- Count live transitions only. The terminal lookup does not change the
state or tape and uses a separate unit of the original fuel. -/
inductive IndexedAdvances (p : Program 4008) :
    Nat → Word → Window → Word → Window → Prop
  | zero (q : Word) (w : Window) : IndexedAdvances p 0 q w q w
  | more {n : Nat} {q q' last : Word} {w w' final : Window} :
      tick p q w = .next q' w' →
      IndexedAdvances p n q' w' last final →
      IndexedAdvances p (n+1) q w last final

theorem IndexedAdvances.exact {p : Program 4008}
    {n : Nat} {q last : Word} {w final : Window}
    (steps : IndexedAdvances p n q w last final) (inv : w.Invariant) :
    Advances p n ⟨q,w.toTape⟩ ⟨last,final.toTape⟩ ∧ final.Invariant := by
  induction steps with
  | zero q w => exact ⟨.zero _, inv⟩
  | @more n q q' last w w' final one remaining ih =>
    have h := tick_exact p q w inv
    simp only [one, agreeing] at h
    obtain ⟨source, preserved⟩ := h
    obtain ⟨rest, finalInv⟩ := ih preserved
    exact ⟨.more source rest, finalInv⟩

theorem IndexedAdvances.split_at {p : Program 4008}
    {n k : Nat} {q last : Word} {w final : Window}
    (steps : IndexedAdvances p n q w last final) (hk : k ≤ n) :
    ∃ mid : Word, ∃ middle : Window,
      IndexedAdvances p k q w mid middle ∧
      IndexedAdvances p (n-k) mid middle last final := by
  induction steps generalizing k with
  | zero q w =>
    have kZero : k = 0 := by omega
    subst k
    exact ⟨q, w, .zero _ _, .zero _ _⟩
  | @more n q q' last w w' final first rest ih =>
    cases k with
    | zero => exact ⟨q, w, .zero _ _, .more first rest⟩
    | succ k =>
      obtain ⟨mid, middle, left, right⟩ := ih (Nat.le_of_succ_le_succ hk)
      exact ⟨mid, middle, .more first left, by simpa only [Nat.add_sub_add_right] using right⟩

/-- At every strictly preterminal prefix the same source configuration has
the complete tape, the invariant holds, and the selected move has room. -/
theorem IndexedAdvances.before {p : Program 4008}
    {n k : Nat} {q last : Word} {w final : Window}
    (steps : IndexedAdvances p n q w last final) (inv : w.Invariant) (hk : k < n) :
    ∃ mid : Word, ∃ middle : Window,
      IndexedAdvances p k q w mid middle ∧
      Advances p k ⟨q,w.toTape⟩ ⟨mid,middle.toTape⟩ ∧
      middle.Invariant ∧ Ready p mid middle := by
  obtain ⟨mid, middle, initialSteps, suffix⟩ := steps.split_at (Nat.le_of_lt hk)
  obtain ⟨source, prefixInv⟩ := initialSteps.exact inv
  have hremaining : n-k = (n-k-1)+1 := by omega
  rw [hremaining] at suffix
  cases suffix with
  | more first _ =>
    exact ⟨mid, middle, initialSteps, source, prefixInv, next_ready first⟩

private theorem source_budgets {p : Program 4008}
    {n : Nat} {c last : Config} {b : Bool} {t : Tape}
    (steps : Advances p n c last)
    (ended : D5.S0.Computability.WordNetwork.tick p last = .halt b t) :
    (∀ k ≤ n, run p k c = none) ∧
      (∀ extra : Nat, run p (n+1+extra) c = some (.inr (b,t))) := by
  induction steps with
  | zero c =>
    constructor
    · intro k hk
      have kZero : k = 0 := by omega
      subst k
      rfl
    · intro extra
      rw [show 0+1+extra = extra+1 by omega, run, ended]
  | @more n c next last step rest ih =>
    obtain ⟨small, enough⟩ := ih ended
    constructor
    · intro k hk
      cases k with
      | zero => rfl
      | succ k =>
        rw [run, step]
        exact small k (Nat.le_of_succ_le_succ hk)
    · intro extra
      rw [show n+1+1+extra = (n+1+extra)+1 by omega, run, step]
      exact enough extra

theorem IndexedAdvances.first_halt {p : Program 4008}
    {n : Nat} {q last : Word} {w final : Window} {b : Bool}
    (steps : IndexedAdvances p n q w last final) (inv : w.Invariant)
    (ended : tick p last final = .halt b final) :
    (∀ k ≤ n, run p k ⟨q,w.toTape⟩ = none) ∧
    (∀ extra : Nat, run p (n+1+extra) ⟨q,w.toTape⟩ = some (.inr (b,final.toTape))) := by
  obtain ⟨original, finalInv⟩ := steps.exact inv
  have h := tick_exact p last final finalInv
  simp only [ended, agreeing] at h
  exact source_budgets original h

#print axioms next_ready
#print axioms IndexedAdvances.exact
#print axioms IndexedAdvances.before
#print axioms IndexedAdvances.first_halt

end Roadmap45.RandomAccessTape
