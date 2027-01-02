import BoundedStep
import Batteries.Tactic.OpenPrivate
import SelectorHit
import ReplayCapInduction

set_option autoImplicit false
set_option exponentiation.threshold 4096

namespace Roadmap45.IndexedWindow.Bounded

open D5.S0.Computability.WordNetwork
open D5.S0.Rewriting.TypedSKExecutableAcceptance (checkingTarget)
open Roadmap45.RandomAccessTape (Window IndexedAdvances)
open Roadmap45.LoadedCap (bits packed cap lastBudget resident)
open Roadmap45.ReplayCapInduction (k2_first_halt)
open private follows_states from ReplayCapInduction

theorem actual_selector : SelectorReady checkingTarget.program := by
  intro k hk q s hq hs
  exact selectorHit (by unfold enough; omega) checkingTarget.program ⟨q.val,hq⟩ ⟨s.val,hs⟩

private theorem activeState {q : Word} {w : Window} {b : Bool}
    (halt : RandomAccessTape.tick checkingTarget.program q w = .halt b w) :
    q.val < 4008 := by
  by_contra fail
  simp [RandomAccessTape.tick, fail] at halt

theorem actual_prefix {n : Nat} {q : Word} {w : Window}
    (trace : IndexedAdvances checkingTarget.program n (checkingTarget.initial bits).state
      (initialWindow bits) q w) (hq : q.val < 4008) (within : n ≤ 133425)
    (k : Nat) (lower : 2^4096 - 133425 < k) :
    Nat.pair resident (Nat.pair n (frame 0 q.val w)) < 2^4096 - 133425 ∧
    (step checkingTarget.program).evaln k (frame 0 q.val w) =
      some (encode (RandomAccessTape.tick checkingTarget.program q w)) := by
  have length : bits.length ≤ 64 := by decide +kernel
  obtain ⟨inv,size⟩ := initial_valid _ length
  obtain ⟨_,inv',size'⟩ := advance_exact trace inv size
  have first := prefix_bound length (IndexedAdvances.zero (p:=checkingTarget.program)
    (checkingTarget.initial bits).state (initialWindow bits))
  exact ⟨body_bound _ _ _ first (prefix_bound length trace) within,
    stepHit lower actual_selector q w hq inv' size' (alphabet_trace trace (alphabet_start bits))⟩

theorem k2_numeric_halt (n : Nat) (q : Nat → Word) (w : Nat → Window) (b : Bool)
    (within : n+1 ≤ lastBudget)
    (startQ : q 0 = (checkingTarget.initial bits).state)
    (startW : w 0 = initialWindow bits)
    (path : ∀ i < n, RandomAccessTape.tick checkingTarget.program (q i) (w i) =
      .next (q (i+1)) (w (i+1)))
    (halt : RandomAccessTape.tick checkingTarget.program (q n) (w n) = .halt b (w n)) :
    (∀ k ≤ n, run checkingTarget.program k (checkingTarget.initial bits) = none) ∧
    run checkingTarget.program (n+1) (checkingTarget.initial bits) =
      some (.inr (b,(w n).toTape)) ∧
    (replay checkingTarget.program).evaln cap (Nat.pair resident (n+1)) =
      some (frame (if b then 5 else 4) 0 (w n)) ∧
    fromOriginal.evaln cap (packed (n+1)) = some (frame (if b then 5 else 4) 0 (w n)) := by
  unfold lastBudget at within
  have stepsBefore (i : Nat) (hi : i ≤ n) :
      IndexedAdvances checkingTarget.program i (checkingTarget.initial bits).state
        (initialWindow bits) (q i) (w i) := by
    rw [← startQ, ← startW]
    exact follows_states _ i q w (fun j hj => path j (hj.trans_le hi))
  have legal (i : Nat) (hi : i ≤ n) : (q i).val < 4008 := by
    by_cases eq : i = n
    · subst i
      exact activeState halt
    · obtain ⟨hq,_⟩ := RandomAccessTape.next_ready (path i (by omega))
      exact hq
  have hit (i : Nat) (hi : i ≤ n) :=
    actual_prefix (stepsBefore i hi) (legal i hi) (by omega) (cap-(n+1)+(i+1)) (by unfold cap; omega)
  refine k2_first_halt n q w b within startQ startW path halt ?_ ?_ ?_
  · intro i hi
    have valid := (hit i hi).1
    unfold cap
    omega
  · intro i hi
    have valid := (hit i hi.le).2
    rw [path i hi, encode] at valid
    exact valid
  · have valid := (actual_prefix (stepsBefore n le_rfl) (legal n le_rfl) (by omega)
      cap (by unfold cap; omega)).2
    rw [halt, encode] at valid
    exact valid

#print axioms k2_numeric_halt
end Roadmap45.IndexedWindow.Bounded
