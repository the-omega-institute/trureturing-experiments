import K2Bounded
import RequestReport
import Batteries.Tactic.OpenPrivate

set_option autoImplicit false
set_option exponentiation.threshold 4096

namespace Roadmap45.IndexedWindow.Bounded

open Nat.Partrec (Code)
open D5.S0.Rewriting
open D5.S0.Computability.WordNetwork
open D5.S0.Rewriting.TypedSKExecutableAcceptance (checkingTarget)
open D5.S0.Rewriting.P4Radix.Checker.Wide (evaln_comp_frame)
open D5.S0.Rewriting.P4Radix.LoadCheck (Hit B both)
open Roadmap45.RandomAccessTape (Window)
open Roadmap45.LoadedCap (bits packed cap subject lastBudget)
open P4PreparedEliminationRoot (raw)
open private Scalar.code from D5.S0.Rewriting.TypedSKRunCode
open private constant constant_value from SharedROM

theorem raw_to_checker (n : Nat) (within : n ≤ lastBudget)
    (produced : P4RawFastFrame.produce.evaln cap raw = some subject) :
    (runPrefix n).evaln cap raw = fromOriginal.evaln cap (packed n) := by
  have fit : B 1024 raw := by unfold B; decide +kernel
  have margin : enough cap := by unfold enough cap; decide +kernel
  have count : n < 2^24 := within.trans_lt (by decide)
  have clock := fixed margin fit count
  rw [Hit, constant_value] at clock
  have input : (Code.pair P4RawFastFrame.produce (Scalar.code (constant n))).evaln cap raw =
      some (packed n) := by
    have allowed : raw ≤ cap-1 := by unfold cap; decide +kernel
    rw [show cap = (cap-1)+1 from by unfold cap; omega, Code.evaln.eq_6]
    simp only [Nat.sub_add_cancel (by unfold cap; omega : 1 ≤ cap), allowed, ite_true,
      Option.bind_eq_bind, produced, clock, Option.bind_some, Option.map_eq_map, Option.map_some]
    rfl
  rw [runPrefix, evaln_comp_frame, input]
  rfl

theorem raw_first_halt (n : Nat) (q : Nat → Word) (w : Nat → Window) (b : Bool)
    (within : n+1 ≤ lastBudget)
    (startQ : q 0 = (checkingTarget.initial bits).state)
    (startW : w 0 = initialWindow bits)
    (path : ∀ i < n, RandomAccessTape.tick checkingTarget.program (q i) (w i) =
      .next (q (i+1)) (w (i+1)))
    (halt : RandomAccessTape.tick checkingTarget.program (q n) (w n) = .halt b (w n))
    (produced : P4RawFastFrame.produce.evaln cap raw = some subject) :
    (∀ k ≤ n, run checkingTarget.program k (checkingTarget.initial bits) = none) ∧
    run checkingTarget.program (n+1) (checkingTarget.initial bits) =
      some (.inr (b,(w n).toTape)) ∧
    (runPrefix (n+1)).evaln cap raw = some (frame (if b then 5 else 4) 0 (w n)) := by
  obtain ⟨early,exactRun,_,value⟩ := k2_numeric_halt n q w b within startQ startW path halt
  exact ⟨early,exactRun,(raw_to_checker _ within produced).trans value⟩

#print axioms raw_first_halt
end Roadmap45.IndexedWindow.Bounded
