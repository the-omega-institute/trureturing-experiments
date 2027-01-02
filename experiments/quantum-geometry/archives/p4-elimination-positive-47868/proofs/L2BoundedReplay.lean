import L2ReplaySpine
import L2TraceFrames

set_option autoImplicit false
set_option exponentiation.threshold 4096

namespace Roadmap45.IndexedWindow.L2

open D5.S0.Computability.WordNetwork
open D5.S0.Rewriting.P4Radix.LoadCheck
open D5.S0.Rewriting.TypedSKExecutableAcceptance (normalizingTarget)
open Roadmap45.RandomAccessTape (Window)
open private Roadmap45.IndexedWindow.L2.advance from L2IndexedStep
open private Roadmap45.IndexedWindow.L2.initial_facts from L2Replay

abbrev cap : Nat := 2^4096
abbrev reserve : Nat := 133425

private theorem replay_at_cap (p : Program 3596) (n : Nat) (x : Nat → Nat)
    (within : n ≤ reserve) (small : ∀ i ≤ n, x i < 2^1024)
    (one : ∀ i < n, (step p).evaln (cap-n+(i+1)) (x i) = some (x (i+1))) :
    (replay p).evaln cap (Nat.pair (x 0) n) = some (x n) := by
  have seed := small 0 (Nat.zero_le _)
  have enough : reserve ≤ cap := by decide +kernel
  have entry (i : Nat) (hi : i ≤ n) : Nat.pair (x 0) i < cap-n+i := by
    have iSmall : i < 2^1024 := (hi.trans within).trans_lt (by decide +kernel)
    have packed : Nat.pair (x 0) i < 2^2048 := bound (p:=1024) seed iSmall
    have fits : 2^2048 ≤ cap-reserve := by decide +kernel
    exact packed.trans_le (fits.trans (by omega))
  have margin : cap-reserve ≤ cap-n := Nat.sub_le_sub_left within cap
  have body (i : Nat) (hi : i < n) : Nat.pair (x 0) (Nat.pair i (x i)) < cap-n+(i+1) := by
    have fitted : Nat.pair (x 0) (Nat.pair i (x i)) < cap-reserve :=
      body_bound _ _ _ seed (small i hi.le) (hi.le.trans within)
    exact fitted.trans_le (margin.trans (by omega))
  have result := replay_spine (Roadmap45.IndexedWindow.L2.advance p) (cap-n) x n entry body one
  rw [Nat.sub_add_cancel (within.trans enough)] at result
  exact result

/-- Each live prefix supplies a four-symbol frame below 2^1024. The last
application of the step consumes the actual halt instruction, preserving
both entire tape lists in tag 5 (true) or tag 4 (false). -/
theorem replayFirstHaltEvaln {p : Program 3596} {n : Nat}
    {q last : Word} {w final : Window}
    (trace : LiveTrace p n q w last final)
    (inv : w.Invariant) (size : w.cells.size = 256) (alphabet : Alphabet w)
    (within : n+1 ≤ reserve) (b : Bool)
    (halt : RandomAccessTape.IndexedProgram.tick p last final = .halt b final) :
    (replay p).evaln cap (Nat.pair (frame 0 q.val w) (n+1)) =
      some (frame (if b then 5 else 4) 0 final) := by
  obtain ⟨qs, ws, startQ, startW, endQ, endW, valid, moves⟩ :=
    trace_positions trace inv size alphabet
  let finish := frame (if b then 5 else 4) 0 final
  let x (i : Nat) := if i ≤ n then frame 0 (qs i).val (ws i) else finish
  have beginEq : x 0 = frame 0 q.val w := by
    simp only [x, Nat.zero_le, ite_true, startQ, startW]
  have endEq : x (n+1) = finish := by simp only [x, Nat.not_succ_le_self, ite_false]
  have small (i : Nat) (_hi : i ≤ n+1) : x i < 2^1024 := by
    by_cases live : i ≤ n
    · rw [show x i = frame 0 (qs i).val (ws i) by simp only [x, live, ite_true]]
      obtain ⟨invariant, width, alpha⟩ := valid i live
      exact frame_bound _ invariant width alpha _ _ (by decide) (qs i).isLt
    · rw [show x i = finish by simp only [x, live, ite_false]]
      obtain ⟨invariant, width, alpha⟩ := valid n le_rfl
      rw [endW] at invariant width alpha
      exact frame_bound final invariant width alpha _ _ (by cases b <;> decide) (by decide)
  have transfer (i : Nat) (hi : i < n+1) :
      (step p).evaln (cap-(n+1)+(i+1)) (x i) = some (x (i+1)) := by
    have le := Nat.le_of_lt_succ hi
    obtain ⟨invariant, width, alpha⟩ := valid i le
    have budget : cap-reserve < cap-(n+1)+(i+1) := by omega
    have step := stepHit budget p (qs i) (ws i) invariant alpha width
    by_cases live : i < n
    · rw [moves i live, encode] at step
      simpa only [x, ite_eq_left le, ite_eq_left (Nat.succ_le_of_lt live)] using step
    · have eq : i = n := by omega
      subst i
      rw [endQ,endW,halt,encode] at step
      simpa only [x, ite_eq_left (Nat.le_refl n), endQ,endW,endEq,finish] using step
  have exactReplay := replay_at_cap p (n+1) x within small transfer
  rw [beginEq,endEq] at exactReplay
  exact exactReplay

/-- Fixed 50-bit L2 fixture, at its retained first-halt checkpoint. The
premises are the complete live trace and the terminal table lookup. -/
theorem fixture103493 {last : Word} {final : Window}
    (trace : LiveTrace normalizingTarget.program 103492
      (normalizingTarget.initial fixture).state (initialWindow fixture) last final)
    (halt : RandomAccessTape.IndexedProgram.tick normalizingTarget.program last final =
      .halt true final) :
    let resident := frame 0 (normalizingTarget.initial fixture).state.val (initialWindow fixture)
    (replay normalizingTarget.program).evaln cap (Nat.pair resident 103493) =
      some (frame 5 0 final) := by
  obtain ⟨inv, size, _⟩ := Roadmap45.IndexedWindow.L2.initial_facts fixture (fixture_identity.1.trans_le (by decide))
  exact replayFirstHaltEvaln trace inv size (initial_alphabet fixture) (by decide) true halt

#print axioms replayFirstHaltEvaln
#print axioms fixture103493
end Roadmap45.IndexedWindow.L2
