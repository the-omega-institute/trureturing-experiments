import TrajectoryWire

set_option autoImplicit false
set_option exponentiation.threshold 4096

namespace Roadmap45.NormalPathWitness

open D5.S0.Computability.WordNetwork
open Roadmap45.RandomAccessTape (Window)
open Roadmap45.IndexedWindow.L2 (LiveTrace)

/-- Concatenate any two certified blocks at the exact shared state and window. -/
theorem live_append {p : Program 3596} {n m : Nat} {q r s : Word} {w v z : Window}
    (first : LiveTrace p n q w r v) (second : LiveTrace p m r v s z) :
    LiveTrace p (n+m) q w s z := by
  induction first with
  | zero q w => simpa only [Nat.zero_add] using second
  | @more n q q' r w w' v step tail ih =>
    rw [Nat.succ_add]
    exact .more step (ih second)

/-- The block's local checks refer to the original tick, with no assumption
about a later halt or about configurations outside its half-open interval. -/
theorem live_of_adjacent (p : Program 3596) (q : Nat → Word) (w : Nat → Window)
    (start size : Nat)
    (valid : ∀ j < size,
      RandomAccessTape.IndexedProgram.tick p (q (start+j)) (w (start+j)) =
        .next (q (start+j+1)) (w (start+j+1))) :
    LiveTrace p size (q start) (w start) (q (start+size)) (w (start+size)) := by
  induction size generalizing start with
  | zero => exact .zero _ _
  | succ n ih =>
    have first := valid 0 (Nat.zero_lt_succ n)
    simp only [Nat.add_zero] at first
    have rest := ih (start+1) (fun j hj => by
      simpa only [Nat.add_right_comm start 1 j, Nat.add_assoc] using
        valid (j+1) (Nat.succ_lt_succ hj))
    rw [show start + (n+1) = start+1+n by omega]
    exact .more first rest

/-- A concrete split for the retained L2 trace. The anchors are part of the
statement, so a block with a changed endpoint cannot be silently joined. -/
theorem live_of_checkpoints (p : Program 3596) (q : Nat → Word) (w : Nat → Window)
    (blocks : ∀ j < 404,
      LiveTrace p 256 (q (256*j)) (w (256*j)) (q (256*(j+1))) (w (256*(j+1))))
    (tail : LiveTrace p 68 (q 103424) (w 103424) (q 103492) (w 103492)) :
    LiveTrace p 103492 (q 0) (w 0) (q 103492) (w 103492) := by
  have joinedPrefix : ∀ n ≤ 404, LiveTrace p (256*n) (q 0) (w 0) (q (256*n)) (w (256*n)) := by
    intro n limit
    induction n with
    | zero => exact .zero _ _
    | succ n ih =>
      rw [Nat.mul_succ]
      have joined := live_append (ih (by omega)) (blocks n (by omega))
      simpa only [Nat.mul_succ] using joined
  exact live_append (joinedPrefix 404 le_rfl) tail

#print axioms live_append
#print axioms live_of_adjacent
#print axioms live_of_checkpoints
end Roadmap45.NormalPathWitness
