import L2SelectorHit
import L2IndexedStep
import SplitPayloadHit

set_option autoImplicit false
set_option exponentiation.threshold 4096

namespace Roadmap45.IndexedWindow.L2

open D5.S0.Computability.WordNetwork
open D5.S0.Rewriting.P4Radix.LoadCheck
open D5.S0.Rewriting.TypedSKExecutableAcceptance (normalizingTarget)
open Roadmap45.RandomAccessTape (Window)
open Roadmap45.IndexedWindow.Bounded (enough big scanHit routeHit splitExecuteHit)
open private Roadmap45.IndexedWindow.L2.command Roadmap45.IndexedWindow.L2.front
  Roadmap45.IndexedWindow.L2.front_exact Roadmap45.IndexedWindow.L2.advance from L2IndexedStep
open private info from BoundedStep
open private route from WideMove03
open private Scalar Scalar.code Scalar.value Scalar.correct fst snd comp pair arg
  from D5.S0.Rewriting.TypedSKRunCode
attribute [local irreducible] scan splitExecute selector

private theorem pairValue (a b : Scalar) (x : Nat) :
    Scalar.value (pair a b) x = Nat.pair (Scalar.value a x) (Scalar.value b x) := rfl

private theorem frontHit {k : Nat} (budget : 2^2049 < k) (p : Program 3596)
    (q : Word) (w : Window) (inv : w.Invariant) (size : w.cells.size = 256)
    (alphabet : Alphabet w) :
    Hit k (Roadmap45.IndexedWindow.L2.front p) (frame 0 q.val w) := by
  let x := frame 0 q.val w
  have hx : B 1024 x := frame_bound w inv size alphabet _ _ (by decide) q.isLt
  have full := big budget.le hx
  have head := info full
  have key : Hit k (pair state scan) x := both head.2.2.1 (scanHit budget q w inv size alphabet)
  have input : Scalar.value (pair state scan) x = Nat.pair q.val w.scan.val := by
    rw [pairValue]
    rw [show x = frame 0 q.val w from rfl, scan_exact q.val w inv size]
    simp only [state, comp, fst, snd, frame, Nat.unpair_pair]
  have cmd : Hit k (Roadmap45.IndexedWindow.L2.command p) x := by
    apply chain key
    rw [input]
    exact selectorHit budget.le p q w.scan
  exact both (both cmd head.1) (s full)

private theorem rowOpcode (p : Program 3596) (q sym : Word) :
    (row p q sym).unpair.2 < 16 := by
  unfold row
  by_cases hq : q.val < 3596
  · rw [dite_eq_left hq]
    by_cases hs : sym.val < 4
    · rw [dite_eq_left hs, Nat.unpair_pair]
      simp only [Program.wordTable, Vector.getElem_map]
      cases p.rom[q.val][sym.val] with
      | halt b => cases b <;> simp [Instruction.toWords]
      | move digit dir _ =>
        have bound := digit.isLt
        cases dir <;> simp only [Instruction.toWords, Fin.val_castLE] <;> omega
    · rw [dite_eq_right hs, Nat.unpair_pair]
      decide
  · rw [dite_eq_right hq, Nat.unpair_pair]
    decide

/-- The actual split-header/payload Code, at the unchanged replay margin. -/
theorem stepHit {k : Nat} (budget : 2^4096-133425 < k) (p : Program 3596)
    (q : Word) (w : Window) (inv : w.Invariant) (alphabet : Alphabet w)
    (size : w.cells.size = 256) :
    (step p).evaln k (frame 0 q.val w) =
      some (encode (RandomAccessTape.IndexedProgram.tick p q w)) := by
  let x := frame 0 q.val w
  have hx : B 1024 x := frame_bound w inv size alphabet _ _ (by decide) q.isLt
  have margin : 2^2049+5 ≤ 2^4096-133425 := by decide +kernel
  have kBody : 2^2049+5 ≤ k-1 := margin.trans (by omega)
  have kOuter : 2^2049 < k := by omega
  have tagHit : Hit (k-1) tag x := (info (big (by unfold enough; omega) hx)).2.1
  have active : Scalar.value tag x = 0 := by simp only [x, tag, comp, fst, frame, Nat.unpair_pair]
  have readyFront := frontHit (k:=k-1) (by omega) p q w inv size alphabet
  have commandBound : B 24 (row p q w.scan) := by
    rw [← selector_exact]
    exact selectorValueBound p q w.scan
  have knownOp := rowOpcode p q w.scan
  have execute : Hit (k-1) (comp splitExecute (Roadmap45.IndexedWindow.L2.front p)) x := by
    apply chain readyFront
    rw [Roadmap45.IndexedWindow.L2.front_exact p q w inv size]
    let cmd := row p q w.scan
    have composed := splitExecuteHit kBody cmd.unpair.1 cmd.unpair.2
      (by rwa [Nat.pair_unpair]) w inv size alphabet knownOp
    simpa only [Nat.pair_unpair] using composed
  have routed : Hit k (route tag (comp splitExecute (Roadmap45.IndexedWindow.L2.front p)) arg) x :=
    routeHit kOuter hx tagHit (by rw [active]; unfold B; decide)
      (fun _ => execute) (fun bad => (bad active).elim)
  have hit : Hit k (Roadmap45.IndexedWindow.L2.advance p) x := routed
  have exactValue := step_exact p q w inv size
  rw [step, Scalar.correct, Part.some_inj] at exactValue
  rw [Hit, exactValue] at hit
  exact hit

theorem normalStepEvaln {k : Nat} (budget : 2^4096-133425 < k)
    (q : Word) (w : Window) (inv : w.Invariant) (alphabet : Alphabet w)
    (size : w.cells.size = 256) :
    normalStep.evaln k (frame 0 q.val w) =
      some (encode (RandomAccessTape.IndexedProgram.tick normalizingTarget.program q w)) :=
  stepHit budget normalizingTarget.program q w inv alphabet size

#print axioms stepHit
#print axioms normalStepEvaln
end Roadmap45.IndexedWindow.L2
