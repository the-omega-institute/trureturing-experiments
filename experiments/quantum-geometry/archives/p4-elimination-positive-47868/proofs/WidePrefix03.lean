import WideChain02
set_option autoImplicit false

namespace D5.S0.Rewriting.P4Radix.Checker.Wide
open D5.S0.Computability.WordNetwork
open TypedSKExecutableAcceptance (checkingTarget)
open TypedSKValueCodec (packInput)
open TypedSKCodec (Bits)
open Nat.Partrec (Code)
open private Scalar.code Scalar.value Scalar.correct arg comp fst comp_eval pair_eval left_eval right_eval
  from D5.S0.Rewriting.TypedSKRunCode
open private live route route_value from WideMove03
open private loopCode from WideChain02
open private tag from Six03

private theorem step_frozen (net : Program 4008) (d x : Nat)
    (h : x.unpair.1.unpair.1.unpair.1 ≠ 0) : (step net d).eval x = Part.some x := by
  rw [step, Scalar.correct]
  change Part.some (Scalar.value (route tag (live net d) arg) x) = Part.some x
  rw [route_value]
  exact congrArg Part.some (ite_eq_right h)

private theorem loop_frozen (net : Program 4008) (d x n : Nat)
    (h : x.unpair.1.unpair.1.unpair.1 ≠ 0) :
    (loopCode (step net d) n).eval x = Part.some x := by
  induction n with
  | zero => exact Code.eval_id x
  | succ n ih =>
      rw [loopCode, comp_eval, ih, Part.bind_some, step_frozen net d x h]

private theorem loop_tick (tickCode : Code) (n x y : Nat)
    (stepEq : tickCode.eval x = Part.some y) :
    (loopCode tickCode (n+1)).eval x = (loopCode tickCode n).eval y := by
  induction n with
  | zero => simpa only [loopCode, comp_eval, Code.eval_id, Part.bind_some] using stepEq
  | succ n ih => rw [loopCode, comp_eval, ih, ← comp_eval, ← loopCode]

theorem loop_exact (net : Program 4008) (d n : Nat) (c : Config) (fit : Six.fits d c.tape) :
    (loopCode (step net d) n).eval (Six.start d c) =
      Part.some (Six.observe d (trace net d n c)) := by
  induction n generalizing c with
  | zero => exact Code.eval_id _
  | succ n ih =>
    rw [loop_tick _ n _ _ (step_exact net d c fit), trace]
    cases ht : tick net c with
    | next c' =>
      by_cases ok : Six.fits d c'.tape
      · simpa only [Six.clip, ite_eq_left ok, Six.observe] using ih c' ok
      · simp only [Six.clip, ite_eq_right ok, Six.observe]
        exact loop_frozen net d _ n (by simp [Six.stop])
    | invalid f =>
      cases f <;> simp only [Six.clip, Six.observe] <;>
        exact loop_frozen net d _ n (by simp [Six.stop])
    | halt b _ =>
      cases b <;> simp only [Six.clip, Six.observe, Bool.false_eq_true, ite_false, ite_true] <;>
        exact loop_frozen net d _ n (by simp [Six.frame])

theorem prefix_exact (bs : Bits) (fuel n : Nat) (h : bs.length ≤ 64) :
    (originalPrefix n).eval (packInput (bs,fuel)) =
      Part.some (Six.observe 7 (trace p 7 n (checkingTarget.initial bs))) := by
  have fit : Six.fits 6 (checkingTarget.initial bs).tape := by
    rw [← start_match]
    simpa [Six.fits, initial] using h
  have wide : Six.fits 7 (checkingTarget.initial bs).tape := by
    have hl := fit.1
    have hr := fit.2
    unfold Six.fits
    constructor <;> omega
  rw [originalPrefix, start, comp_eval, comp_eval, comp_eval, Joint.startWithFuel, pair_eval,
    comp_eval, left_eval, right_eval]
  simp only [packInput, Nat.unpair_pair, ImportWord.loader_exact 6 bs h, start_match,
    Part.bind_some, Part.map_some, left_eval, widen_exact _ fit, loop_exact p 7 n _ wide]

#print axioms loop_exact
#print axioms prefix_exact
end D5.S0.Rewriting.P4Radix.Checker.Wide
