import D5.S0.Rewriting.TypedSKRunCode
import Batteries.Tactic.OpenPrivate

set_option autoImplicit false
namespace D5.S0.Rewriting.P4FirstReplay

open Nat.Partrec (Code)
open TypedSKCodec (Bits)
open TypedSKProofAcceptance (Target readRun)
open TypedSKValueCodec (RunResult bitCode packInput packRun)
open TypedSKRunCode (compile compile_eval)
open private Scalar Scalar.code Scalar.value Scalar.correct fst lit choose
  from D5.S0.Rewriting.TypedSKRunCode

private def isFuel : RunResult → Bool
  | .error .fuel => true
  | _ => false

private theorem tag_zero (result : RunResult) :
    (packRun result).unpair.1 = 0 ↔ isFuel result = true := by
  cases result with
  | error problem =>
    cases problem with
    | fuel | unreadableTape => simp [packRun, TypedSKValueCodec.packRunFrame, TypedSKValueCodec.runFields, isFuel]
    | fault fault => cases fault <;>
      simp [packRun, TypedSKValueCodec.packRunFrame, TypedSKValueCodec.runFields, isFuel]
  | ok result =>
    obtain ⟨b, w⟩ := result
    cases b <;> simp [packRun, TypedSKValueCodec.packRunFrame, TypedSKValueCodec.runFields, isFuel]

private def test {states : Nat} (target : Target states) : Code :=
  .comp (Scalar.code (choose fst (lit 1) (lit 0))) (compile target)

private theorem test_run {states : Nat} (target : Target states) (w : Bits) (fuel : Nat) :
    (test target).eval (packInput (w, fuel)) =
      Part.some (if isFuel (readRun target fuel w) then 1 else 0) := by
  change ((compile target).eval (packInput (w, fuel))).bind
    (fun n => (Scalar.code (choose fst (lit 1) (lit 0))).eval n) = _
  rw [compile_eval, Part.bind_some, Scalar.correct]
  simp only [choose, fst, lit, tag_zero]

/-- Minimize source fuel by actually running the fixed numerical machine.
Exhaustion is the sole outcome for which the search advances. -/
def seek {states : Nat} (target : Target states) : Code :=
  .comp (.rfind' (test target)) (.pair Code.id .zero)

private theorem eval_search (c : Code) (x : Nat) :
    (.rfind' c : Code).eval (Nat.pair x 0) =
      Nat.rfind (fun n => (fun m : Nat => decide (m = 0)) <$> c.eval (Nat.pair x n)) := by
  simp only [Code.eval, Nat.unpaired, Nat.unpair_pair, Nat.add_zero]
  exact Part.map_id' (fun _ => rfl) _
theorem seek_exact {states : Nat} (target : Target states) (w : Bits) (fuel : Nat)
    (done : isFuel (readRun target fuel w) = false)
    (short : ∀ j < fuel, readRun target j w = .error .fuel) :
    (seek target).eval (bitCode w) = Part.some fuel := by
  simp only [seek, Code.eval.eq_6, Code.eval.eq_5, Code.eval_id, Code.eval.eq_1, pure, PFun.pure,
    Seq.seq, Part.map_eq_map,
    show ∀ (v : Part Nat) (c : Code), v >>= c.eval = v.bind (fun x => c.eval x)
      from fun _ _ => rfl, Part.bind_some, Part.map_some]
  have here : true ∈ (fun m : Nat => decide (m = 0)) <$> (test target).eval (Nat.pair (bitCode w) fuel) := by
    have result := test_run target w fuel
    rw [done] at result
    change (test target).eval (Nat.pair (bitCode w) fuel) = Part.some 0 at result
    simp [result]
  have prior (j : Nat) (before : j < fuel) :
      false ∈ (fun m : Nat => decide (m = 0)) <$> (test target).eval (Nat.pair (bitCode w) j) := by
    have result := test_run target w j
    rw [short j before] at result
    change (test target).eval (Nat.pair (bitCode w) j) = Part.some 1 at result
    simp [result]
  let predicate : Nat → Part Bool := fun j =>
    (fun m : Nat => decide (m = 0)) <$> (test target).eval (Nat.pair (bitCode w) j)
  have least : fuel ∈ Nat.rfind predicate := Nat.mem_rfind.mpr ⟨here, fun h => prior _ h⟩
  have found : Nat.rfind predicate = Part.some fuel := Part.eq_some_iff.mpr least
  rw [eval_search]
  exact found


/-- Return the original little-endian bit-frame result and the earliest
fuel that produced it. It accepts a bit frame and has no fuel argument. -/
def readFirst {states : Nat} (target : Target states) : Code :=
  .comp (.pair .right (compile target)) (.pair Code.id (seek target))

theorem original_output {states : Nat} (target : Target states) (w : Bits) (fuel : Nat)
    (done : isFuel (readRun target fuel w) = false)
    (short : ∀ j < fuel, readRun target j w = .error .fuel) :
    (readFirst target).eval (bitCode w) =
      Part.some (Nat.pair fuel (packRun (readRun target fuel w))) := by
  change ((.pair Code.id (seek target) : Code).eval (bitCode w)).bind
    (fun n => (.pair .right (compile target) : Code).eval n) = _
  simp only [Code.eval.eq_5, Code.eval_id, Code.eval.eq_4, PFun.coe_val, Seq.seq,
    Part.map_eq_map, seek_exact target w fuel done short, Part.bind_some, Part.map_some,
    Nat.unpair_pair]
  simpa only [packInput, Part.map_some] using
    congrArg (Part.map (Nat.pair fuel)) (compile_eval target w fuel)

#print axioms original_output
end D5.S0.Rewriting.P4FirstReplay
