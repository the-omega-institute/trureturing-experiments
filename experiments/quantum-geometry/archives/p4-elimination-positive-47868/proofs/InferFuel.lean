import InferPrefer

set_option autoImplicit false
namespace D5.S0.Rewriting.P4InferenceBudget

open TypedSK (Ty Term infer)
open Nat.Partrec (Code)
open TypeFieldSequence (pack)
open P4ProofTermAST (term)
open P4Walk (termFuel request)
open private got from FormulaTableReads
open private queue ft sd from Walk
open private machine todo values rawTerm rawTag appFlag rawChildren preJobs appInitial
  initial boot remaining afterBoot run run_add iteration push body unpack_correct readValues
  unpackType descendJobs isApp ready visit workOut valueOut step next environment small from InferPrefer
open private Scalar.value Scalar.code Scalar.correct arg lit fst snd comp pair
  dispatch dispatch_value choose repeatStep sub sub_value
  from D5.S0.Rewriting.TypedSKRunCode
open private equalFlag equalFlag_value from PairBoundaryCode

private theorem settled (Γ : List Ty) (r f : Nat) :
    run f (machine (pack Γ) 2 r) = machine (pack Γ) 2 r := by
  have empty : (2 : Nat).unpair = (1, 0) := by decide +kernel
  have fixed : Scalar.value step (machine (pack Γ) 2 r) = machine (pack Γ) 2 r := by
    simp [step, workOut, valueOut, dispatch_value, todo, values, next, environment,
      machine, comp, fst, snd, pair, ft, sd, empty]
  exact Function.iterate_fixed fixed f

private theorem sent (Γ : List Ty) (t : Term) (e : Nat) :
    Scalar.value (pair boot remaining) (request (pack Γ) t (termFuel t + e)) =
      Nat.pair (afterBoot Γ t).1 ((afterBoot Γ t).2 + e) := by
  cases t <;>
    simp [pair, boot, dispatch_value, remaining, initial, appInitial, appFlag, rawTag, rawTerm,
      preJobs, rawChildren, comp, equalFlag_value, ft, sd, fst, snd, lit, term, request, sub_value,
      afterBoot, machine, queue, termFuel, visit, ready, Nat.add_comm, Nat.add_assoc]
  omega

/-- The machine keeps the last computed type after sufficient traversal.
The staged evaln cap remains independent of object traversal fuel. -/
theorem infer_with_budget (Γ : List Ty) (t : Term) (n : Nat) (enough : termFuel t ≤ n) :
    P4InferencePrefer.code.eval (request (pack Γ) t n) = Part.some (got (infer Γ t)) := by
  obtain ⟨extra, rfl⟩ := Nat.exists_eq_add_of_le enough
  rw [P4InferencePrefer.code, Scalar.correct]
  simp only [body, comp, sent, repeatStep, Nat.unpair_pair]
  change Part.some (Scalar.value unpackType (Scalar.value readValues (run _ _))) = _
  rw [run_add, iteration, settled Γ]
  simp [readValues, ft, values, fst, comp, machine, push, unpack_correct]

#print axioms infer_with_budget
end D5.S0.Rewriting.P4InferenceBudget
