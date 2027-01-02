import FormulaOrdinal
import Batteries.Tactic.OpenPrivate

set_option autoImplicit false
namespace D5.S0.Rewriting.P4ProofTermAST

open Nat.Partrec (Code)
open TypedSK (Ty Term)
open TypeFieldAST (ast)
open TypeFieldSequence (pack)
open private scalar from FormulaOrdinal
open P4FormulaOrdinal (rank_value)
open private ranked from FactoredRules
open private formulaIndex from WorldIndices
open private pair_eval from D5.S0.Rewriting.TypedSKRunCode
open private Scalar Scalar.code Scalar.value Scalar.correct fst snd lit comp pair sub sub_value arg
  dispatch dispatch_value from D5.S0.Rewriting.TypedSKRunCode

/-- Keep recursive proof terms as tagged constructors. These operations use
pairing and literal tags, with no explicit bit width during construction. -/
def term : Term → Nat
  | .var i => Nat.pair 0 i
  | .k a b => Nat.pair 1 (Nat.pair (ast a) (ast b))
  | .s a b c => Nat.pair 2 (Nat.pair (Nat.pair (ast a) (ast b)) (ast c))
  | .app f x => Nat.pair 3 (Nat.pair (term f) (term x))

def application : Code := .pair (Code.const 3) Code.id

theorem application_exact (f x : Term) :
    application.eval (Nat.pair (term f) (term x)) =
      Part.some (term (.app f x)) := by
  simp [application, pair_eval, Code.eval_const, Code.eval_id, term]

private def varAST : Scalar := pair (lit 0) (sub fst (lit 1))
private def hyp : Scalar := comp (dispatch fst (lit 0) (pair (lit 1) varAST))
  (pair scalar (lit 0))

def hypothesis : Code := Scalar.code hyp

/-- Use the first occurrence as P2 does, retaining a separate outer positive
tag even when the indexed variable is zero. Repetition is permitted. -/
theorem hypothesis_exact (Γ : List Ty) (a : Ty) (fuel : Nat) (enough : Γ.length ≤ fuel) :
    hypothesis.eval (Nat.pair (ast a) (Nat.pair (pack Γ) fuel)) =
      Part.some (if a ∈ Γ then Nat.pair 1 (term (.var (Γ.idxOf a))) else 0) := by
  rw [hypothesis, Scalar.correct]
  simp only [hyp, comp, pair, lit, dispatch_value, fst, Nat.unpair_pair,
    rank_value Γ a fuel enough]
  by_cases hit : a ∈ Γ
  · simp [ranked, formulaIndex, hit, varAST, term, pair, lit, sub_value, fst]
  · simp [ranked, formulaIndex, hit]

/-- Closed SK bracket abstraction for `[x] x` takes the original annotation
at each K and S occurrence. Input is the AST of the type of x. -/
private def arrow : Scalar := pair (lit 1) (pair fst snd)
private def aToA : Scalar := comp arrow (pair arg arg)
private def k : Scalar := pair (lit 1) (pair fst snd)
private def s : Scalar := pair (lit 2) (pair (pair fst (comp fst snd)) (comp snd snd))
private def app : Scalar := pair (lit 3) (pair fst snd)
private def identityAST : Scalar :=

  let left := comp app (pair (comp s (pair arg (pair aToA arg))) (comp k (pair arg aToA)))
  comp app (pair left (comp k (pair arg arg)))

def identity : Code := Scalar.code identityAST

theorem identity_exact (a : Ty) :
    identity.eval (ast a) = Part.some (term (TypedSK.identity a)) := by
  rw [identity, Scalar.correct]
  simp [identityAST, arrow, aToA, k, s, app, term, TypedSK.identity, pair, comp, fst, snd, lit,
    ast, arg]

#print axioms application_exact
#print axioms hypothesis_exact
#print axioms identity_exact
end D5.S0.Rewriting.P4ProofTermAST
