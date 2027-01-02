import TermLookup

set_option autoImplicit false
namespace Roadmap45.TermTable

open D5.S0.Rewriting
open TypedSK (Ty Term)
open TypedSKProofSearch (State project formulas)
open P4ProofTermAST (term)
open P4Reindex (result)
open Nat.Partrec (Code)
open private lookup recover reindex from D5.S0.Rewriting.TypedSKProofEvidence
open private equalFlag equalFlag_value from PairBoundaryCode
open private Scalar Scalar.code Scalar.value Scalar.correct lit fst snd comp pair
  dispatch dispatch_value comp_eval pair_eval left_eval right_eval
  from D5.S0.Rewriting.TypedSKRunCode

def eliminationInput (table : Table) (Γ : List Ty) (domain target : Ty) : Nat :=
  Nat.pair (pack table) (Nat.pair (key (Γ,.arr domain target)) (key (Γ,domain)))

private def fetchFunction : Code := .comp find (.pair .left (.comp .left .right))
private def fetchArgument : Code := .comp find (.pair .left (.comp .right .right))
private def makeApp : Scalar :=
  dispatch fst (lit 0)
    (dispatch snd (lit 0)
      (pair (lit 1) (pair (lit 3) (pair (comp snd fst) (comp snd snd)))))

def eliminate : Code := .comp (Scalar.code makeApp) (.pair fetchFunction fetchArgument)

private theorem fetchFunction_exact (table : Table) (Γ : List Ty) (a b : Ty) :
    fetchFunction.eval (eliminationInput table Γ a b) =
      Part.some (result (lookup table (Γ, .arr a b))) := by
  rw [fetchFunction, comp_eval, pair_eval, eliminationInput, left_eval, Nat.unpair_pair,
    Part.bind_some, comp_eval, right_eval, Nat.unpair_pair, Part.bind_some, left_eval,
    Nat.unpair_pair, Part.map_some, Part.bind_some]
  exact find_exact table (Γ,.arr a b)

private theorem fetchArgument_exact (table : Table) (Γ : List Ty) (a b : Ty) :
    fetchArgument.eval (eliminationInput table Γ a b) =
      Part.some (result (lookup table (Γ, a))) := by
  rw [fetchArgument, comp_eval, pair_eval, eliminationInput, left_eval, Nat.unpair_pair,
    Part.bind_some, comp_eval, right_eval, Nat.unpair_pair, Part.bind_some, right_eval,
    Nat.unpair_pair, Part.map_some, Part.bind_some]
  exact find_exact table (Γ,a)

private theorem live (t : Term) : Nat.pair 1 (term t) ≠ 0 := by
  have h := Nat.left_le_pair 1 (term t)
  omega

private theorem makeApp_exact (f x : Option Term) :
    Scalar.value makeApp (Nat.pair (result f) (result x)) =
      result (do return .app (← f) (← x)) := by
  cases f <;> cases x <;>
    simp [makeApp, result, dispatch_value, lit, pair, fst, snd, comp, live, term]

/-- Elimination reuses the actual P2 table and rejects either missing premise. -/
theorem elim_exact (u : List Ty) (table : Table) (Γ : List Ty) (a b : Ty) :
    eliminate.eval (eliminationInput table Γ a b) =
      Part.some (result (recover u table ((Γ, b), .elim a))) := by
  rw [eliminate, comp_eval, pair_eval, fetchFunction_exact, fetchArgument_exact,
    Part.bind_some, Part.map_some, Part.bind_some, Scalar.correct, makeApp_exact]
  rfl

#print axioms elim_exact
end Roadmap45.TermTable
