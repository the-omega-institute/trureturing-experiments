import EvalLaws
import TermElimination
import IntroAbstraction

set_option autoImplicit false
namespace Roadmap45.TermTable

open D5.S0.Rewriting
open TypedSK (Ty Term)
open TypedSKProofSearch (State project)
private abbrev types := TypeFieldSequence.pack
open TypeFieldAST (ast)
open P4ProofTermAST (term)
open P4Reindex (result)
open Nat.Partrec (Code)
open private introCode from IntroAbstraction
open private lookup recover position from D5.S0.Rewriting.TypedSKProofEvidence
open private Scalar Scalar.code Scalar.value Scalar.correct lit fst snd comp pair arg
  dispatch dispatch_value add add_value inc
  from D5.S0.Rewriting.TypedSKRunCode

def introductionInput (u : List Ty) (table : Table) (Γ : List Ty) (a b : Ty) : Nat :=
  let src := project u (a :: Γ)
  Nat.pair (Nat.pair (pack table) (key (src,b)))
    (Nat.pair (types src) (Nat.pair (types Γ) (Nat.pair (ast a) (ast b))))

private def makeArgs : Scalar :=
  let t := comp snd snd
  let size := comp inc (add t t)
  let width := comp inc (comp fst (comp snd fst))
  pair fst (pair t (pair size width))

private def branch : Scalar :=
  dispatch snd (lit 0) (comp introCode makeArgs)

def introduce : Code := .comp (Scalar.code branch) (.pair .right (.comp find .left))

private theorem term_bound (t : Term) : P4Walk.termFuel t ≤ 2 * term t + 1 := by
  induction t with
  | var i => simp [P4Walk.termFuel]
  | k a b => simp [P4Walk.termFuel]
  | s a b c => simp [P4Walk.termFuel]
  | app f x hf hx =>
    have kids := Nat.add_le_pair (term f) (term x)
    have parent := Nat.add_le_pair 3 (Nat.pair (term f) (term x))
    rw [P4Walk.termFuel, term]
    omega

private theorem width_bound (Γ : List Ty) : Γ.length ≤ types Γ := by
  induction Γ with
  | nil => exact Nat.zero_le _
  | cons a Γ ih =>
    have inn := Nat.right_le_pair (ast a) (types Γ)
    have outer := Nat.add_le_pair 1 (Nat.pair (ast a) (types Γ))
    change Γ.length + 1 ≤ Nat.pair 1 (Nat.pair (ast a) (types Γ))
    omega

theorem intro_exact (u : List Ty) (table : Table) (Γ : List Ty) (a b : Ty) :
    introduce.eval (introductionInput u table Γ a b) =
      Part.some (result (recover u table ((Γ, .arr a b), .intro))) := by
  let src := project u (a :: Γ)
  let params := Nat.pair (types src) (Nat.pair (types Γ) (Nat.pair (ast a) (ast b)))
  let found := result (lookup table (src,b))
  have input_eq : introductionInput u table Γ a b =
      Nat.pair (Nat.pair (pack table) (key (src,b))) params := rfl
  have routed : introduce.eval (introductionInput u table Γ a b) =
      Part.some (Scalar.value branch (Nat.pair params found)) := by
    rw [introduce, Roadmap45.EvalLaws.composition, Roadmap45.EvalLaws.pairing, input_eq, Roadmap45.EvalLaws.secondProjection, Nat.unpair_pair,
      Part.bind_some, Roadmap45.EvalLaws.composition, Roadmap45.EvalLaws.firstProjection, Nat.unpair_pair, Part.bind_some, find_exact,
      Part.map_some, Part.bind_some, Scalar.correct]
  rw [routed]
  have run_branch (p z : Nat) : Scalar.value branch (Nat.pair p z) =
      if z = 0 then 0 else Scalar.value introCode (Scalar.value makeArgs (Nat.pair p z)) := by
    simp only [branch, dispatch_value, snd, Nat.unpair_pair, lit, comp]
  rw [run_branch]
  change Part.some (if result (lookup table (src,b)) = 0 then 0
    else Scalar.value introCode (Scalar.value makeArgs (Nat.pair params (result (lookup table (src,b)))))) = _
  cases hit : lookup table (src,b) with
  | none =>
    simp [src, recover, hit, result]
  | some t =>
    have live : result (some t) ≠ 0 := Nat.ne_of_gt (Nat.left_le_pair 1 (term t))
    rw [ite_eq_right live]
    have prepared : Scalar.value makeArgs (Nat.pair params (result (some t))) =
        P4IntroAbstraction.input src Γ a b t (2 * term t + 1) (types Γ + 1) := by
      simp [makeArgs, params, P4IntroAbstraction.input, result, comp, pair, fst, snd, inc,
        add_value, Nat.two_mul]
    have checked := P4IntroAbstraction.exact_recover_intro u Γ table a b t hit
      _ _ (term_bound t) (Nat.succ_le_succ (width_bound Γ))
    rw [P4IntroAbstraction.code, Scalar.correct, Part.some_inj] at checked
    change Part.some (Scalar.value introCode (Scalar.value makeArgs (Nat.pair params (result (some t))))) = _
    rw [prepared]
    exact congrArg Part.some checked

#print axioms intro_exact
end Roadmap45.TermTable
