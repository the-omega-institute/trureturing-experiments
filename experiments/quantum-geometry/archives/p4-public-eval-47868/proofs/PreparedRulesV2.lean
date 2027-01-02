import EvalLaws
import TermIntroductionV4

set_option autoImplicit false
namespace Roadmap45.TermTable

open D5.S0.Rewriting
open TypedSK (Ty Term)
open TypedSKProofSearch (Entry Rule State project)
open P4ProofTermAST (term hypothesis hypothesis_exact)
open P4Reindex (result)
open TypeFieldAST (ast)
open Nat.Partrec (Code)
open private lookup recover position from D5.S0.Rewriting.TypedSKProofEvidence
open private Scalar Scalar.code Scalar.value Scalar.correct lit fst snd comp pair arg
  dispatch dispatch_value inc add add_value sub sub_value
  from D5.S0.Rewriting.TypedSKRunCode

private def ctx := TypeFieldSequence.pack

private theorem width (Γ : List Ty) : Γ.length ≤ ctx Γ := by
  induction Γ with
  | nil => exact Nat.zero_le _
  | cons a Γ ih =>
    have inn := Nat.right_le_pair (ast a) (ctx Γ)
    have outer := Nat.add_le_pair 1 (Nat.pair (ast a) (ctx Γ))
    change Γ.length + 1 ≤ Nat.pair 1 (Nat.pair (ast a) (ctx Γ))
    omega

private theorem position_eq (a : Ty) (Γ : List Ty) :
    position a Γ = if a ∈ Γ then some (Γ.idxOf a) else none := by
  induction Γ with
  | nil => simp [position]
  | cons x xs ih =>
    by_cases same : x = a
    · subst x
      simp [position]
    · simp [position, same, Ne.symm same, ih]

def argument (u : List Ty) (e : Entry) : Nat :=
  match e with
  | ((Γ, a), .hyp) => Nat.pair 0 (Nat.pair (ast a) (Nat.pair (ctx Γ) (ctx Γ)))
  | ((_, .atom _), .intro) => Nat.pair 1 0
  | ((Γ, .arr a b), .intro) =>
    let ext := project u (a :: Γ)
    Nat.pair 2 (Nat.pair (key (ext,b))
      (Nat.pair (ctx ext) (Nat.pair (ctx Γ) (Nat.pair (ast a) (ast b)))))
  | ((Γ, b), .elim a) => Nat.pair 3 (Nat.pair (key (Γ,.arr a b)) (key (Γ,a)))

private def input (u : List Ty) (table : Table) (e : Entry) : Nat :=
  Nat.pair (pack table) (argument u e)

private def tag := comp fst snd
private def argData := comp snd snd
private def first := comp fst argData
private def rest := comp snd argData
open private hyp from ProofTermAST
open private branch from TermIntroductionV4
open private makeApp fetchFunction_exact fetchArgument_exact from TermElimination
open private search from TermLookup

private def findPair := comp search (pair fst first)
private def another := comp search (pair fst rest)
private def introduction := comp branch (pair rest findPair)
private def elimination := comp makeApp (pair findPair another)
private def stage : Scalar :=
  dispatch tag (comp hyp argData)
    (dispatch (sub tag (lit 1)) (lit 0)
      (dispatch (sub tag (lit 2)) introduction elimination))

def recoverCode : Code := Scalar.code stage

private theorem hypothesis_step (Γ : List Ty) (a : Ty) :
    Scalar.value hyp (Nat.pair (ast a) (Nat.pair (ctx Γ) (ctx Γ))) =
      result (recover [] [] ((Γ,a),.hyp)) := by
  have h := hypothesis_exact Γ a _ (width Γ)
  rw [hypothesis, Scalar.correct, Part.some_inj] at h
  unfold ctx at h ⊢
  rw [h]
  simp [recover, position_eq]
  split <;> simp [result]

private theorem recover_value (u : List Ty) (table : Table) (e : Entry) :
    Scalar.value stage (input u table e) = result (recover u table e) := by
  rcases e with ⟨⟨Γ,b⟩,r⟩
  cases r with
  | hyp =>
    simp only [stage, dispatch_value, input, argument, tag, argData, fst, snd, comp,
      Nat.unpair_pair, ite_true, eq_self]
    exact hypothesis_step Γ b
  | intro =>
    cases b with
    | atom n =>
      simp [stage, dispatch_value, input, argument, tag, comp, fst, snd, lit, sub_value,
        recover, result]
    | arr a b =>
      have h := intro_exact u table Γ a b
      rw [introduce, Roadmap45.EvalLaws.composition, Roadmap45.EvalLaws.pairing, Roadmap45.EvalLaws.secondProjection, introductionInput, Nat.unpair_pair,
        Part.bind_some, Roadmap45.EvalLaws.composition, Roadmap45.EvalLaws.firstProjection, Nat.unpair_pair, Part.bind_some, find,
        Scalar.correct, Part.map_some, Part.bind_some, Scalar.correct, Part.some_inj] at h
      simpa only [stage, dispatch_value, input, argument, tag, introduction, findPair, first,
        argData, rest, comp, pair, fst, snd, Nat.unpair_pair, sub_value, lit, Nat.reduceSub,
        Nat.succ_ne_zero, ite_false, ite_true, eq_self, ctx] using h
  | elim a =>
    have h := elim_exact u table Γ a b
    rw [eliminate, Roadmap45.EvalLaws.composition, Roadmap45.EvalLaws.pairing, fetchFunction_exact, fetchArgument_exact, Part.bind_some,
      Part.map_some, Part.bind_some, Scalar.correct, Part.some_inj] at h
    have f := find_exact table (Γ, .arr a b)
    have x := find_exact table (Γ, a)
    rw [find, Scalar.correct, Part.some_inj] at f x
    rw [← f, ← x] at h
    simpa only [stage, dispatch_value, input, argument, tag, elimination, findPair, first,
      argData, rest, another, comp, pair, fst, snd, Nat.unpair_pair, sub_value, lit, Nat.reduceSub,
      Nat.succ_ne_zero, ite_false, ite_true, eq_self, ctx] using h

theorem recover_exact (u : List Ty) (table : Table) (e : Entry) :
    recoverCode.eval (Nat.pair (pack table) (argument u e)) =
      Part.some (result (recover u table e)) := by
  rw [recoverCode, Scalar.correct]
  exact congrArg Part.some (recover_value u table e)

#print axioms recover_exact
end Roadmap45.TermTable
