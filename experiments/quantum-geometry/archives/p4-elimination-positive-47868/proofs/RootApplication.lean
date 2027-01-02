import AbstractGate
import HeadMergeGate

set_option autoImplicit false
namespace D5.S0.Rewriting.P4RootApplication

open TypedSK (Ty Term infer)
open Nat.Partrec (Code)
open TypeFieldAST (ast)
open TypeFieldSequence (pack)
open P4ProofTermAST (term)
open P4Walk (request termFuel)
open private wire comp_value whenPresent afterInference stage from CheckedCompact
open private route guarded_value rawTag isApp from HeadFast
open private env choice_value pair_value from AbstractWalk
open private sourceType no_abstract inferArgs ΓCode boundCode termCode from AbstractGate
open private got from FormulaTableReads
open private body from InferPrefer
open private cons from TypeFieldSequence
open private marked from HeadMerge
open private first second from HeadMerge
open private result from HeadMergeGate
open private compactAbstract abstractHead from D5.S0.Rewriting.TypedSKProofEvidence
open private equalFlag equalFlag_value from PairBoundaryCode
open private Scalar Scalar.value Scalar.code Scalar.correct fst snd comp pair lit choose guarded
  from D5.S0.Rewriting.TypedSKRunCode

private def subject : Scalar := second fst
private def children : Scalar := second subject
private def context : Scalar := first fst
private def assumption : Scalar := second (first context)
private def compactReq : Scalar :=
  pair (pair (first (first context)) (pair assumption subject)) snd
private def compactRoot : Scalar := comp (comp (whenPresent afterInference) stage) compactReq
private def left : Scalar := comp route (pair (pair context (first children)) snd)
private def right : Scalar := comp route (pair (pair context (second children)) snd)
private def merged : Scalar := comp result (pair (pair assumption left) right)
private def didNotCompact : Scalar := comp equalFlag (pair compactRoot (lit 0))
private def application : Scalar := choose compactRoot (guarded didNotCompact merged) compactRoot
private def leaf : Scalar := guarded (comp equalFlag (pair isApp (lit 0))) route
private def run : Scalar := choose isApp leaf (guarded sourceType application)

def code : Code := Scalar.code run

private theorem root_compact (Γ : List Ty) (a : Ty) (t : Term) (f : Nat) (enough : termFuel t ≤ f) :
    Scalar.value compactRoot (P4AbstractionWalk.input Γ a t f) = wire (compactAbstract Γ a t) := by
  rw [compactRoot, comp_value]
  have operand : Scalar.value compactReq (P4AbstractionWalk.input Γ a t f) =
      P4CheckedCompact.input Γ a t f := by
    simp [compactReq, subject, context, assumption, P4AbstractionWalk.input, P4CheckedCompact.input,
      env, request, pair_value, comp_value, first, second, fst, snd]
  rw [operand]
  have exactness := P4CheckedCompact.exact_compact_checked Γ a t f enough
  rw [P4CheckedCompact.code, Scalar.correct, Part.some_inj] at exactness
  exact exactness

private theorem root_merge (Γ : List Ty) (a : Ty) (t u : Term) (f : Nat)
    (bound : termFuel (.app t u) ≤ f) (miss : compactAbstract Γ a (.app t u) = none) :
    Scalar.value merged (P4AbstractionWalk.input Γ a (.app t u) f) =
      wire (abstractHead Γ a (.app t u)) := by
  have enough : 1 + termFuel t + termFuel u + 1 ≤ f := bound
  have lt := P4AbstractFast.exact Γ a t f (by omega)
  have rt := P4AbstractFast.exact Γ a u f (by omega)
  rw [P4AbstractFast.code, Scalar.correct, Part.some_inj] at lt rt
  have h₁ : Scalar.value left (P4AbstractionWalk.input Γ a (.app t u) f) =
      wire (abstractHead Γ a t) := by
    rw [left, comp_value]
    have operand : Scalar.value (pair (pair context (first children)) snd)
        (P4AbstractionWalk.input Γ a (.app t u) f) = P4AbstractionWalk.input Γ a t f := by
      simp [P4AbstractionWalk.input, request, children, context, subject, comp_value,
        pair_value, first, second, term, fst, snd]
    rw [operand]
    exact lt
  have h₂ : Scalar.value right (P4AbstractionWalk.input Γ a (.app t u) f) =
      wire (abstractHead Γ a u) := by
    rw [right, comp_value]
    have operand : Scalar.value (pair (pair context (second children)) snd)
        (P4AbstractionWalk.input Γ a (.app t u) f) = P4AbstractionWalk.input Γ a u f := by
      simp [P4AbstractionWalk.input, request, children, context, subject, comp_value,
        pair_value, first, second, term, fst, snd]
    rw [operand]
    exact rt
  have ty : Scalar.value assumption (P4AbstractionWalk.input Γ a (.app t u) f) = ast a := by
    simp [assumption, context, P4AbstractionWalk.input, request, env, first, second, comp_value,
      fst, snd]
  rw [merged, comp_value]
  simp only [pair_value, ty, h₁, h₂]
  have guard := P4MergeGuarded.exact a (abstractHead Γ a t) (abstractHead Γ a u)
  rw [P4MergeGuarded.code, Scalar.correct, Part.some_inj, P4MergeGuarded.input] at guard
  have original := P4AbstractMerge.original_application Γ a t u miss
  rw [P4AbstractMerge.merge_exact, Part.some_inj] at original
  exact guard.trans original

theorem app_exact (Γ : List Ty) (a : Ty) (t u : Term) (f : Nat)
    (bound : termFuel (.app t u) ≤ f) :
    Scalar.value application (P4AbstractionWalk.input Γ a (.app t u) f) =
      wire (abstractHead Γ a (.app t u)) := by
  have compact := root_compact Γ a (.app t u) f bound
  have select :
      Scalar.value didNotCompact (P4AbstractionWalk.input Γ a (.app t u) f) =
        if wire (compactAbstract Γ a (.app t u)) = 0 then 1 else 0 := by
    simp [didNotCompact, comp_value, pair_value, equalFlag_value, lit, compact]
  simp only [application, choice_value, guarded_value, compact, select]
  cases h : compactAbstract Γ a (.app t u) with
  | none => simp [wire, root_merge Γ a t u f bound h]
  | some ptr =>
    obtain ⟨b,v⟩ := ptr
    have notNone : Nat.pair 1 (Nat.pair (ast b) (term v)) ≠ 0 := Nat.ne_of_gt (Nat.left_le_pair _ _)
    simp [wire, notNone, abstractHead, h]

#print axioms app_exact

private theorem readType_exact (Γ : List Ty) (a : Ty) (t : Term) (n : Nat) (size : termFuel t ≤ n) :
    Scalar.value sourceType (P4AbstractionWalk.input Γ a t n) = got (infer (a::Γ) t) := by
  rw [sourceType, comp_value]
  have operand : Scalar.value inferArgs (P4AbstractionWalk.input Γ a t n) = request (pack (a::Γ)) t n := by
    simp [inferArgs, ΓCode, boundCode, termCode, P4AbstractionWalk.input, request, env, marked,
      pair_value, first, second, comp_value, pack, cons, fst, snd, lit]
  rw [operand]
  have law := P4InferenceBudget.infer_with_budget (a::Γ) t n size
  rw [P4InferencePrefer.code, Scalar.correct, Part.some_inj] at law
  exact law

theorem exact (Γ : List Ty) (a : Ty) (t : Term) (f : Nat) (bound : termFuel t ≤ f) :
    code.eval (P4AbstractionWalk.input Γ a t f) = Part.some (wire (abstractHead Γ a t)) := by
  rw [code, Scalar.correct]
  have marker : Scalar.value isApp (P4AbstractionWalk.input Γ a t f) =
      (if (term t).unpair.1 = 3 then 1 else 0) := by
    simp [isApp, equalFlag_value, pair_value, rawTag, P4AbstractionWalk.input, request, first,
      second, comp_value, fst, snd, lit]
  have marker' : Scalar.value (comp equalFlag (pair isApp (lit 0)))
      (P4AbstractionWalk.input Γ a t f) =
      (if Scalar.value isApp (P4AbstractionWalk.input Γ a t f) = 0 then 1 else 0) := by
    simp [comp_value, pair_value, equalFlag_value, lit]
  have original := P4AbstractFast.exact Γ a t f bound
  rw [P4AbstractFast.code, Scalar.correct, Part.some_inj] at original
  have direct : Scalar.value leaf (P4AbstractionWalk.input Γ a t f) =
      if (term t).unpair.1 = 3 then 0 else wire (abstractHead Γ a t) := by
    simp [leaf, guarded_value, marker', marker, original]
  simp only [run, choice_value, marker, direct]
  cases t with
  | var i => simp [term]
  | k b c => simp [term]
  | s b c d => simp [term]
  | app t u =>
    simp only [term, Nat.unpair_pair, ite_true, Nat.one_ne_zero, ite_false, guarded_value]
    have readType := readType_exact Γ a (.app t u) f bound
    rw [readType]
    cases inferred : infer (a::Γ) (.app t u) with
    | none => simp [got, no_abstract Γ a (.app t u) inferred, wire]
    | some b =>
      have nz : Nat.pair 1 (ast b) ≠ 0 := Nat.ne_of_gt (Nat.left_le_pair _ _)
      simp only [got, nz, ite_false, app_exact Γ a t u f bound]

#print axioms exact
end D5.S0.Rewriting.P4RootApplication
