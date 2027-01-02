import InferFuel
import CompactAbstract

set_option autoImplicit false
namespace D5.S0.Rewriting.P4CheckedCompact

open TypedSK (Ty Term infer)
open Nat.Partrec (Code)
open TypeFieldAST (ast)
open TypeFieldSequence (pack)
open P4ProofTermAST (term)
open P4Walk (request termFuel)
open P4Reindex (result)
open private got from FormulaTableReads
open private P4InferencePrefer.body from InferPrefer
open private P4CompactAbstract.body from CompactAbstract
open private equalFlag equalFlag_value from PairBoundaryCode
open private compactTerm compactAbstract dropHead from D5.S0.Rewriting.TypedSKProofEvidence
open private Scalar Scalar.value Scalar.code Scalar.correct arg lit inc fst snd comp pair
  choose
  from D5.S0.Rewriting.TypedSKRunCode

private def arrow (a b : Scalar) : Scalar := pair (lit 1) (pair a b)
private def mark (s : Scalar) : Scalar := pair (lit 1) s
private def first (a : Scalar) : Scalar := comp fst a
private def second (a : Scalar) : Scalar := comp snd a
private def activeInput : Scalar := fst
private def context : Scalar := first activeInput
private def boundType : Scalar := first (second activeInput)
private def objectTerm : Scalar := second (second activeInput)
private def inputContext : Scalar := mark (pair boundType context)
private def inferCode : Scalar := by
  exact P4InferencePrefer.body
private def inferred : Scalar := comp inferCode (pair (pair inputContext objectTerm) snd)
private def stage : Scalar := pair arg inferred

private def storedBound : Scalar := comp boundType fst
private def storedTerm : Scalar := comp objectTerm fst
private def storedCtx : Scalar := comp context fst
private def storedFuel : Scalar := second fst
private def inferredType : Scalar := second snd
private def compactCode : Scalar := P4CompactAbstract.body
private def candidate : Scalar := comp compactCode
  (pair (pair (pair storedTerm (pair inferredType storedBound)) (lit 0)) storedFuel)

private def candidateWithState : Scalar := pair arg candidate
private def savedCtx : Scalar := comp storedCtx fst
private def savedBound : Scalar := comp storedBound fst
private def savedType : Scalar := comp inferredType fst
private def fuelPlusThree : Scalar := comp inc (comp inc (comp inc (comp storedFuel fst)))
private def revised : Scalar := second snd
private def candidateInferred : Scalar := comp inferCode (pair (pair savedCtx revised) fuelPlusThree)
private def correctType : Scalar := comp equalFlag
  (pair candidateInferred (mark (arrow savedBound savedType)))
private def finish : Scalar := choose correctType (lit 0) (mark (pair savedType revised))
private def whenPresent (f : Scalar) : Scalar := choose snd (lit 0) f

private theorem whenPresent_value (f : Scalar) (x : Nat) :
    Scalar.value (whenPresent f) x = if x.unpair.2 = 0 then 0 else Scalar.value f x := rfl

private theorem comp_value (f g : Scalar) (x : Nat) :
    Scalar.value (comp f g) x = Scalar.value f (Scalar.value g x) := rfl

private def afterInference : Scalar := comp (whenPresent finish) candidateWithState

def input (Γ : List Ty) (a : Ty) (t : Term) (n : Nat) : Nat :=
  Nat.pair (Nat.pair (pack Γ) (Nat.pair (ast a) (term t))) n

private def wire (res : Option (Ty × Term)) : Nat :=
  match res with
  | none => 0
  | some (b,u) => Nat.pair 1 (Nat.pair (ast b) (term u))

def code : Code := Scalar.code (comp (whenPresent afterInference) stage)

private theorem dropped_cost (t u : Term) (h : dropHead t = some u) :
    termFuel u = termFuel t := by
  induction t generalizing u with
  | var i =>
    cases i <;> simp [dropHead] at h
    subst u
    rfl
  | k a b =>
    simp [dropHead] at h
    subst u
    rfl
  | s a b c =>
    simp [dropHead] at h
    subst u
    rfl
  | app f x hf hx =>
    cases lf : dropHead f <;> cases rx : dropHead x <;> simp [dropHead, lf, rx] at h
    subst u
    simp [termFuel, hf _ lf, hx _ rx]

private theorem compact_cost (b a : Ty) (t u : Term) (h : compactTerm b a t = some u) :
    termFuel u ≤ termFuel t + 3 := by
  have normal (same : compactTerm b a t = (dropHead t).map (Term.app (.k b a))) :
      termFuel u ≤ termFuel t + 3 := by
    rw [same] at h
    cases got : dropHead t <;> simp [got] at h
    subst u
    simp [termFuel, dropped_cost _ _ got]
    omega
  cases t with
  | var _ | k _ _ | s _ _ _ => exact normal rfl
  | app f x =>
    cases x with
    | var i =>
      cases i with
      | zero =>
        have ht : dropHead f = some u := h
        rw [dropped_cost _ _ ht]
        simp [termFuel]
        omega
      | succ _ => exact normal rfl
    | k _ _ | s _ _ _ | app _ _ => exact normal rfl


private theorem infer_body (Γ : List Ty) (t : Term) (n : Nat) (enough : termFuel t ≤ n) :
    Scalar.value inferCode (request (pack Γ) t n) = got (infer Γ t) := by
  apply Part.some_inj.mp
  exact (Scalar.correct inferCode _).symm.trans
    (P4InferenceBudget.infer_with_budget Γ t n enough)

private theorem compact_body (b a : Ty) (t : Term) (n : Nat) (enough : termFuel t ≤ n) :
    Scalar.value compactCode (P4CompactAbstract.input b a t n) =
      result (compactTerm b a t) := by
  apply Part.some_inj.mp
  exact (Scalar.correct compactCode _).symm.trans
    (P4CompactAbstract.exact_compact b a t n enough)

private def state (Γ : List Ty) (a : Ty) (t : Term) (n : Nat) (b : Option Ty) : Nat :=
  Nat.pair (input Γ a t n) (got b)

private theorem start (Γ : List Ty) (a : Ty) (t : Term) (n : Nat) (enough : termFuel t ≤ n) :
    Scalar.value stage (input Γ a t n) = state Γ a t n (infer (a :: Γ) t) := by
  simp only [stage, state, pair, arg, id_eq, inferred, inputContext, boundType, mark,
    context, objectTerm, activeInput, first, second, comp, fst, snd, lit, input, Nat.unpair_pair]
  exact congrArg (Nat.pair (input Γ a t n))
    (infer_body (a::Γ) t n enough)

private theorem candidate_value (Γ : List Ty) (a b : Ty) (t : Term) (n : Nat) (enough : termFuel t ≤ n) :
    Scalar.value candidate (state Γ a t n (some b)) = result (compactTerm b a t) := by
  have h := compact_body b a t n enough
  simpa only [candidate, storedTerm, inferredType, storedBound, storedFuel, state, input, got, comp,
    pair, fst, snd, objectTerm, second, first, boundType, activeInput, lit, Nat.unpair_pair,
    P4CompactAbstract.input] using h

private theorem read_rest (Γ : List Ty) (a b : Ty) (t u : Term) (n : Nat)
    (enough : termFuel u ≤ n+3) :
    Scalar.value finish (Nat.pair (state Γ a t n (some b)) (result (some u))) =
      if infer Γ u = some (.arr a b) then wire (some (b,u)) else 0 := by
  have actual : Scalar.value candidateInferred
      (Nat.pair (state Γ a t n (some b)) (result (some u))) = got (infer Γ u) := by
    have h := infer_body Γ u (n+3) enough
    simpa only [candidateInferred, request, savedCtx, revised, fuelPlusThree, storedFuel, storedCtx,
      state, input, got, result, comp, pair, fst, snd, context, activeInput, first, second, inc,
      Nat.unpair_pair, Nat.succ_eq_add_one, Nat.add_assoc] using h
  have got_injective : Function.Injective got := by
    intro l r same
    cases l <;> cases r <;> simp only [got] at same
    · rfl
    · have h := congrArg (fun w : Nat => w.unpair.1) same
      rw [Nat.unpair_pair] at h
      cases h
    · have h := congrArg (fun w : Nat => w.unpair.1) same
      rw [Nat.unpair_pair] at h
      cases h
    · exact congrArg some (TypeFieldAST.ast_injective (Nat.pair_eq_pair.mp same).2)
  have goal : Scalar.value (mark (arrow savedBound savedType))
      (Nat.pair (state Γ a t n (some b)) (result (some u))) = got (some (.arr a b)) := by
    simp [mark, arrow, savedBound, savedType, storedBound, inferredType, boundType, activeInput,
      first, second, state, input, got, ast, comp, pair, fst, snd, lit]
  simp only [finish, choose, correctType, comp, pair, actual, goal, equalFlag_value,
    show (got (infer Γ u) = got (some (.arr a b))) ↔ infer Γ u = some (.arr a b) from
      ⟨fun eq => got_injective eq, congrArg got⟩]
  by_cases h : infer Γ u = some (.arr a b) <;>
    simp [h, lit, mark, wire, savedType, revised, inferredType, second, state, result,
      got, comp, fst, snd, pair]

/-- Exact compact abstraction with both original infer checks run inside the
same code. A zero result still leaves the full fallback to its caller. -/
theorem exact_compact_checked (Γ : List Ty) (a : Ty) (t : Term) (n : Nat) (enough : termFuel t ≤ n) :
    code.eval (input Γ a t n) = Part.some (wire (compactAbstract Γ a t)) := by
  rw [code, Scalar.correct]
  rw [comp_value, start Γ a t n enough, whenPresent_value]
  cases inferred : infer (a::Γ) t with
  | none => simp [state, got, snd, lit, compactAbstract, inferred, wire]
  | some b =>
    have live : got (some b) ≠ 0 := Nat.ne_of_gt (Nat.left_le_pair _ _)
    have sent : Scalar.value candidateWithState (state Γ a t n (some b)) =
        Nat.pair (state Γ a t n (some b)) (result (compactTerm b a t)) := by
      simp only [candidateWithState, pair, arg, id_eq, candidate_value Γ a b t n enough]
    have st : (state Γ a t n (some b)).unpair.2 = got (some b) := by simp [state]
    rw [st, ite_eq_right live]
    simp only [afterInference, comp_value, sent, whenPresent_value, Nat.unpair_pair]
    cases selected : compactTerm b a t with
    | none => simp [result, compactAbstract, inferred, selected, wire]
    | some u =>
      have yes : result (some u) ≠ 0 := Nat.ne_of_gt (Nat.left_le_pair _ _)
      rw [ite_eq_right yes, read_rest Γ a b t u n ((compact_cost _ _ _ _ selected).trans (Nat.add_le_add_right enough 3))]
      by_cases h : infer Γ u = some (.arr a b) <;>
        simp [h, compactAbstract, inferred, selected, wire]

#print axioms exact_compact_checked
end D5.S0.Rewriting.P4CheckedCompact
