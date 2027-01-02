import HeadFast

set_option autoImplicit false
namespace D5.S0.Rewriting.P4AbstractionGate

open TypedSK (Ty Term infer)
open Nat.Partrec (Code)
open TypeFieldAST (ast)
open TypeFieldSequence (pack)
open P4ProofTermAST (term)
open P4Walk (request termFuel)
open private wire comp_value from CheckedCompact
open private route guarded_value from HeadFast
open private env pair_value from AbstractWalk
open private body from InferPrefer
open private cons from TypeFieldSequence
open private first second marked from HeadMerge
open private got from FormulaTableReads
open private compactAbstract abstractHead compact_sound compactTerm dropHead from D5.S0.Rewriting.TypedSKProofEvidence
open private Scalar Scalar.value Scalar.code Scalar.correct fst snd comp pair guarded lit
  from D5.S0.Rewriting.TypedSKRunCode

/-- No branch of the original abstraction can produce a term if source
inference failed. This lets the executable stop before allocating a fallback
term for each child of an ill-typed application. -/
private theorem source_checked (Γ : List Ty) (a : Ty) (t : Term) (b : Ty) (u : Term)
    (finished : abstractHead Γ a t = some (b,u)) : infer (a::Γ) t = some b := by
  induction t generalizing b u with
  | var i =>
    cases h : infer (a::Γ) (.var i) with
    | none =>
      cases i with
      | zero => simp [infer] at h
      | succ i =>
        have missing : Γ[i]? = none := by simpa [infer] using h
        simp [abstractHead, compactAbstract, h, missing] at finished
    | some c =>
      cases hcap : compactAbstract Γ a (.var i) with
      | some entry =>
        obtain ⟨bc,uc⟩ := entry
        have eq : c = bc := by
          have := compact_sound Γ a (.var i) c bc uc h hcap
          exact this.1.symm
        have hb : bc = b := by
          cases i <;> simp [abstractHead, hcap] at finished <;> exact finished.1
        exact congrArg some (eq.trans hb)
      | none =>
        cases i with
        | zero => simp [infer] at h; simp [abstractHead, hcap] at finished; exact congrArg some (h.symm.trans finished.1)
        | succ i =>
          have here : Γ[i]? = some c := by simpa [infer] using h
          simp [abstractHead, hcap, here] at finished
          exact congrArg some finished.1
  | k x y =>
    simp [abstractHead, compactAbstract, infer,
      compactTerm,
      dropHead] at finished ⊢
    exact finished.1
  | s x y z =>
    simp [abstractHead, compactAbstract, infer,
      compactTerm,
      dropHead] at finished ⊢
    exact finished.1
  | app f x hf hx =>
    cases compact : compactAbstract Γ a (.app f x) with
    | some p =>
      obtain ⟨d,v⟩ := p
      cases h : infer (a::Γ) (.app f x) with
      | none => simp [compactAbstract, h] at compact
      | some c =>
        obtain ⟨same, _⟩ := compact_sound Γ a (.app f x) c d v h compact
        simp [abstractHead, compact] at finished
        exact congrArg some (same.symm.trans finished.1)
    | none =>
      cases h₁ : abstractHead Γ a f <;> cases h₂ : abstractHead Γ a x
      all_goals try simp [abstractHead, compact, h₁, h₂] at finished
      case some.some fdata xdata =>
        obtain ⟨ft, fterm⟩ := fdata
        obtain ⟨xt, xterm⟩ := xdata
        have tf := hf ft fterm h₁
        have tx := hx xt xterm h₂
        cases ft with
        | atom _ => simp [abstractHead, compact, h₁, h₂] at finished
        | arr dom cod =>
          by_cases h : dom = xt
          · simp [abstractHead, compact, h₁, h₂, h] at finished
            simp [infer, tf, tx, h, finished.1]
          · simp [abstractHead, compact, h₁, h₂, h] at finished

private theorem no_abstract (Γ : List Ty) (a : Ty) (t : Term)
    (failed : infer (a::Γ) t = none) : abstractHead Γ a t = none := by
  cases h : abstractHead Γ a t with
  | none => rfl
  | some p =>
    obtain ⟨b,u⟩ := p
    have typed := source_checked Γ a t b u h
    simp [failed] at typed

private def ΓCode : Scalar := first (first (first fst))
private def boundCode : Scalar := second (first (first fst))
private def termCode : Scalar := second fst
private def inferArgs : Scalar := pair (pair (marked (pair boundCode ΓCode)) termCode) snd
private def sourceType : Scalar := comp body inferArgs
private def candidate : Scalar := guarded sourceType route

def code : Code := Scalar.code candidate

theorem exact (Γ : List Ty) (a : Ty) (t : Term) (n : Nat) (size : termFuel t ≤ n) :
    code.eval (P4AbstractionWalk.input Γ a t n) = Part.some (wire (abstractHead Γ a t)) := by
  rw [code, Scalar.correct]
  have readType : Scalar.value sourceType (P4AbstractionWalk.input Γ a t n) =
      got (infer (a::Γ) t) := by
    rw [sourceType, comp_value]
    have operand : Scalar.value inferArgs (P4AbstractionWalk.input Γ a t n) =
        request (pack (a::Γ)) t n := by
      simp [inferArgs, ΓCode, boundCode, termCode, P4AbstractionWalk.input, request, env, marked,
        pair_value, first, second, comp_value, pack, cons, fst, snd, lit]
    rw [operand]
    have law := P4InferenceBudget.infer_with_budget (a::Γ) t n size
    rw [P4InferencePrefer.code, Scalar.correct, Part.some_inj] at law
    exact law
  simp only [candidate, guarded_value, readType]
  cases h : infer (a::Γ) t with
  | none => simp [got, no_abstract Γ a t h, wire]
  | some b =>
    have live : Nat.pair 1 (ast b) ≠ 0 := Nat.ne_of_gt (Nat.left_le_pair _ _)
    simp only [got, live, ite_false]
    have law := P4AbstractFast.exact Γ a t n size
    rw [P4AbstractFast.code, Scalar.correct] at law
    exact law

#print axioms exact
end D5.S0.Rewriting.P4AbstractionGate
