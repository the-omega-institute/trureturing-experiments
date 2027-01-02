import RootApplication

set_option autoImplicit false
namespace D5.S0.Rewriting.P4IntroAbstraction

open TypedSK (Ty Term infer)
open Nat.Partrec (Code)
open TypeFieldAST (ast)
open TypeFieldSequence (pack)
open P4ProofTermAST (term)
open P4Walk (prepare request termFuel)
open P4Reindex (result)
open private env choice_value pair_value from AbstractWalk
open private wire comp_value from CheckedCompact
open private pickScalar got from FormulaTableReads
open private walk walk_exact reindexLeaf map_reindex context ft sd from Walk
open private shift from Variable
open private sourceType source_checked no_abstract from AbstractGate
open private readType_exact run from RootApplication
open private first second marked from HeadMerge
open private guarded_value from HeadFast
open private equalFlag equalFlag_value from PairBoundaryCode
open private position reindex abstractHead abstractHead_complete from D5.S0.Rewriting.TypedSKProofEvidence
open private cons from TypeFieldSequence
open private Scalar Scalar.value Scalar.code Scalar.correct arg lit fst snd comp pair choose guarded
  from D5.S0.Rewriting.TypedSKRunCode

private def prepareContext : Scalar := first fst
private def pairTypes : Scalar := second (second fst)
private def ambient : Scalar := first (second fst)
private def boundTy : Scalar := first pairTypes
private def goalTy : Scalar := second pairTypes
private def extended : Scalar := marked (pair boundTy ambient)
private def original : Scalar := first snd
private def size : Scalar := first (second snd)
private def width : Scalar := second (second snd)
private def repositionArgs : Scalar :=
  pair (pair (pair (pair prepareContext extended) width) original) size
private def reposition : Scalar := comp (walk reindexLeaf) repositionArgs
private def abstractionArgs : Scalar :=
  pair (pair (pair (pair ambient boundTy) size) (second reposition)) size
private def holds : Scalar :=
  comp equalFlag (pair (comp sourceType abstractionArgs) (marked goalTy))
private def abstraction : Scalar := comp run abstractionArgs
private def shiftTermOut : Scalar := marked (second (second abstraction))
private def introCode : Scalar := guarded reposition (guarded holds shiftTermOut)

def code : Code := Scalar.code introCode

def input (src Γ : List Ty) (a b : Ty) (t : Term) (f w : Nat) : Nat :=
  Nat.pair (Nat.pair (pack src) (Nat.pair (pack Γ) (Nat.pair (ast a) (ast b))))
    (Nat.pair (term t) (Nat.pair f w))

private theorem moved_size (src dst : List Ty) (t t' : Term) (h : reindex src dst t = some t') :
    termFuel t' = termFuel t := by
  induction t generalizing t' with
  | var i =>
    cases a : src[i]? with
    | none => simp [reindex, a] at h
    | some ty =>
      cases moved : position ty dst <;> simp [reindex, a, moved] at h
      subst t'
      simp [termFuel]
  | k a b =>
    simp [reindex] at h
    subst t'
    rfl
  | s a b c =>
    simp [reindex] at h
    subst t'
    rfl
  | app f x hf hx =>
    cases l : reindex src dst f <;> cases r : reindex src dst x <;> simp [reindex, l, r] at h
    subst t'
    simp [termFuel, hf _ l, hx _ r]

private theorem reposition_exact (src Γ : List Ty) (a b : Ty) (t : Term) (f w : Nat)
    (enough : termFuel t ≤ f) (inside : (a::Γ).length ≤ w) :
    Scalar.value reposition (input src Γ a b t f w) = result (reindex src (a::Γ) t) := by
  rw [reposition, comp_value]
  have operand : Scalar.value repositionArgs (input src Γ a b t f w) =
      prepare src (a::Γ) t w f := by
    simp [repositionArgs, input, prepare, context, request, prepareContext, extended, marked,
      pairTypes, boundTy, ambient, original, size, width, first, second, pair_value, comp_value,
      pack, cons, fst, snd, lit]
  rw [operand, prepare]
  have law (i : Nat) :
      Scalar.value reindexLeaf (Nat.pair (context src (a::Γ) w) i) =
        result (reindex src (a::Γ) (.var i)) := by
    have value : Scalar.value shift (P4Reindex.input src (a::Γ) i w) =
        result (reindex src (a::Γ) (.var i)) := by
      apply Part.some_inj.mp
      exact (Scalar.correct shift _).symm.trans (P4Reindex.variable_exact src (a::Γ) i w inside)
    simpa only [reindexLeaf, ft, sd, fst, snd, comp, pair, context, P4Reindex.input, Nat.unpair_pair] using value
  rw [walk_exact _ _ _ law t f enough, map_reindex]

private def intro (src Γ : List Ty) (a b : Ty) (t : Term) : Option Term := do
  let lifted ← reindex src (a::Γ) t
  let (inferred, abstracted) ← abstractHead Γ a lifted
  if inferred = b then some abstracted else none

theorem exact (src Γ : List Ty) (a b : Ty) (t : Term) (f w : Nat)
    (enough : termFuel t ≤ f) (inside : (a::Γ).length ≤ w) :
    code.eval (input src Γ a b t f w) = Part.some (result (intro src Γ a b t)) := by
  rw [code, Scalar.correct]
  have moved := reposition_exact src Γ a b t f w enough inside
  simp only [introCode, guarded_value, moved]
  cases shifted : reindex src (a::Γ) t with
  | none => simp [result, intro, shifted]
  | some v =>
    have live : Nat.pair 1 (term v) ≠ 0 := Nat.ne_of_gt (Nat.left_le_pair _ _)
    have room : termFuel v ≤ f := moved_size src (a::Γ) t v shifted ▸ enough
    have sent : Scalar.value abstractionArgs (input src Γ a b t f w) =
        P4AbstractionWalk.input Γ a v f := by
      rw [shifted] at moved
      simp [abstractionArgs, ambient, boundTy, size, pairTypes, P4AbstractionWalk.input,
        env, request, first, second, pair_value, comp_value, input, fst, snd]
      change (Scalar.value reposition (input src Γ a b t f w)).unpair.2 = term v
      rw [moved, result, Nat.unpair_pair]
    have expected : Scalar.value (marked goalTy) (input src Γ a b t f w) = got (some b) := by
      simp [marked, goalTy, pairTypes, second, input, pair_value, comp_value, got, fst, snd, lit]
    have test : Scalar.value holds (input src Γ a b t f w) =
        if infer (a::Γ) v = some b then 1 else 0 := by
      have inj : Function.Injective got := by
        intro l r h
        cases l <;> cases r <;> simp only [got] at h
        · rfl
        · have bad := congrArg (fun k : Nat => k.unpair.1) h
          rw [Nat.unpair_pair] at bad
          cases bad
        · have bad := congrArg (fun k : Nat => k.unpair.1) h
          rw [Nat.unpair_pair] at bad
          cases bad
        · exact congrArg some (TypeFieldAST.ast_injective (Nat.pair_eq_pair.mp h).2)
      simp only [holds, comp_value, pair_value, sent, expected, readType_exact Γ a v f room,
        equalFlag_value, show (got (infer (a::Γ) v) = got (some b)) ↔ _ from
          ⟨fun h => inj h, congrArg got⟩]
    simp only [result, live, ite_false, test]
    by_cases h : infer (a::Γ) v = some b
    · obtain ⟨u, found, _⟩ := abstractHead_complete Γ a v b h
      have computed := P4RootApplication.exact Γ a v f room
      rw [P4RootApplication.code, Scalar.correct, Part.some_inj, found] at computed
      have output : Scalar.value abstraction (input src Γ a b t f w) = wire (some (b,u)) := by
        rw [abstraction, comp_value, sent]
        exact computed
      simp [h, intro, shifted, found, shiftTermOut, marked, pair_value, comp_value, second, snd,
        lit, output, wire]
    · cases hAbs : abstractHead Γ a v with
      | none => simp [h, intro, shifted, hAbs]
      | some p =>
        obtain ⟨att,u⟩ := p
        have checked := source_checked Γ a v att u hAbs
        have ne : att ≠ b := by
          intro same
          exact h (same ▸ checked)
        simp [h, intro, shifted, hAbs, ne]

#print axioms exact

open TypedSKProofSearch (project)
open private TermTable lookup recover from D5.S0.Rewriting.TypedSKProofEvidence in
/-- Once the original first-discovery table supplies the premise, run
exactly the original introduction recovery on its actual context. -/
theorem exact_recover_intro (u Γ : List Ty) (table : TermTable) (a b : Ty) (t : Term)
    (found : lookup table (project u (a::Γ), b) = some t) (f w : Nat)
    (enough : termFuel t ≤ f) (inside : (a::Γ).length ≤ w) :
    code.eval (input (project u (a::Γ)) Γ a b t f w) =
      Part.some (result (recover u table ((Γ, .arr a b), .intro))) := by
  rw [exact _ Γ a b t f w enough inside]
  simp [recover, intro, found]

#print axioms exact_recover_intro
end D5.S0.Rewriting.P4IntroAbstraction
