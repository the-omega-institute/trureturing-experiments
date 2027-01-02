import IntroAbstraction
import ProofTermIngress

set_option autoImplicit false
namespace D5.S0.Rewriting.P4RawIntroduction

open TypedSK (Ty Term)
open Nat.Partrec (Code)
open TypedSKGoalCodec (encode)
open TypeFieldAST (ast)
open TypeFieldSequence (pack)
open P4ProofTermAST (term)
open P4Reindex (result)
open private intro introCode from IntroAbstraction
open private comp_value from CheckedCompact
open private hyp from ProofTermAST
open private first second marked from HeadMerge
open private pair_value from AbstractWalk
open private guarded_value from HeadFast
open private cons from TypeFieldSequence
open private Scalar Scalar.value Scalar.code Scalar.correct fst snd comp pair lit inc guarded
  comp_eval pair_eval left_eval from D5.S0.Rewriting.TypedSKRunCode

private def goal : Scalar := first (second fst)
private def goalTag : Scalar := first goal
private def ambient : Scalar := second (second fst)
private def domain : Scalar := first (second goal)
private def codomain : Scalar := second (second goal)
private def extended : Scalar := marked (pair domain ambient)
private def bound : Scalar := comp inc snd
private def concept : Scalar := pair codomain (pair extended bound)
private def premise : Scalar := comp hyp concept
private def introArgs : Scalar :=
  pair (pair extended (pair ambient (pair domain codomain)))
    (pair (second premise) (pair (lit 1) bound))
private def prepared : Scalar := guarded goalTag (guarded premise (comp introCode introArgs))

/-- Try one introduction whose premise is an actual hypothesis. A zero
result only leaves the request for further proof search. -/
def code : Code := .comp (Scalar.code prepared) (.pair TypeFieldSequenceShell.reader .left)

theorem source_exact (Γ : List Ty) (g : Ty) :
    code.eval (encode Γ g) =
      Part.some (match g with
        | .atom _ => 0
        | .arr a b =>
          if b ∈ a::Γ then result (intro (a::Γ) Γ a b (.var ((a::Γ).idxOf b))) else 0) := by
  let size := (encode Γ g).unpair.1
  rw [code, comp_eval, pair_eval, TypeFieldSequenceShell.reader_goal, left_eval,
    Part.bind_some, Part.map_some, Part.bind_some, Scalar.correct]
  change Part.some (Scalar.value prepared (Nat.pair (pack (g::Γ)) size)) = _
  cases g with
  | atom i =>
    simp [prepared, guarded_value, goalTag, goal, first, second, comp_value, fst, snd, pack,
      cons, ast]
  | arr a b =>
    have view : Scalar.value goalTag (Nat.pair (pack (Ty.arr a b::Γ)) size) = 1 := by
      simp [goalTag, goal, first, second, comp_value, fst, snd, pack, cons, ast]
    have room : (a::Γ).length ≤ size+1 := by
      exact Nat.add_le_add_right (P4RootAddress.raw_loop_bounds Γ (.arr a b)).1 1
    have p : Scalar.value premise (Nat.pair (pack (Ty.arr a b::Γ)) size) =
        if b ∈ a::Γ then Nat.pair 1 (term (.var ((a::Γ).idxOf b))) else 0 := by
      have fact := P4ProofTermAST.hypothesis_exact (a::Γ) b (size+1) room
      rw [P4ProofTermAST.hypothesis, Scalar.correct, Part.some_inj] at fact
      rw [premise, comp_value]
      have operand : Scalar.value concept (Nat.pair (pack (Ty.arr a b::Γ)) size) =
          Nat.pair (ast b) (Nat.pair (pack (a::Γ)) (size+1)) := by
        simp [concept, codomain, domain, goal, ambient, extended, marked, bound, first,
          second, comp_value, pair_value, fst, snd, pack, cons, ast, inc, lit, Nat.succ_eq_add_one]
      rw [operand]
      exact fact
    simp only [prepared, guarded_value, view, Nat.one_ne_zero, ite_false, p]
    by_cases hit : b ∈ a::Γ
    · have hitP : Nat.pair 1 (term (.var ((a::Γ).idxOf b))) ≠ 0 :=
        Nat.ne_of_gt (Nat.left_le_pair _ _)
      simp only [hit, ite_true, hitP, ite_false, comp_value]
      have ordered : Scalar.value introArgs (Nat.pair (pack (Ty.arr a b::Γ)) size) =
          P4IntroAbstraction.input (a::Γ) Γ a b (.var ((a::Γ).idxOf b)) 1 (size+1) := by
        have present := p
        rw [ite_eq_left hit] at present
        have hterm : Scalar.value (second premise) (Nat.pair (pack (Ty.arr a b::Γ)) size) =
            term (.var ((a::Γ).idxOf b)) := by
          rw [second, comp_value, present]
          simp [snd]
        simp [introArgs, P4IntroAbstraction.input, extended, marked, ambient, domain, codomain,
          bound, goal, pair_value, comp_value, first, second, fst, snd, ast, pack, cons, inc,
          lit, Nat.succ_eq_add_one]
        change (Scalar.value premise (Nat.pair (pack (Ty.arr a b::Γ)) size)).unpair.2 = _
        rw [present, Nat.unpair_pair]
      rw [ordered]
      have fixed := P4IntroAbstraction.exact (a::Γ) Γ a b (.var ((a::Γ).idxOf b)) 1 (size+1)
        (Nat.le_refl _) room
      rw [P4IntroAbstraction.code, Scalar.correct] at fixed
      exact fixed
    · simp [hit]

#print axioms source_exact
end D5.S0.Rewriting.P4RawIntroduction
