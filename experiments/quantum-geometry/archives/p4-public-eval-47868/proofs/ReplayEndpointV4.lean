import EvalLaws
import ReplayRoot

set_option autoImplicit false

namespace Roadmap45.TermTable

open D5.S0.Rewriting
open TypedSK (Ty Term)
open TypedSKProofSearch (Entry State formulas trace project)
open TypedSKProofEvidence (extract)
open TypedSKProofAcceptance (Evidence)
open P4Reindex (result)
open Nat.Partrec (Code)
open private replay reindex lookup from D5.S0.Rewriting.TypedSKProofEvidence

def endpointInput (Γ : List Ty) (a : Ty) (es : List Entry) : Nat :=
  let u := formulas Γ a
  let ctx := project u Γ
  Nat.pair (Nat.pair (queue u es) (key (ctx, a)))
    (Nat.pair (TypedSKGoalCodec.encode Γ a)
      (Nat.pair (TypeFieldSequence.pack ctx) (TypeFieldSequence.pack Γ)))

private def selectRoot : Code := .comp rootCode .left

private def assemble : Code :=
  .pair (.comp .left (.comp .right .left))
    (.pair (.comp .right (.comp .right .left)) .right)

private def sendRoot : Code :=
  .comp ContextRoute.serialized
    (.comp assemble (.pair .left (.comp .right .right)))

/-- Only an actual found row can enter the positive endpoint. The term field
is supplied by the prepared discovery table, with its success tag checked. -/
def endpoint : Code :=
  .comp (.prec .zero (.comp sendRoot .left))
    (.pair (.pair Code.id selectRoot) (Code.comp .left selectRoot))

private theorem selected (Γ : List Ty) (a : Ty) (es : List Entry) :
    selectRoot.eval (endpointInput Γ a es) =
      Part.some (result ((replay (formulas Γ a) es).bind
        (fun table => lookup table (project (formulas Γ a) Γ,a)))) := by
  rw [selectRoot, Roadmap45.EvalLaws.composition, endpointInput, Roadmap45.EvalLaws.firstProjection, Nat.unpair_pair, Part.bind_some,
    root_exact]

private theorem sent (Γ : List Ty) (a : Ty) (es : List Entry) (t : Term) :
    sendRoot.eval (Nat.pair (endpointInput Γ a es) (result (some t))) =
      ContextRoute.serialized.eval (ContextRoute.input Γ a t) := by
  rw [sendRoot, Roadmap45.EvalLaws.composition]
  have h : (Code.comp assemble (.pair .left (.comp .right .right))).eval
      (Nat.pair (endpointInput Γ a es) (result (some t))) =
        Part.some (ContextRoute.input Γ a t) := by
    simp only [Roadmap45.EvalLaws.composition, Roadmap45.EvalLaws.pairing, Roadmap45.EvalLaws.firstProjection, Roadmap45.EvalLaws.secondProjection, Part.bind_some, Part.map_some,
      endpointInput, assemble, ContextRoute.input, ContextRoute.source, result, Nat.unpair_pair]
  rw [h, Part.bind_some]

private theorem select_step (pick send : Code) (n : Nat) (r : Option Term)
    (h : pick.eval n = Part.some (result r)) :
    (.comp (.prec .zero (.comp send .left))
      (.pair (.pair Code.id pick) (.comp .left pick)) : Code).eval n =
        if r.isSome then send.eval (Nat.pair n (result r)) else Part.some 0 := by
  rw [Roadmap45.EvalLaws.composition, Roadmap45.EvalLaws.pairing, Roadmap45.EvalLaws.pairing, Code.eval_id, h, Roadmap45.EvalLaws.composition, h, Part.bind_some,
    Part.map_some, Part.bind_some, Part.bind_some, Roadmap45.EvalLaws.firstProjection, Part.map_some, Part.bind_some]
  cases r with
  | none => rw [result, show (0 : Nat).unpair.1 = 0 from rfl, Code.eval_prec_zero]; rfl
  | some t =>
    simp only [result, Nat.unpair_pair, Option.isSome_some, ite_true]
    rw [Code.eval_prec_succ, Code.eval_prec_zero]
    rw [show Code.zero.eval (Nat.pair n (Nat.pair 1 (P4ProofTermAST.term t))) = Part.some 0 from rfl]
    rw [Part.bind_eq_bind, Part.bind_some, Roadmap45.EvalLaws.composition, Roadmap45.EvalLaws.firstProjection, Nat.unpair_pair, Part.bind_some]

theorem endpoint_exact (Γ : List Ty) (a : Ty) (es : List Entry)
    (table : Table) (t raw : Term) (e : Evidence)
    (computed : replay (formulas Γ a) es = some table)
    (present : lookup table (project (formulas Γ a) Γ,a) = some t)
    (mapped : reindex (project (formulas Γ a) Γ) Γ t = some raw)
    (found : extract Γ a = some (raw,e)) :
    endpoint.eval (endpointInput Γ a es) =
      Part.some (TypedSKProofWire.encode Γ a raw e) := by
  have h := selected Γ a es
  rw [computed, Option.bind_some, present] at h
  rw [endpoint, select_step selectRoot sendRoot _ (some t) h]
  simp only [Option.isSome_some, ite_true]
  rw [sent]
  exact ContextRoute.exact_wire Γ a t raw e mapped found

theorem missing_root (Γ : List Ty) (a : Ty) (es : List Entry)
    (h : ((replay (formulas Γ a) es).bind
      (fun table => lookup table (project (formulas Γ a) Γ,a))) = none) :
    endpoint.eval (endpointInput Γ a es) = Part.some 0 := by
  have picked := selected Γ a es
  rw [h] at picked
  rw [endpoint, select_step selectRoot sendRoot _ none picked]
  rfl

#print axioms endpoint_exact
#print axioms missing_root

end Roadmap45.TermTable
