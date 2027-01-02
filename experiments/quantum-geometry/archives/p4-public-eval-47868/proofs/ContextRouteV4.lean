import EvalLaws
import PostfixV7
import Walk
import Join
import Batteries.Tactic.OpenPrivate

set_option autoImplicit false
namespace Roadmap45.ContextRoute

open D5.S0.Rewriting
open TypedSK (Ty Term)
open TypedSKProofSearch (formulas trace project)
open TypedSKProofEvidence (extract extractTerm)
open TypedSKProofAcceptance (Evidence)
open TypedSKCodec (encodeInput termTokens putTokens)
open TypedSKValueCodec (bitCode)
open TypeFieldSequence (pack)
open P4ProofTermAST (term)
open P4Walk (termFuel shiftTree request)
open P4Reindex (result)
open P4PositiveEndpoint (accelerated endpoint_exact attach full_frame)
open Nat.Partrec (Code)
open private reindex recover replay lookup from D5.S0.Rewriting.TypedSKProofEvidence
open private walk walk_exact map_reindex reindexLeaf context ft sd from Walk
open private shift from Variable
open private Scalar Scalar.value Scalar.code Scalar.correct lit arg fst snd pair comp
  add add_value inc dispatch dispatch_value
  from D5.S0.Rewriting.TypedSKRunCode

private theorem context_bound (Γ : List Ty) : Γ.length ≤ pack Γ := by
  induction Γ with
  | nil => exact Nat.zero_le _
  | cons a Γ ih =>
    have inn := Nat.right_le_pair (TypeFieldAST.ast a) (pack Γ)
    have outer := Nat.add_le_pair 1 (Nat.pair (TypeFieldAST.ast a) (pack Γ))
    change Γ.length + 1 ≤ Nat.pair 1 (Nat.pair (TypeFieldAST.ast a) (pack Γ))
    omega

private theorem step_bound (t : Term) : termFuel t ≤ 2 * term t + 1 := by
  induction t with
  | var i => simp [termFuel]
  | k a b => simp [termFuel]
  | s a b c => simp [termFuel]
  | app f x hf hx =>
    have kids := Nat.add_le_pair (term f) (term x)
    have parent := Nat.add_le_pair 3 (Nat.pair (term f) (term x))
    rw [termFuel, term]
    omega

def source (Γ Δ : List Ty) (t : Term) : Nat :=
  Nat.pair (Nat.pair (pack Γ) (pack Δ)) (term t)

private def prepare : Scalar :=
  pair (pair (pair fst (comp snd fst)) snd) (comp inc (add snd snd))

def restore : Code := .comp shiftTree (Scalar.code prepare)

theorem shift_result (Γ Δ : List Ty) (t : Term) :
    restore.eval (source Γ Δ t) = Part.some (result (reindex Γ Δ t)) := by
  have ready : Scalar.value prepare (source Γ Δ t) =
      request (context Γ Δ (pack Δ)) t (2 * term t + 1) := by
    simp [prepare, source, request, context, pair, fst, snd, comp, inc, add_value, Nat.two_mul]
  have law (i : Nat) :
      Scalar.value reindexLeaf (Nat.pair (context Γ Δ (pack Δ)) i) =
        result (reindex Γ Δ (.var i)) := by
    have actual := P4Reindex.variable_exact Γ Δ i _ (context_bound Δ)
    rw [P4Reindex.shiftVariable, Scalar.correct, Part.some_inj] at actual
    simpa only [reindexLeaf, comp, pair, fst, snd, context, P4Reindex.input,
      Nat.unpair_pair, ft, sd] using actual
  rw [restore, Roadmap45.EvalLaws.composition, Scalar.correct, ready, Part.bind_some, shiftTree, Scalar.correct,
    walk_exact _ _ _ law t _ (step_bound t), map_reindex]

def payload : Code := .comp Postfix.serializer (.comp .right restore)

theorem payload_exact (Γ Δ : List Ty) (t u : Term) (mapped : reindex Γ Δ t = some u) :
    payload.eval (source Γ Δ t) = Part.some (bitCode (putTokens (termTokens u))) := by
  rw [payload, Roadmap45.EvalLaws.composition, Roadmap45.EvalLaws.composition, shift_result, mapped, Part.bind_some, Roadmap45.EvalLaws.secondProjection,
    Part.bind_some, result, Nat.unpair_pair, Postfix.frame_exact]

def paired : Code := .pair .left (.comp payload .right)
def serialized : Code := .comp accelerated paired
def input (Γ : List Ty) (goal : Ty) (t : Term) : Nat :=
  Nat.pair (TypedSKGoalCodec.encode Γ goal) (source (project (formulas Γ goal) Γ) Γ t)

private theorem usePayload (receive send : Code) (x y payloadWord out : Nat)
    (produced : send.eval (Nat.pair x y) = Part.some payloadWord)
    (checked : receive.eval (Nat.pair x payloadWord) = Part.some out) :
    (Code.comp receive (.pair .left send)).eval (Nat.pair x y) = Part.some out := by
  rw [Roadmap45.EvalLaws.composition, Roadmap45.EvalLaws.pairing, Roadmap45.EvalLaws.firstProjection, Nat.unpair_pair, produced, Part.bind_some, Part.map_some,
    Part.bind_some, checked]

theorem exact_wire (Γ : List Ty) (goal : Ty) (canonical raw : Term) (e : Evidence)
    (mapped : reindex (project (formulas Γ goal) Γ) Γ canonical = some raw)
    (found : extract Γ goal = some (raw,e)) :
    serialized.eval (input Γ goal canonical) =
      Part.some (TypedSKProofWire.encode Γ goal raw e) := by
  let ctx := project (formulas Γ goal) Γ
  have route : (.comp payload .right : Code).eval (input Γ goal canonical) =
      Part.some (bitCode (putTokens (termTokens raw))) := by
    rw [Roadmap45.EvalLaws.composition, Roadmap45.EvalLaws.secondProjection, input, Nat.unpair_pair, Part.bind_some]
    exact payload_exact ctx Γ canonical raw mapped
  have checked : accelerated.eval (Nat.pair (TypedSKGoalCodec.encode Γ goal)
      (bitCode (putTokens (termTokens raw)))) = Part.some (TypedSKProofWire.encode Γ goal raw e) :=
    (endpoint_exact Γ goal raw e found).2
  exact usePayload accelerated (.comp payload .right) _ _ _ _ route checked

#print axioms shift_result
#print axioms payload_exact
#print axioms exact_wire
end Roadmap45.ContextRoute
