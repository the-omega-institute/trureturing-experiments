import TermContextV2
import TermPayloadV2
import Batteries.Tactic.OpenPrivate

set_option autoImplicit false
set_option maxRecDepth 8192
set_option exponentiation.threshold 4096

namespace Roadmap45.ReportRoute

open D5.S0.Rewriting
open Nat.Partrec (Code)
open P4Radix.LoadCheck (B Hit f s chain both constHit bound grow widen idHit flagHit)
open P4PreparedEliminationRoot (raw Γ A)
open GuardBounds (cap)
open PositiveFrontCapacity (orderedStack contextFrame contextBuildInput readerAtCap)
open private Scalar Scalar.code Scalar.value fst snd lit comp pair guarded positive repeatStep
  from D5.S0.Rewriting.TypedSKRunCode
open private candidate from BoundedOrderedFields
open private residual expected from ClaimRepair
open private pop pile from Context
open private evaln_comp_at evaln_pair_at left_at from GuardBounds
open private id_at from LoadedCap

open private buildFast catFast cat_fast_exact stepFast from FastContextJoin
open private evaln_pair_at evaln_comp_at right_at from GuardBounds
open TypedSKCodec (contextTokens termTokens putTokens)
open TypedSKValueCodec (bitCode)
open P4PreparedEliminationRoot (root)
open GuardBounds (subject reportArg)

open private packets_append from TypeFieldAST

def material := Nat.pair contextFrame termFrame

private theorem cat_frame (a b : TypedSKCodec.Bits) (fit : (a ++ b).length ≤ 64) :
    (Scalar.code catFast).evaln cap (Nat.pair (bitCode a) (bitCode b)) = some (bitCode (a ++ b)) := by
  have hit : Hit cap catFast (Nat.pair (bitCode a) (bitCode b)) :=
    widen (ContextBuild.appendHit a b fit) (by decide +kernel)
  exact hit.trans (congrArg some (cat_fast_exact a b))

theorem cat_at_material : (Scalar.code catFast).evaln cap material = some subject := by
  have eq : contextFrame = bitCode (putTokens (contextTokens Γ)) := by decide +kernel
  have fit : (putTokens (contextTokens Γ) ++ putTokens (termTokens root)).length ≤ 64 := by decide +kernel
  unfold material termFrame
  rw [eq, cat_frame _ _ fit]
  rw [GuardBounds.subject, TypedSKCodec.encodeInput, packets_append]

#print axioms cat_at_material
end Roadmap45.ReportRoute
