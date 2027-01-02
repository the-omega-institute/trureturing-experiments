import ContextBuildBudget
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

theorem carrier (body : Scalar) (x : Nat) (fit : x < cap) (bound : B 512 (Scalar.value fst x)) (one : Scalar.value (comp positive fst) x = 1) (outer : Nat.pair x 1 < cap) (inner : Nat.pair x 0 < cap - 1) :
    (Scalar.code (guarded fst body)).evaln cap x = (Scalar.code body).evaln cap x := by
  have flag := chain (f fit) (flagHit (by decide +kernel : 2^2049 ≤ cap) bound)
  rw [Hit, one] at flag
  have gate : (Code.comp (Scalar.code positive) .left).evaln cap x = some 1 := flag
  have keep := evaln_pair_at _ _ _ _ _ (id_at _ fit) gate
  change (Code.comp (Code.prec .zero (.comp (Scalar.code body) .left))
    (.pair .id (.comp (Scalar.code positive) .left))).evaln cap x = _
  rw [P4Radix.Checker.Wide.evaln_comp_frame, keep, Option.bind_some]
  exact GuardBounds.guarded_prec_one _ _ outer inner

open private initial iteration final afterTwo from ContextBuildBudget
open private buildFast catFast cat_fast_exact stepFast from FastContextJoin
open private evaln_pair_at evaln_comp_at right_at from GuardBounds
open TypedSKCodec (contextTokens termTokens putTokens)
open TypedSKValueCodec (bitCode)
open P4PreparedEliminationRoot (root)
open GuardBounds (subject reportArg)

theorem residue_at : (Scalar.code residual).evaln cap claimInput = some residue := by
  have full : claimInput < cap := by decide +kernel
  have seed : Hit cap (pair (pair fst (lit (bitCode (putTokens (contextTokens []))))) snd)
      claimInput := both (both (f full) (constHit full (by decide +kernel))) (s full)
  have args : Scalar.value (pair (pair fst (lit (bitCode (putTokens (contextTokens []))))) snd)
      claimInput = Nat.pair initial 75 := by decide +kernel
  have run := chain seed (by rw [args]; exact iteration)
  have output : Scalar.value residual claimInput = final := by
    change Scalar.value (comp (repeatStep stepFast) (pair (pair fst (lit (bitCode (putTokens (contextTokens []))))) snd)) claimInput = final
    simp only [comp, args, repeatStep, Nat.unpair_pair]
    exact afterTwo 73
  change Hit cap residual claimInput at run
  rw [Hit, output] at run
  exact run

theorem context_at : FastContextJoin.context.evaln cap raw = some contextFrame := by
  have eq : raw = Nat.pair 75 raw.unpair.2 := by decide +kernel
  have left : Code.left.evaln cap raw = some 75 := by
    rw [eq]
    exact left_at _ _ (by decide +kernel : Nat.pair 75 raw.unpair.2 < cap)
  have gate := carrier buildFast contextBuildInput (by decide +kernel) (by unfold B; decide +kernel)
    (by decide +kernel) (by decide +kernel) (by decide +kernel)
  rw [ContextBuild.buildAtCap, show contextBuildInput = Nat.pair orderedStack 75 by decide +kernel] at gate
  exact evaln_comp_at _ _ _ _ _ (evaln_pair_at _ _ _ _ _ readerAtCap left) gate


#print axioms residue_at
#print axioms context_at
end Roadmap45.ReportRoute
