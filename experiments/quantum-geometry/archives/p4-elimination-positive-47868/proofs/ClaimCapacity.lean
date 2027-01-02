import RemainingCalls
import ContextPop
import Batteries.Tactic.OpenPrivate

set_option autoImplicit false
set_option exponentiation.threshold 4096

namespace Roadmap45.ReportRoute

open D5.S0.Rewriting
open Nat.Partrec (Code)
open P4Radix.LoadCheck (B Hit f s chain both constHit bound grow idHit flagHit)
open P4PreparedEliminationRoot (raw Γ A)
open GuardBounds (cap)
open PositiveFrontCapacity (orderedStack contextFrame readerAtCap)
open private Scalar Scalar.code Scalar.value fst snd lit comp pair guarded positive
  from D5.S0.Rewriting.TypedSKRunCode
open private candidate from BoundedOrderedFields
open private residual expected from ClaimRepair
open private pop pile from Context
open private evaln_comp_at evaln_pair_at left_at from GuardBounds
open private id_at from LoadedCap

def claimInput := Nat.pair orderedStack 75
def residue := Nat.pair (pile [A]) contextFrame

private theorem packed_claim :
    (Scalar.code (pair candidate fst)).evaln cap raw = some claimInput := by
  have left : (Scalar.code fst).evaln cap raw = some 75 := by
    have eq : raw.unpair.1 = 75 := by decide +kernel
    have read : Code.left.evaln cap raw = some raw.unpair.1 := by
      conv_lhs => rw [← Nat.pair_unpair raw]
      exact left_at _ _ (by decide +kernel : Nat.pair raw.unpair.1 raw.unpair.2 < cap)
    exact read.trans (congrArg some eq)
  exact evaln_pair_at _ _ _ _ _ readerAtCap left

private theorem finish_at :
    (Scalar.code (pair (lit 5) (comp fst pop))).evaln cap residue = some 966 := by
  have fit : residue < cap := by decide +kernel
  have first : B 128 (Scalar.value fst residue) := by unfold B; decide +kernel
  have back : Hit cap pop residue :=
    chain (f fit) (ContextBuild.fastHit (by decide +kernel : 2^4095 ≤ cap) first)
  have popped : Scalar.value pop residue < cap := by
    simp only [pop, comp, P4PairPredecessor.fast_value, fst, residue, Nat.unpair_pair]
    decide +kernel
  have hit := both (constHit (n:=5) fit (by decide +kernel)) (chain back (f popped))
  have expected : Scalar.value (pair (lit 5) (comp fst pop)) residue = 966 := by
    simp only [pair, lit, comp, pop, P4PairPredecessor.fast_value, fst, residue, Nat.unpair_pair]
    decide +kernel
  rw [Hit, expected] at hit
  exact hit

private theorem carrier (body : Scalar) :
    (Scalar.code (guarded fst body)).evaln cap claimInput = (Scalar.code body).evaln cap claimInput := by
  have fit : claimInput < cap := by decide +kernel
  have bound : B 512 (Scalar.value fst claimInput) := by unfold B; decide +kernel
  have flag := chain (f fit) (flagHit (by decide +kernel : 2^2049 ≤ cap) bound)
  have one : Scalar.value (comp positive fst) claimInput = 1 := by
    simp only [comp, fst, positive, claimInput, Nat.unpair_pair]
    decide +kernel
  rw [Hit, one] at flag
  have gate : (Code.comp (Scalar.code positive) .left).evaln cap claimInput = some 1 := flag
  have keep := evaln_pair_at _ _ _ _ _ (id_at _ fit) gate
  change (Code.comp (Code.prec .zero (.comp (Scalar.code body) .left))
    (.pair .id (.comp (Scalar.code positive) .left))).evaln cap claimInput = _
  rw [P4Radix.Checker.Wide.evaln_comp_frame, keep, Option.bind_some]
  exact GuardBounds.guarded_prec_one _ _ (by decide +kernel) (by decide +kernel)

theorem claim_at_cap
    (traverse : (Scalar.code residual).evaln cap claimInput = some residue) :
    ClaimRepair.claimFrame.evaln cap raw = some 966 := by
  have answer : (Scalar.code (comp (pair (lit 5) (comp fst pop)) residual)).evaln cap claimInput = some 966 :=
    evaln_comp_at _ _ _ _ _ traverse finish_at
  have gate := carrier (comp (pair (lit 5) (comp fst pop)) residual)
  rw [answer] at gate
  exact evaln_comp_at _ _ _ _ _ packed_claim gate

#print axioms claim_at_cap
end Roadmap45.ReportRoute
