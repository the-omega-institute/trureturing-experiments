import GuardCore
import GuardNormal

set_option autoImplicit false
set_option exponentiation.threshold 4096
set_option maxRecDepth 8192
set_option maxHeartbeats 300000
namespace Roadmap45.FixedGuardCapacity

open Nat.Partrec (Code)
open D5.S0.Rewriting
open P4PreparedEliminationRoot (raw)
open D5.S0.Rewriting.P4Radix.LoadCheck (Hit f idHit flagHit small)
open GuardBounds (cap physical)
open private Scalar Scalar.code Scalar.value fst snd comp pair guarded positive
  from D5.S0.Rewriting.TypedSKRunCode
open private Projection Projection.exact from GuardProjection
open private inputKey check results from Wire
open private expected testClaimFast from ClaimRepair
open private equalFlag equalFlag_value from PairBoundaryCode
open private evaln_pair_at evaln_comp_at cap_split from GuardBounds

attribute [local irreducible] physical expected

private theorem true_on_966 : (Scalar.code positive).evaln cap 966 = some 1 :=
  flagHit (by decide +kernel : 2^2049 ≤ cap) (by change 966 < 2^512; decide +kernel)

private theorem claim_compare_at_cap :
    (Scalar.code (guarded fst equalFlag)).evaln cap (Nat.pair 966 966) = some 1 := by
  let x := Nat.pair 966 966
  have fit : x < cap := by decide +kernel
  have first : (Scalar.code fst).evaln cap x = some 966 := by
    have take := f fit
    change _ = some x.unpair.1 at take
    simpa only [x, Nat.unpair_pair] using take
  have flag := evaln_comp_at _ _ _ _ _ first true_on_966
  have gate := evaln_pair_at Code.id _ x x 1 (idHit fit) flag
  have body : (Scalar.code equalFlag).evaln cap x = some 1 := by
    have read := eq_hit x (by decide +kernel)
    change _ = some (Scalar.value equalFlag x) at read
    simpa only [x, equalFlag_value, ite_true] using read
  have loopResult :=
    (GuardBounds.guarded_prec_one x (Scalar.code equalFlag)
      (by decide +kernel) (by decide +kernel)).trans body
  exact evaln_comp_at _ _ _ _ _ gate loopResult

private theorem read_key : (Scalar.code inputKey).evaln cap physical = some raw := by
  have read : Hit cap inputKey physical :=
    (Projection.exact (p:=inputKey) (by exact Projection.compose Projection.left Projection.left) physical_fits).1
  have value : Scalar.value inputKey physical = raw := by
    simp only [physical, P4PositiveEndpoint.packet, inputKey, comp, fst, Nat.unpair_pair]
  change (Scalar.code inputKey).evaln cap physical = some (Scalar.value inputKey physical) at read
  rwa [value] at read

private theorem read_checker : (Scalar.code (comp snd check)).evaln cap physical = some 966 := by
  have path : Projection (comp snd check) := by
    unfold check results
    repeat' first | apply Projection.left | apply Projection.right | apply Projection.compose
  have read := (Projection.exact path physical_fits).1
  have value : Scalar.value (comp snd check) physical = 966 := by
    simp only [physical, P4PositiveEndpoint.packet, GuardBounds.replayReceipt,
      GuardBounds.checkReceipt, check, results, comp, fst, snd, Nat.unpair_pair]
    decide +kernel
  change _ = some (Scalar.value (comp snd check) physical) at read
  rwa [value] at read

theorem checker_of_claim
    (claim : ClaimRepair.claimFrame.evaln cap raw = some 966) :
    (Scalar.code testClaimFast).evaln cap physical = some 1 := by
  have claimAtKey : (Scalar.code (comp expected inputKey)).evaln cap physical = some 966 :=
    (compose_at (a:=expected) read_key).trans claim
  have packet := evaln_pair_at _ _ _ _ _ claimAtKey read_checker
  unfold testClaimFast
  exact evaln_comp_at _ _ _ _ _ packet claim_compare_at_cap

#print axioms checker_of_claim
end Roadmap45.FixedGuardCapacity
