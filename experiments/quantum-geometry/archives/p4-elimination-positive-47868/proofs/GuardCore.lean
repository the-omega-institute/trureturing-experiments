import GuardProjection

set_option autoImplicit false
set_option exponentiation.threshold 4096
set_option maxRecDepth 8192
set_option maxHeartbeats 350000
namespace Roadmap45.FixedGuardCapacity

open Nat.Partrec (Code)
open D5.S0.Rewriting.P4Radix.LoadCheck (f s flagHit small idHit)
open GuardBounds (cap physical)
open private Scalar Scalar.code Scalar.value fst snd comp guarded positive
  from D5.S0.Rewriting.TypedSKRunCode
open private afterCheck prepared compact inflate from GuardedWire
open private testNormal from Wire
open private testClaimFast from ClaimRepair
open private emitFast from FastWireStrip
open private evaln_comp_at evaln_pair_at cap_split from GuardBounds

attribute [local irreducible] testClaimFast testNormal emitFast physical

private theorem positive_hit : (Scalar.code positive).evaln cap 1 = some 1 := by
  exact flagHit (by decide +kernel : 2^2049 ≤ cap)
    (small (by decide) (by decide : 1 ≤ 1))

theorem guarded_at {flag body : Scalar} {x : Nat}
    (h : (Scalar.code flag).evaln cap x = some 1)
    (resume : (Code.prec .zero (.comp (Scalar.code body) .left)).evaln cap (Nat.pair x 1) =
      (Scalar.code body).evaln cap x) :
    (Scalar.code (guarded flag body)).evaln cap x = (Scalar.code body).evaln cap x := by
  have fit : x < cap := Code.evaln_bound (show 1 ∈ (Scalar.code flag).evaln cap x from h)
  have allowed : x ≤ cap - 1 := by omega
  have yes := evaln_comp_at _ _ _ _ _ h positive_hit
  have gate := evaln_pair_at Code.id _ x x 1 (idHit fit) yes
  change (Code.comp (.prec .zero (.comp (Scalar.code body) .left))
    (.pair Code.id (.comp (Scalar.code positive) (Scalar.code flag)))).evaln cap x = _
  conv_lhs => rw [← cap_split, Code.evaln.eq_7]
  simp only [allowed, guard, ite_true, pure_bind, cap_split, gate, Option.bind_eq_bind, Option.bind_some, resume]

theorem compose_at {a b : Scalar} {x y : Nat}
    (take : (Scalar.code b).evaln cap x = some y) :
    (Scalar.code (comp a b)).evaln cap x = (Scalar.code a).evaln cap y := by
  have fit : x < cap := Code.evaln_bound (show y ∈ (Scalar.code b).evaln cap x from take)
  have allowed : x ≤ cap - 1 := by omega
  change (Code.comp (Scalar.code a) (Scalar.code b)).evaln cap x = _
  conv_lhs => rw [← cap_split, Code.evaln.eq_7]
  simp only [allowed, guard, ite_true, pure_bind, cap_split, take, Option.bind_eq_bind, Option.bind_some]

#print axioms guarded_at
#print axioms compose_at
end Roadmap45.FixedGuardCapacity
