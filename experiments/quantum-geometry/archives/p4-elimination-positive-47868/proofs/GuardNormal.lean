import GuardProjection
import BoundedBranch

set_option autoImplicit false
set_option exponentiation.threshold 4096
set_option maxRecDepth 8192
set_option maxHeartbeats 300000
namespace Roadmap45.FixedGuardCapacity

open Nat.Partrec (Code)
open D5.S0.Rewriting (P4PositiveEndpoint.packet)
open D5.S0.Rewriting.P4Radix.LoadCheck (B Hit both chain f i constHit)
open GuardBounds (cap physical)
open private Scalar Scalar.code Scalar.value fst snd lit inc comp pair choose
  from D5.S0.Rewriting.TypedSKRunCode
open private Projection Projection.exact from GuardProjection
open private testNormal D5.S0.Rewriting.P4PositiveEndpoint.normalize results from Wire
open private equalFlag equalFlag_value from PairBoundaryCode

attribute [local irreducible] physical

theorem eq_hit (x : Nat) (small : x + 1 < 2^512) : Hit cap equalFlag x := by
  have enough : IndexedWindow.Bounded.enough cap := (by decide +kernel : 2^2049 ≤ cap)
  have narrow : B 512 x := Nat.lt_of_succ_lt small
  have input : B 1024 x := D5.S0.Rewriting.P4Radix.LoadCheck.grow narrow (by decide)
  have afterInc : B 1024 (x + 1) := D5.S0.Rewriting.P4Radix.LoadCheck.grow small (by decide)
  have flagWidth : B 512 (Scalar.value (comp fst inc) x) :=
    (Nat.unpair_left_le (x+1)).trans_lt small
  exact IndexedWindow.Bounded.tinyChoice enough input
    (chain (i (IndexedWindow.Bounded.big enough input)) (f (IndexedWindow.Bounded.big enough afterInc)))
    flagWidth 1 0 le_rfl (by decide)

private theorem normal_tag :
    Scalar.value (comp fst (comp snd D5.S0.Rewriting.P4PositiveEndpoint.normalize)) physical = 5 := by
  simp only [physical, GuardBounds.replayReceipt, GuardBounds.normReceipt,
    D5.S0.Rewriting.P4PositiveEndpoint.packet, D5.S0.Rewriting.P4PositiveEndpoint.normalize, results, comp, fst, snd, Nat.unpair_pair]

theorem testNormal_at_cap : (Scalar.code testNormal).evaln cap physical = some 1 := by
  have path : Projection (comp fst (comp snd D5.S0.Rewriting.P4PositiveEndpoint.normalize)) := by
    unfold D5.S0.Rewriting.P4PositiveEndpoint.normalize results
    repeat' first | apply Projection.left | apply Projection.right | apply Projection.compose
  have fromPacket := (Projection.exact path physical_fits).1
  have litFive : Hit cap (lit 5) physical := constHit physical_fits (by decide +kernel)
  have argument := both fromPacket litFive
  have value : Scalar.value (pair (comp fst (comp snd D5.S0.Rewriting.P4PositiveEndpoint.normalize)) (lit 5)) physical =
      Nat.pair 5 5 := by simp only [pair, normal_tag, lit]
  have compares := eq_hit (Nat.pair 5 5) (by decide +kernel)
  have yes : Hit cap testNormal physical := by
    apply chain argument
    rw [value]
    exact compares
  change (Scalar.code testNormal).evaln cap physical = some (Scalar.value testNormal physical) at yes
  have expected : Scalar.value testNormal physical = 1 := by
    change Scalar.value equalFlag (Scalar.value (pair (comp fst (comp snd D5.S0.Rewriting.P4PositiveEndpoint.normalize)) (lit 5)) physical) = 1
    simp only [value, equalFlag_value, ite_true]
  rw [expected] at yes
  exact yes

#print axioms eq_hit
#print axioms testNormal_at_cap
end Roadmap45.FixedGuardCapacity
