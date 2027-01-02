import OriginalRequestTime
import ClosedCombinationN2

set_option autoImplicit false

namespace Roadmap45.ClosedCombinationPhysical

open D5.S0.Computability.WordNetwork
open D5.S3.Quantum.Algebra.AffineWalsh
open TypedSKSixStateAcceptance (pack table)
open private request from ClosedCombinationN2

private abbrev closedRequest := _root_.request

set_option maxRecDepth 4096 in
set_option exponentiation.threshold 4096 in
private theorem input_width : 2600 < (pack closedRequest).size ∧
    (pack closedRequest).size ≤ 2601 := by
  exact ⟨Nat.lt_size.mpr (by decide +kernel), Nat.size_le.mpr (by decide +kernel)⟩

/-- The same closed combination supplies the operating bounds without
evaluating the large natural powers or materializing its initial tape. -/
theorem closed_combination_physical (bits : Nat) (within : bits ≤ 2600) :
    (∀ fuel ≤ 7 * 2 ^ (2 ^ bits),
      run table fuel (TypedSKSixStateAcceptance.initial closedRequest) = none ∧
        CircuitTick.circuitRun fuel (TypedSKSixStateAcceptance.initial closedRequest) = none) ∧
    (∀ n last, Advances table n (TypedSKSixStateAcceptance.initial closedRequest) last →
      3004 * 2 ^ (2 ^ bits) < last.tape.size) ∧
    (∀ n b out,
      run table n (TypedSKSixStateAcceptance.initial closedRequest) = some (.inr (b,out)) ∨
      CircuitTick.circuitRun n (TypedSKSixStateAcceptance.initial closedRequest) =
        some (.inr (b,out)) →
      3004 * 2 ^ (2 ^ bits) < out.size) := by
  have bound : 2 ^ bits ≤ pack closedRequest := Nat.lt_size.mp (within.trans_lt input_width.1)
  have more : 2 ^ (2 ^ bits) ≤ 2 ^ pack closedRequest :=
    Nat.pow_le_pow_right (by decide) bound
  have scans := Nat.mul_le_mul_left 7 more
  have cells := Nat.mul_le_mul_left 3004 more
  have full := OriginalRequestCapacity.complete_tapes_lower closedRequest
  exact ⟨fun _ short => OriginalRequestTime.early_budget closedRequest _ (short.trans scans),
    fun _ _ walk => cells.trans_lt (full.1 _ _ walk),
    fun _ _ _ stop => cells.trans_lt (full.2 _ _ _ stop)⟩

#print axioms input_width
#print axioms closed_combination_physical

end Roadmap45.ClosedCombinationPhysical
