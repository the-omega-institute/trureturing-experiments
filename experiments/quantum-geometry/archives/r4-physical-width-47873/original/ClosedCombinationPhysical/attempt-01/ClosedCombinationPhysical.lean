import OriginalRequestTime
import ClosedCombinationN2

set_option autoImplicit false
set_option exponentiation.threshold 0

namespace Roadmap45.ClosedCombinationPhysical

open D5.S0.Computability.WordNetwork
open D5.S3.Quantum.Algebra.AffineWalsh
open TypedSKSixStateAcceptance (initial pack table)
open private request from ClosedCombinationN2

set_option maxRecDepth 4096 in
private theorem input_width : 2600 < (pack request).size ∧ (pack request).size ≤ 2601 := by
  exact ⟨Nat.lt_size.mpr (by decide +kernel), Nat.size_le.mpr (by decide +kernel)⟩

private theorem load_lower : 2 ^ (2 ^ (2600 : Nat)) ≤ 2 ^ pack request :=
  Nat.pow_le_pow_right (by decide) (Nat.lt_size.mp input_width.1)

/-- Exact request from the original closed combination. No budget in the
stated interval can halt either actual runner. The same bound applies to
complete physical tapes of every continuing prefix and every actual halt. -/
theorem closed_combination_physical :
    (∀ fuel ≤ 7 * 2 ^ (2 ^ (2600 : Nat)),
      run table fuel (initial request) = none ∧
        CircuitTick.circuitRun fuel (initial request) = none) ∧
    (∀ n last, Advances table n (initial request) last →
      3004 * 2 ^ (2 ^ (2600 : Nat)) < last.tape.size) ∧
    (∀ n b out, run table n (initial request) = some (.inr (b,out)) ∨
      CircuitTick.circuitRun n (initial request) = some (.inr (b,out)) →
      3004 * 2 ^ (2 ^ (2600 : Nat)) < out.size) := by
  have scans := Nat.mul_le_mul_left 7 load_lower
  have cells := Nat.mul_le_mul_left 3004 load_lower
  have full := OriginalRequestCapacity.complete_tapes_lower request
  exact ⟨fun _ short => OriginalRequestTime.early_budget request _ (short.trans scans),
    fun _ _ walk => cells.trans_lt (full.1 _ _ walk),
    fun _ _ _ stop => cells.trans_lt (full.2 _ _ _ stop)⟩

#print axioms input_width
#print axioms closed_combination_physical

end Roadmap45.ClosedCombinationPhysical
