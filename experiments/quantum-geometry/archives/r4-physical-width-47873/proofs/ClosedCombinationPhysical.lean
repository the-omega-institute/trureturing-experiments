import OriginalRequestTime
import ClosedInputAlias

set_option autoImplicit false

namespace Roadmap45.ClosedCombinationPhysical

open D5.S0.Computability.WordNetwork
open D5.S3.Quantum.Algebra.AffineWalsh
open TypedSKSixStateAcceptance (Request pack table)

set_option maxRecDepth 4096 in
set_option exponentiation.threshold 4096 in
private theorem input_width : 2600 < (pack closedOriginal).size ∧
    (pack closedOriginal).size ≤ 2601 := by
  exact ⟨Nat.lt_size.mpr (by decide +kernel), Nat.size_le.mpr (by decide +kernel)⟩

attribute [local irreducible] pack closedOriginal

private def PhysicalCertificate (r : Request) (bits : Nat) : Prop :=
    (∀ fuel ≤ 7 * 2 ^ (2 ^ bits),
      run table fuel (TypedSKSixStateAcceptance.initial r) = none ∧
        CircuitTick.circuitRun fuel (TypedSKSixStateAcceptance.initial r) = none) ∧
    (∀ n last, Advances table n (TypedSKSixStateAcceptance.initial r) last →
      3004 * 2 ^ (2 ^ bits) < last.tape.size) ∧
    (∀ n b out,
      run table n (TypedSKSixStateAcceptance.initial r) = some (.inr (b,out)) ∨
      CircuitTick.circuitRun n (TypedSKSixStateAcceptance.initial r) =
        some (.inr (b,out)) →
      3004 * 2 ^ (2 ^ bits) < out.size)

private theorem original_physical (r : Request) (bits : Nat) (low : bits < (pack r).size) :
    PhysicalCertificate r bits := by
  have bound : 2 ^ bits ≤ pack r := Nat.lt_size.mp low
  have more : 2 ^ (2 ^ bits) ≤ 2 ^ pack r := Nat.pow_le_pow_right (by decide) bound
  have scans := Nat.mul_le_mul_left 7 more
  have cells := Nat.mul_le_mul_left 3004 more
  have full := OriginalRequestCapacity.complete_tapes_lower r
  exact ⟨fun _ short => OriginalRequestTime.early_budget r _ (short.trans scans),
    fun _ _ walk => cells.trans_lt (full.1 _ _ walk),
    fun _ _ _ stop => cells.trans_lt (full.2 _ _ _ stop)⟩

theorem closed_combination_physical (bits : Nat) (within : bits ≤ 2600) :
    PhysicalCertificate closedOriginal bits :=
  original_physical closedOriginal bits (within.trans_lt input_width.1)

#print axioms input_width
#print axioms closed_combination_physical

end Roadmap45.ClosedCombinationPhysical
