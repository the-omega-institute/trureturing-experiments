import OriginalRequestTime
import OriginalLoadAmplification
import ExactJoin
import Batteries.Tactic.OpenPrivate

set_option autoImplicit false
set_option maxRecDepth 8192

namespace D5.S0.Computability.WordNetwork.Q6After500

open BiTagUniversalSource (query)
open D5.S3.Quantum.Algebra.AffineWalsh.TypedSKSixStateAcceptance (pack table)
open private fixedProgram from D5.S3.Quantum.Algebra.AffineWalsh.TypedSKSixStateAcceptance
open private continue_seven from OriginalRequestTime
open private then_word from BatchContinue
open private change_boundary from ExactJoin

private theorem copiedLength (bits : List Bool) (first : Bool) (floor : Nat)
    (width : floor < bits.length) :
    floor ≤ ((first :: bits.reverse.drop 2).map plainDigit).length := by
  simp only [List.length_map, List.length_cons, List.length_drop, List.length_reverse]
  omega

private theorem inputWidth (packed : Nat) (encoded : packed = pack request) (positive : 0 < packed) :
    2^packed < queryNumber.bits.length := by
  rw [Nat.size_eq_bits_len]
  change 2^packed < (query fixedProgram (pack request)).size
  rw [← encoded]
  exact Roadmap45.P4OriginalLoadAmplification.loaded_query_width_lower fixedProgram packed positive

private theorem actualCopyCost (floor : Nat) (width : floor < queryNumber.bits.length) :
    7 * floor ≤ physicalTime := by
  have tapeCount : floor ≤ fullNewTape.length := copiedLength queryNumber.bits nextBit floor width
  exact (Nat.mul_le_mul_left 7 tapeCount).trans (continue_seven fullNewTape _)

theorem loadedPrefixLower (packed : Nat) (encoded : packed = pack request) (positive : 0 < packed) :
    ∃ pre, 7 * 2^packed ≤ pre ∧
      Advances table pre startConfig (wordAfter marker2128) := by
  obtain ⟨entry, prefixPath⟩ := change_boundary right_coincides to_right_named
  have cost := actualCopyCost (2^packed) (inputWidth packed encoded positive)
  exact ⟨entry + physicalTime, cost.trans (Nat.le_add_left _ _),
    then_word prefixPath actual_continue⟩

#print axioms loadedPrefixLower
end D5.S0.Computability.WordNetwork.Q6After500
