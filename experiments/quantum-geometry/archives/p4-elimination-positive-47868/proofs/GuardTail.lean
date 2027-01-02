import GuardAfterCheck
import GuardNormal
import GuardEmit

set_option autoImplicit false
set_option exponentiation.threshold 4096
namespace Roadmap45.FixedGuardCapacity

open D5.S0.Rewriting.P4PreparedEliminationRoot (raw)
open GuardBounds (cap physical subject)
open private Scalar.code from D5.S0.Rewriting.TypedSKRunCode
open private afterCheck from GuardedWire

theorem wire_fields :
    Nat.pair raw (Nat.pair 0 (Nat.pair 444155640 (Nat.pair 444155640 (Nat.pair 133425 103493)))) =
      IndexedWindow.resultWire := by decide +kernel

theorem afterCheck_at_cap
    (strip : (BinaryStrip.run 6).evaln cap (Nat.pair 38 subject) = some 444155640) :
    (Scalar.code (afterCheck 6)).evaln cap resident = some IndexedWindow.resultWire := by
  have tail := emit_of_strip strip
  rw [wire_fields] at tail
  exact (afterCheck_to_emit testNormal_at_cap).trans tail

#print axioms wire_fields
#print axioms afterCheck_at_cap
end Roadmap45.FixedGuardCapacity
