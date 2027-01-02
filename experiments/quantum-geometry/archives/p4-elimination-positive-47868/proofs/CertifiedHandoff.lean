import PositiveEnd

set_option autoImplicit false
set_option exponentiation.threshold 4096

namespace Roadmap45.ReportRoute

open D5.S0.Computability.WordNetwork
open D5.S0.Rewriting
open P4PreparedEliminationRoot (raw Γ root A)
open RandomAccessTape (Window)
open IndexedWindow (positive resultWire CheckerPath NormalPath witness)
open TypedSKExecutableAcceptance (checkingTarget normalizingTarget)
open TypedSKProofAcceptance (readRun)
open TypedSKCodec (encodeInput encodeResult)

/-- Recheck the certificate the bounded expression returned against its
original claim. This does not require a second evaluation of the expression. -/
theorem decoded_positive {q : Nat → Word} {w : Nat → Window} {last : Word} {final : Window}
    (checker : CheckerPath q w) (normal : NormalPath last final) {wire : Nat}
    (returned : positive.evaln GuardBounds.cap raw = some wire) :
    TypedSKProofWire.decode Γ A wire = some (root, witness) := by
  have eq := Option.some.inj (returned.symm.trans (fixed_positive_at_cap checker normal))
  exact (TypedSKProofWire.decode_exact _ _ _ _ _).mpr eq

/-- The two independent full-frame observations suffice for the
unmodified executable acceptance predicate at the decoded budgets. -/
theorem checked_positive {q : Nat → Word} {w : Nat → Window} {last : Word} {final : Window}
    (checker : CheckerPath q w) (normal : NormalPath last final)
    (first : readRun checkingTarget 133425 (encodeInput Γ root) = .ok (true, encodeResult (.accepted A)))
    (second : readRun normalizingTarget 103493 (encodeInput Γ root) = .ok (true, encodeInput Γ root)) :
    ∃ wire, positive.evaln GuardBounds.cap raw = some wire ∧
      TypedSKProofWire.decode Γ A wire = some (root, witness) ∧
      TypedSKExecutableAcceptance.accept Γ root A witness = .ok () := by
  have returned := fixed_positive_at_cap checker normal
  refine ⟨resultWire, returned, decoded_positive checker normal returned, ?_⟩
  exact (TypedSKProofAcceptance.replay_iff checkingTarget normalizingTarget Γ root A witness).mpr ⟨first, second⟩

#print axioms decoded_positive
#print axioms checked_positive
end Roadmap45.ReportRoute
