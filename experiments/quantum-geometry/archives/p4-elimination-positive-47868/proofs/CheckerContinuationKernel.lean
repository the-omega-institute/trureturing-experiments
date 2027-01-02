import CheckerPrefixFirstBlock

set_option autoImplicit false

namespace Roadmap45.CheckerContinuation

open D5.S0.Computability.WordNetwork
open D5.S0.Rewriting.TypedSKExecutableAcceptance (checkingTarget)
open RandomAccessTape (IndexedAdvances)
open CheckerPrefix

abbrev CertifiedMove := { m : Move // m.Valid }

/-- All blocks share the same ROM equality for a given candidate key.
The executable check still validates the live scanned value and whole tape. -/
theorem verify (s t : Snapshot) (moves : List CertifiedMove)
    (computed : check s (moves.map Subtype.val) = some t) :
    IndexedAdvances checkingTarget.program moves.length s.state s.window t.state t.window := by
  simpa only [List.length_map] using
    checked s t (moves.map Subtype.val) (fun m hm => by
      obtain ⟨v, _, rfl⟩ := List.mem_map.mp hm
      exact v.property) computed

#print axioms verify
end Roadmap45.CheckerContinuation
