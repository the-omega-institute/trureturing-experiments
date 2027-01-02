import LedgerEvidence

set_option autoImplicit false
set_option maxRecDepth 4096
namespace Roadmap45.SCopyMovement
private theorem c81 : block rows 7 p80 = some p81 := by decide +kernel
private theorem c82 : block rows 7 p81 = some p82 := by decide +kernel
private theorem c83 : block rows 7 p82 = some p83 := by decide +kernel
private theorem c84 : block rows 7 p83 = some p84 := by decide +kernel
private theorem c85 : block rows 7 p84 = some p85 := by decide +kernel
theorem group16 (push : PushRule) : Certified p80 p85 := by
  have h81 := (block_certified push rows rows_exact 7 p80 p81 c81)
  have h82 := h81.join (block_certified push rows rows_exact 7 p81 p82 c82)
  have h83 := h82.join (block_certified push rows rows_exact 7 p82 p83 c83)
  have h84 := h83.join (block_certified push rows rows_exact 7 p83 p84 c84)
  have h85 := h84.join (block_certified push rows rows_exact 7 p84 p85 c85)
  exact h85
#print axioms group16
end Roadmap45.SCopyMovement
