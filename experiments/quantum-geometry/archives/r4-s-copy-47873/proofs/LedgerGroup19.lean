import LedgerEvidence

set_option autoImplicit false
set_option maxRecDepth 4096
namespace Roadmap45.SCopyMovement
private theorem c96 : block rows 7 p95 = some p96 := by decide +kernel
private theorem c97 : block rows 7 p96 = some p97 := by decide +kernel
private theorem c98 : block rows 7 p97 = some p98 := by decide +kernel
private theorem c99 : block rows 7 p98 = some p99 := by decide +kernel
private theorem c100 : block rows 7 p99 = some p100 := by decide +kernel
theorem group19 (push : PushRule) : Certified p95 p100 := by
  have h96 := (block_certified push rows rows_exact 7 p95 p96 c96)
  have h97 := h96.join (block_certified push rows rows_exact 7 p96 p97 c97)
  have h98 := h97.join (block_certified push rows rows_exact 7 p97 p98 c98)
  have h99 := h98.join (block_certified push rows rows_exact 7 p98 p99 c99)
  have h100 := h99.join (block_certified push rows rows_exact 7 p99 p100 c100)
  exact h100
#print axioms group19
end Roadmap45.SCopyMovement
