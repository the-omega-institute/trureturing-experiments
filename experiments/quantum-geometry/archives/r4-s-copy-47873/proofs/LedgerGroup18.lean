import LedgerEvidence

set_option autoImplicit false
set_option maxRecDepth 4096
namespace Roadmap45.SCopyMovement
private theorem c91 : block rows 7 p90 = some p91 := by decide +kernel
private theorem c92 : block rows 7 p91 = some p92 := by decide +kernel
private theorem c93 : block rows 7 p92 = some p93 := by decide +kernel
private theorem c94 : block rows 7 p93 = some p94 := by decide +kernel
private theorem c95 : block rows 7 p94 = some p95 := by decide +kernel
theorem group18 (push : PushRule) : Certified p90 p95 := by
  have h91 := (block_certified push rows rows_exact 7 p90 p91 c91)
  have h92 := h91.join (block_certified push rows rows_exact 7 p91 p92 c92)
  have h93 := h92.join (block_certified push rows rows_exact 7 p92 p93 c93)
  have h94 := h93.join (block_certified push rows rows_exact 7 p93 p94 c94)
  have h95 := h94.join (block_certified push rows rows_exact 7 p94 p95 c95)
  exact h95
#print axioms group18
end Roadmap45.SCopyMovement
