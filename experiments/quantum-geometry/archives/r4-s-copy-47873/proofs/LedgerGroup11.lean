import LedgerEvidence

set_option autoImplicit false
set_option maxRecDepth 4096
namespace Roadmap45.SCopyMovement
private theorem c56 : block rows 7 p55 = some p56 := by decide +kernel
private theorem c57 : block rows 7 p56 = some p57 := by decide +kernel
private theorem c58 : block rows 7 p57 = some p58 := by decide +kernel
private theorem c59 : block rows 7 p58 = some p59 := by decide +kernel
private theorem c60 : block rows 7 p59 = some p60 := by decide +kernel
theorem group11 (push : PushRule) : Certified p55 p60 := by
  have h56 := (block_certified push rows rows_exact 7 p55 p56 c56)
  have h57 := h56.join (block_certified push rows rows_exact 7 p56 p57 c57)
  have h58 := h57.join (block_certified push rows rows_exact 7 p57 p58 c58)
  have h59 := h58.join (block_certified push rows rows_exact 7 p58 p59 c59)
  have h60 := h59.join (block_certified push rows rows_exact 7 p59 p60 c60)
  exact h60
#print axioms group11
end Roadmap45.SCopyMovement
