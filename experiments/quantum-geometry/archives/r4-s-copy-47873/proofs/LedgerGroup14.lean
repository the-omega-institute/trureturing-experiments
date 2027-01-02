import LedgerEvidence

set_option autoImplicit false
set_option maxRecDepth 4096
namespace Roadmap45.SCopyMovement
private theorem c71 : block rows 7 p70 = some p71 := by decide +kernel
private theorem c72 : block rows 7 p71 = some p72 := by decide +kernel
private theorem c73 : block rows 7 p72 = some p73 := by decide +kernel
private theorem c74 : block rows 7 p73 = some p74 := by decide +kernel
private theorem c75 : block rows 7 p74 = some p75 := by decide +kernel
theorem group14 (push : PushRule) : Certified p70 p75 := by
  have h71 := (block_certified push rows rows_exact 7 p70 p71 c71)
  have h72 := h71.join (block_certified push rows rows_exact 7 p71 p72 c72)
  have h73 := h72.join (block_certified push rows rows_exact 7 p72 p73 c73)
  have h74 := h73.join (block_certified push rows rows_exact 7 p73 p74 c74)
  have h75 := h74.join (block_certified push rows rows_exact 7 p74 p75 c75)
  exact h75
#print axioms group14
end Roadmap45.SCopyMovement
