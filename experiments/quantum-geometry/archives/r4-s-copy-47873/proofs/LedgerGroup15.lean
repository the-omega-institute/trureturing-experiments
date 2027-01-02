import LedgerEvidence

set_option autoImplicit false
set_option maxRecDepth 4096
namespace Roadmap45.SCopyMovement
private theorem c76 : block rows 7 p75 = some p76 := by decide +kernel
private theorem c77 : block rows 7 p76 = some p77 := by decide +kernel
private theorem c78 : block rows 7 p77 = some p78 := by decide +kernel
private theorem c79 : block rows 7 p78 = some p79 := by decide +kernel
private theorem c80 : block rows 7 p79 = some p80 := by decide +kernel
theorem group15 (push : PushRule) : Certified p75 p80 := by
  have h76 := (block_certified push rows rows_exact 7 p75 p76 c76)
  have h77 := h76.join (block_certified push rows rows_exact 7 p76 p77 c77)
  have h78 := h77.join (block_certified push rows rows_exact 7 p77 p78 c78)
  have h79 := h78.join (block_certified push rows rows_exact 7 p78 p79 c79)
  have h80 := h79.join (block_certified push rows rows_exact 7 p79 p80 c80)
  exact h80
#print axioms group15
end Roadmap45.SCopyMovement
