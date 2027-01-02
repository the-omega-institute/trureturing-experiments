import LedgerEvidence

set_option autoImplicit false
set_option maxRecDepth 4096
namespace Roadmap45.SCopyMovement
private theorem c61 : block rows 7 p60 = some p61 := by decide +kernel
private theorem c62 : block rows 7 p61 = some p62 := by decide +kernel
private theorem c63 : block rows 7 p62 = some p63 := by decide +kernel
private theorem c64 : block rows 7 p63 = some p64 := by decide +kernel
private theorem c65 : block rows 7 p64 = some p65 := by decide +kernel
theorem group12 (push : PushRule) : Certified p60 p65 := by
  have h61 := (block_certified push rows rows_exact 7 p60 p61 c61)
  have h62 := h61.join (block_certified push rows rows_exact 7 p61 p62 c62)
  have h63 := h62.join (block_certified push rows rows_exact 7 p62 p63 c63)
  have h64 := h63.join (block_certified push rows rows_exact 7 p63 p64 c64)
  have h65 := h64.join (block_certified push rows rows_exact 7 p64 p65 c65)
  exact h65
#print axioms group12
end Roadmap45.SCopyMovement
