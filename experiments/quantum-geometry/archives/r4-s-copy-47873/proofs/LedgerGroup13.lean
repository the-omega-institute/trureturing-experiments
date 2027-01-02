import LedgerEvidence

set_option autoImplicit false
set_option maxRecDepth 4096
namespace Roadmap45.SCopyMovement
private theorem c66 : block rows 7 p65 = some p66 := by decide +kernel
private theorem c67 : block rows 7 p66 = some p67 := by decide +kernel
private theorem c68 : block rows 7 p67 = some p68 := by decide +kernel
private theorem c69 : block rows 7 p68 = some p69 := by decide +kernel
private theorem c70 : block rows 7 p69 = some p70 := by decide +kernel
theorem group13 (push : PushRule) : Certified p65 p70 := by
  have h66 := (block_certified push rows rows_exact 7 p65 p66 c66)
  have h67 := h66.join (block_certified push rows rows_exact 7 p66 p67 c67)
  have h68 := h67.join (block_certified push rows rows_exact 7 p67 p68 c68)
  have h69 := h68.join (block_certified push rows rows_exact 7 p68 p69 c69)
  have h70 := h69.join (block_certified push rows rows_exact 7 p69 p70 c70)
  exact h70
#print axioms group13
end Roadmap45.SCopyMovement
