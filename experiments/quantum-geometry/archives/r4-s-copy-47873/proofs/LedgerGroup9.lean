import LedgerEvidence

set_option autoImplicit false
set_option maxRecDepth 4096
namespace Roadmap45.SCopyMovement
private theorem c46 : block rows 7 p45 = some p46 := by decide +kernel
private theorem c47 : block rows 7 p46 = some p47 := by decide +kernel
private theorem c48 : block rows 7 p47 = some p48 := by decide +kernel
private theorem c49 : block rows 7 p48 = some p49 := by decide +kernel
private theorem c50 : block rows 7 p49 = some p50 := by decide +kernel
theorem group9 (push : PushRule) : Certified p45 p50 := by
  have h46 := (block_certified push rows rows_exact 7 p45 p46 c46)
  have h47 := h46.join (block_certified push rows rows_exact 7 p46 p47 c47)
  have h48 := h47.join (block_certified push rows rows_exact 7 p47 p48 c48)
  have h49 := h48.join (block_certified push rows rows_exact 7 p48 p49 c49)
  have h50 := h49.join (block_certified push rows rows_exact 7 p49 p50 c50)
  exact h50
#print axioms group9
end Roadmap45.SCopyMovement
