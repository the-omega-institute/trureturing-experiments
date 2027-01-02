import LedgerEvidence

set_option autoImplicit false
set_option maxRecDepth 4096
namespace Roadmap45.SCopyMovement
private theorem c36 : block rows 7 p35 = some p36 := by decide +kernel
private theorem c37 : block rows 7 p36 = some p37 := by decide +kernel
private theorem c38 : block rows 7 p37 = some p38 := by decide +kernel
private theorem c39 : block rows 7 p38 = some p39 := by decide +kernel
private theorem c40 : block rows 7 p39 = some p40 := by decide +kernel
theorem group7 (push : PushRule) : Certified p35 p40 := by
  have h36 := (block_certified push rows rows_exact 7 p35 p36 c36)
  have h37 := h36.join (block_certified push rows rows_exact 7 p36 p37 c37)
  have h38 := h37.join (block_certified push rows rows_exact 7 p37 p38 c38)
  have h39 := h38.join (block_certified push rows rows_exact 7 p38 p39 c39)
  have h40 := h39.join (block_certified push rows rows_exact 7 p39 p40 c40)
  exact h40
#print axioms group7
end Roadmap45.SCopyMovement
