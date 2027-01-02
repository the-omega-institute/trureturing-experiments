import LedgerEvidence

set_option autoImplicit false
set_option maxRecDepth 4096
namespace Roadmap45.SCopyMovement
private theorem c6 : block rows 7 p5 = some p6 := by decide +kernel
private theorem c7 : block rows 7 p6 = some p7 := by decide +kernel
private theorem c8 : block rows 7 p7 = some p8 := by decide +kernel
private theorem c9 : block rows 7 p8 = some p9 := by decide +kernel
private theorem c10 : block rows 7 p9 = some p10 := by decide +kernel
theorem group1 (push : PushRule) : Certified p5 p10 := by
  have h6 := (block_certified push rows rows_exact 7 p5 p6 c6)
  have h7 := h6.join (block_certified push rows rows_exact 7 p6 p7 c7)
  have h8 := h7.join (block_certified push rows rows_exact 7 p7 p8 c8)
  have h9 := h8.join (block_certified push rows rows_exact 7 p8 p9 c9)
  have h10 := h9.join (block_certified push rows rows_exact 7 p9 p10 c10)
  exact h10
#print axioms group1
end Roadmap45.SCopyMovement
