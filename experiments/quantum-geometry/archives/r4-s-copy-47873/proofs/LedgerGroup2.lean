import LedgerEvidence

set_option autoImplicit false
set_option maxRecDepth 4096
namespace Roadmap45.SCopyMovement
private theorem c11 : block rows 7 p10 = some p11 := by decide +kernel
private theorem c12 : block rows 7 p11 = some p12 := by decide +kernel
private theorem c13 : block rows 7 p12 = some p13 := by decide +kernel
private theorem c14 : block rows 7 p13 = some p14 := by decide +kernel
private theorem c15 : block rows 7 p14 = some p15 := by decide +kernel
theorem group2 (push : PushRule) : Certified p10 p15 := by
  have h11 := (block_certified push rows rows_exact 7 p10 p11 c11)
  have h12 := h11.join (block_certified push rows rows_exact 7 p11 p12 c12)
  have h13 := h12.join (block_certified push rows rows_exact 7 p12 p13 c13)
  have h14 := h13.join (block_certified push rows rows_exact 7 p13 p14 c14)
  have h15 := h14.join (block_certified push rows rows_exact 7 p14 p15 c15)
  exact h15
#print axioms group2
end Roadmap45.SCopyMovement
