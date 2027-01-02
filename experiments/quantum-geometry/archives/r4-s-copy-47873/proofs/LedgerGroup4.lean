import LedgerEvidence

set_option autoImplicit false
set_option maxRecDepth 4096
namespace Roadmap45.SCopyMovement
private theorem c21 : block rows 7 p20 = some p21 := by decide +kernel
private theorem c22 : block rows 7 p21 = some p22 := by decide +kernel
private theorem c23 : block rows 7 p22 = some p23 := by decide +kernel
private theorem c24 : block rows 7 p23 = some p24 := by decide +kernel
private theorem c25 : block rows 7 p24 = some p25 := by decide +kernel
theorem group4 (push : PushRule) : Certified p20 p25 := by
  have h21 := (block_certified push rows rows_exact 7 p20 p21 c21)
  have h22 := h21.join (block_certified push rows rows_exact 7 p21 p22 c22)
  have h23 := h22.join (block_certified push rows rows_exact 7 p22 p23 c23)
  have h24 := h23.join (block_certified push rows rows_exact 7 p23 p24 c24)
  have h25 := h24.join (block_certified push rows rows_exact 7 p24 p25 c25)
  exact h25
#print axioms group4
end Roadmap45.SCopyMovement
