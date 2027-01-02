import LedgerEvidence

set_option autoImplicit false
set_option maxRecDepth 4096
namespace Roadmap45.SCopyMovement
private theorem c41 : block rows 7 p40 = some p41 := by decide +kernel
private theorem c42 : block rows 7 p41 = some p42 := by decide +kernel
private theorem c43 : block rows 7 p42 = some p43 := by decide +kernel
private theorem c44 : block rows 7 p43 = some p44 := by decide +kernel
private theorem c45 : block rows 7 p44 = some p45 := by decide +kernel
theorem group8 (push : PushRule) : Certified p40 p45 := by
  have h41 := (block_certified push rows rows_exact 7 p40 p41 c41)
  have h42 := h41.join (block_certified push rows rows_exact 7 p41 p42 c42)
  have h43 := h42.join (block_certified push rows rows_exact 7 p42 p43 c43)
  have h44 := h43.join (block_certified push rows rows_exact 7 p43 p44 c44)
  have h45 := h44.join (block_certified push rows rows_exact 7 p44 p45 c45)
  exact h45
#print axioms group8
end Roadmap45.SCopyMovement
