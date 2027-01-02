import LedgerEvidence

set_option autoImplicit false
set_option maxRecDepth 4096
namespace Roadmap45.SCopyMovement
private theorem c16 : block rows 7 p15 = some p16 := by decide +kernel
private theorem c17 : block rows 7 p16 = some p17 := by decide +kernel
private theorem c18 : block rows 7 p17 = some p18 := by decide +kernel
private theorem c19 : block rows 7 p18 = some p19 := by decide +kernel
private theorem c20 : block rows 7 p19 = some p20 := by decide +kernel
theorem group3 (push : PushRule) : Certified p15 p20 := by
  have h16 := (block_certified push rows rows_exact 7 p15 p16 c16)
  have h17 := h16.join (block_certified push rows rows_exact 7 p16 p17 c17)
  have h18 := h17.join (block_certified push rows rows_exact 7 p17 p18 c18)
  have h19 := h18.join (block_certified push rows rows_exact 7 p18 p19 c19)
  have h20 := h19.join (block_certified push rows rows_exact 7 p19 p20 c20)
  exact h20
#print axioms group3
end Roadmap45.SCopyMovement
