import LedgerEvidence

set_option autoImplicit false
set_option maxRecDepth 4096
namespace Roadmap45.SCopyMovement
private theorem c86 : block rows 7 p85 = some p86 := by decide +kernel
private theorem c87 : block rows 7 p86 = some p87 := by decide +kernel
private theorem c88 : block rows 7 p87 = some p88 := by decide +kernel
private theorem c89 : block rows 7 p88 = some p89 := by decide +kernel
private theorem c90 : block rows 7 p89 = some p90 := by decide +kernel
theorem group17 (push : PushRule) : Certified p85 p90 := by
  have h86 := (block_certified push rows rows_exact 7 p85 p86 c86)
  have h87 := h86.join (block_certified push rows rows_exact 7 p86 p87 c87)
  have h88 := h87.join (block_certified push rows rows_exact 7 p87 p88 c88)
  have h89 := h88.join (block_certified push rows rows_exact 7 p88 p89 c89)
  have h90 := h89.join (block_certified push rows rows_exact 7 p89 p90 c90)
  exact h90
#print axioms group17
end Roadmap45.SCopyMovement
