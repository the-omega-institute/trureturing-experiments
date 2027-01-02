import LedgerEvidence

set_option autoImplicit false
set_option maxRecDepth 4096
namespace Roadmap45.SCopyMovement
private theorem c51 : block rows 7 p50 = some p51 := by decide +kernel
private theorem c52 : block rows 7 p51 = some p52 := by decide +kernel
private theorem c53 : block rows 7 p52 = some p53 := by decide +kernel
private theorem c54 : block rows 7 p53 = some p54 := by decide +kernel
private theorem c55 : block rows 7 p54 = some p55 := by decide +kernel
theorem group10 (push : PushRule) : Certified p50 p55 := by
  have h51 := (block_certified push rows rows_exact 7 p50 p51 c51)
  have h52 := h51.join (block_certified push rows rows_exact 7 p51 p52 c52)
  have h53 := h52.join (block_certified push rows rows_exact 7 p52 p53 c53)
  have h54 := h53.join (block_certified push rows rows_exact 7 p53 p54 c54)
  have h55 := h54.join (block_certified push rows rows_exact 7 p54 p55 c55)
  exact h55
#print axioms group10
end Roadmap45.SCopyMovement
