import LedgerEvidence

set_option autoImplicit false
set_option maxRecDepth 4096
namespace Roadmap45.SCopyMovement
private theorem c26 : block rows 7 p25 = some p26 := by decide +kernel
private theorem c27 : block rows 7 p26 = some p27 := by decide +kernel
private theorem c28 : block rows 7 p27 = some p28 := by decide +kernel
private theorem c29 : block rows 7 p28 = some p29 := by decide +kernel
private theorem c30 : block rows 7 p29 = some p30 := by decide +kernel
theorem group5 (push : PushRule) : Certified p25 p30 := by
  have h26 := (block_certified push rows rows_exact 7 p25 p26 c26)
  have h27 := h26.join (block_certified push rows rows_exact 7 p26 p27 c27)
  have h28 := h27.join (block_certified push rows rows_exact 7 p27 p28 c28)
  have h29 := h28.join (block_certified push rows rows_exact 7 p28 p29 c29)
  have h30 := h29.join (block_certified push rows rows_exact 7 p29 p30 c30)
  exact h30
#print axioms group5
end Roadmap45.SCopyMovement
