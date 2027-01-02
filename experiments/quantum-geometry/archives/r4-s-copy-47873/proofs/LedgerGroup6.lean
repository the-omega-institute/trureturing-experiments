import LedgerEvidence

set_option autoImplicit false
set_option maxRecDepth 4096
namespace Roadmap45.SCopyMovement
private theorem c31 : block rows 7 p30 = some p31 := by decide +kernel
private theorem c32 : block rows 7 p31 = some p32 := by decide +kernel
private theorem c33 : block rows 7 p32 = some p33 := by decide +kernel
private theorem c34 : block rows 7 p33 = some p34 := by decide +kernel
private theorem c35 : block rows 7 p34 = some p35 := by decide +kernel
theorem group6 (push : PushRule) : Certified p30 p35 := by
  have h31 := (block_certified push rows rows_exact 7 p30 p31 c31)
  have h32 := h31.join (block_certified push rows rows_exact 7 p31 p32 c32)
  have h33 := h32.join (block_certified push rows rows_exact 7 p32 p33 c33)
  have h34 := h33.join (block_certified push rows rows_exact 7 p33 p34 c34)
  have h35 := h34.join (block_certified push rows rows_exact 7 p34 p35 c35)
  exact h35
#print axioms group6
end Roadmap45.SCopyMovement
