import LedgerEvidence

set_option autoImplicit false
set_option maxRecDepth 4096
namespace Roadmap45.SCopyMovement
private theorem c1 : block rows 7 p0 = some p1 := by decide +kernel
private theorem c2 : block rows 7 p1 = some p2 := by decide +kernel
private theorem c3 : block rows 7 p2 = some p3 := by decide +kernel
private theorem c4 : block rows 7 p3 = some p4 := by decide +kernel
private theorem c5 : block rows 7 p4 = some p5 := by decide +kernel
theorem group0 (push : PushRule) : Certified p0 p5 := by
  have h1 := (block_certified push rows rows_exact 7 p0 p1 c1)
  have h2 := h1.join (block_certified push rows rows_exact 7 p1 p2 c2)
  have h3 := h2.join (block_certified push rows rows_exact 7 p2 p3 c3)
  have h4 := h3.join (block_certified push rows rows_exact 7 p3 p4 c4)
  have h5 := h4.join (block_certified push rows rows_exact 7 p4 p5 c5)
  exact h5
#print axioms group0
end Roadmap45.SCopyMovement
