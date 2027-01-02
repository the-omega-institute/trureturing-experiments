import LedgerEvidence

set_option autoImplicit false
set_option maxRecDepth 4096
namespace Roadmap45.SCopyMovement
private theorem c101 : block rows 7 p100 = some p101 := by decide +kernel
private theorem c102 : block rows 7 p101 = some p102 := by decide +kernel
private theorem c103 : block rows 7 p102 = some p103 := by decide +kernel
private theorem c104 : block rows 7 p103 = some p104 := by decide +kernel
private theorem c105 : batch [5,1,0] p104 = some p105 := by decide +kernel
theorem group20 (push : PushRule) : Certified p100 p105 := by
  have h101 := (block_certified push rows rows_exact 7 p100 p101 c101)
  have h102 := h101.join (block_certified push rows rows_exact 7 p101 p102 c102)
  have h103 := h102.join (block_certified push rows rows_exact 7 p102 p103 c103)
  have h104 := h103.join (block_certified push rows rows_exact 7 p103 p104 c104)
  have h105 := h104.join (batch_certified push [5,1,0] p104 p105 c105)
  exact h105
#print axioms group20
end Roadmap45.SCopyMovement
