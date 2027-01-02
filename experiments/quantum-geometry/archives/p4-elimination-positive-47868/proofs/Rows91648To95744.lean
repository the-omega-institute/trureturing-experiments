import ContinuationKernel

set_option autoImplicit false
set_option maxRecDepth 8192

namespace Roadmap45.NormalFullContinuation

open D5.S0.Computability.WordNetwork
open D5.S0.Rewriting
open D5.S0.Computability.BinaryMachine.ControlQuotient
open private compile_cell_move from NormalTail

private theorem rep1096 : TypedSKSharedLoop.certificate.representative 1096 = ⟨10473, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1096_2 : CertifiedMove := ⟨⟨1096, 2, 2, .stay, 1146⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1096 2 (.bit true) (.stay) 1146
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1096)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1096]
  rfl
⟩

end Roadmap45.NormalFullContinuation
