import ContinuationKernel

set_option autoImplicit false
set_option maxRecDepth 8192

namespace Roadmap45.NormalFullContinuation

open D5.S0.Computability.WordNetwork
open D5.S0.Rewriting
open D5.S0.Computability.BinaryMachine.ControlQuotient
open private compile_cell_move from NormalTail

private theorem rep1008 : TypedSKSharedLoop.certificate.representative 1008 = ⟨10392, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1008_1 : CertifiedMove := ⟨⟨1008, 1, 1, .stay, 1022⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1008 1 (.bit false) (.stay) 1022
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1008)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1008]
  rfl
⟩

private theorem rep1022 : TypedSKSharedLoop.certificate.representative 1022 = ⟨10400, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1022_1 : CertifiedMove := ⟨⟨1022, 1, 2, .right, 1021⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1022 1 (.bit true) (.right) 1021
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1022)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1022]
  rfl
⟩

end Roadmap45.NormalFullContinuation
