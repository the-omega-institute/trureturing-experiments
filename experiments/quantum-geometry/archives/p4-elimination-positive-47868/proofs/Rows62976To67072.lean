import ContinuationKernel

set_option autoImplicit false
set_option maxRecDepth 8192

namespace Roadmap45.NormalFullContinuation

open D5.S0.Computability.WordNetwork
open D5.S0.Rewriting
open D5.S0.Computability.BinaryMachine.ControlQuotient
open private compile_cell_move from NormalTail

private theorem rep1309 : TypedSKSharedLoop.certificate.representative 1309 = ⟨10157, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1309_2 : CertifiedMove := ⟨⟨1309, 2, 2, .right, 1309⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1309 2 (.bit true) (.right) 1309
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1309)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1309]
  rfl
⟩

private theorem rep1283 : TypedSKSharedLoop.certificate.representative 1283 = ⟨10068, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1283_1 : CertifiedMove := ⟨⟨1283, 1, 1, .stay, 1303⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1283 1 (.bit false) (.stay) 1303
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1283)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1283]
  rfl
⟩

end Roadmap45.NormalFullContinuation
