import ContinuationKernel

set_option autoImplicit false
set_option maxRecDepth 8192

namespace Roadmap45.NormalFullContinuation

open D5.S0.Computability.WordNetwork
open D5.S0.Rewriting
open D5.S0.Computability.BinaryMachine.ControlQuotient
open private compile_cell_move from NormalTail

private theorem rep259 : TypedSKSharedLoop.certificate.representative 259 = ⟨4601, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row259_2 : CertifiedMove := ⟨⟨259, 2, 2, .stay, 277⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 259 2 (.bit true) (.stay) 277
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 259)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep259]
  rfl
⟩

def row259_1 : CertifiedMove := ⟨⟨259, 1, 1, .stay, 277⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 259 1 (.bit false) (.stay) 277
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 259)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep259]
  rfl
⟩

end Roadmap45.NormalFullContinuation
