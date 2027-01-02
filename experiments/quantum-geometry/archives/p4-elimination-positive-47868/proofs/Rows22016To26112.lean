import ContinuationKernel

set_option autoImplicit false
set_option maxRecDepth 8192

namespace Roadmap45.NormalFullContinuation

open D5.S0.Computability.WordNetwork
open D5.S0.Rewriting
open D5.S0.Computability.BinaryMachine.ControlQuotient
open private compile_cell_move from NormalTail

private theorem rep52 : TypedSKSharedLoop.certificate.representative 52 = ⟨11711, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row52_3 : CertifiedMove := ⟨⟨52, 3, 2, .right, 37⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 52 3 (.bit true) (.right) 37
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 52)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep52]
  rfl
⟩

private theorem rep165 : TypedSKSharedLoop.certificate.representative 165 = ⟨4533, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row165_2 : CertifiedMove := ⟨⟨165, 2, 2, .stay, 174⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 165 2 (.bit true) (.stay) 174
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 165)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep165]
  rfl
⟩

private theorem rep174 : TypedSKSharedLoop.certificate.representative 174 = ⟨4541, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row174_2 : CertifiedMove := ⟨⟨174, 2, 2, .right, 174⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 174 2 (.bit true) (.right) 174
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 174)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep174]
  rfl
⟩

end Roadmap45.NormalFullContinuation
