import PrefixRepresentatives

set_option autoImplicit false
set_option maxRecDepth 8192

namespace Roadmap45.NormalPrefixFirstBlock

open D5.S0.Computability.WordNetwork
open D5.S0.Computability.BinaryMachine.ControlQuotient
open D5.S0.Rewriting
open TypedSKExecutableAcceptance (normalizingTarget)
open private compile_cell_move from NormalTail

theorem row72_1 : normalizingTarget.program.rom[72][1] = .move 1 .left 90 := by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 72 1 (.bit false) (.left) 90
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 72)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [r72]
  rfl

theorem row90_1 : normalizingTarget.program.rom[90][1] = .move 1 .right 64 := by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 90 1 (.bit false) (.right) 64
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 90)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [r90]
  rfl

theorem row90_2 : normalizingTarget.program.rom[90][2] = .move 1 .right 64 := by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 90 2 (.bit false) (.right) 64
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 90)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [r90]
  rfl

end Roadmap45.NormalPrefixFirstBlock
