import PrefixRepresentatives

set_option autoImplicit false
set_option maxRecDepth 8192

namespace Roadmap45.NormalPrefixFirstBlock

open D5.S0.Computability.WordNetwork
open D5.S0.Computability.BinaryMachine.ControlQuotient
open D5.S0.Rewriting
open TypedSKExecutableAcceptance (normalizingTarget)
open private compile_cell_move from NormalTail

theorem row8_1 : normalizingTarget.program.rom[8][1] = .move 1 .left 15 := by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 8 1 (.bit false) (.left) 15
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 8)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [r8]
  rfl

theorem row8_2 : normalizingTarget.program.rom[8][2] = .move 2 .left 16 := by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 8 2 (.bit true) (.left) 16
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 8)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [r8]
  rfl

theorem row8_3 : normalizingTarget.program.rom[8][3] = .move 3 .left 17 := by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 8 3 (.sep) (.left) 17
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 8)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [r8]
  rfl

theorem row14_3 : normalizingTarget.program.rom[14][3] = .move 0 .stay 20 := by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 14 3 (.blank) (.stay) 20
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 14)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [r14]
  rfl

theorem row15_1 : normalizingTarget.program.rom[15][1] = .move 1 .right 5 := by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 15 1 (.bit false) (.right) 5
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 15)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [r15]
  rfl

theorem row15_2 : normalizingTarget.program.rom[15][2] = .move 1 .right 5 := by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 15 2 (.bit false) (.right) 5
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 15)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [r15]
  rfl

theorem row16_1 : normalizingTarget.program.rom[16][1] = .move 2 .right 5 := by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 16 1 (.bit true) (.right) 5
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 16)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [r16]
  rfl

theorem row16_2 : normalizingTarget.program.rom[16][2] = .move 2 .right 5 := by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 16 2 (.bit true) (.right) 5
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 16)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [r16]
  rfl

end Roadmap45.NormalPrefixFirstBlock
