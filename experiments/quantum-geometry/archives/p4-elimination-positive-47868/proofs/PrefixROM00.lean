import PrefixRepresentatives

set_option autoImplicit false
set_option maxRecDepth 8192

namespace Roadmap45.NormalPrefixFirstBlock

open D5.S0.Computability.WordNetwork
open D5.S0.Computability.BinaryMachine.ControlQuotient
open D5.S0.Rewriting
open TypedSKExecutableAcceptance (normalizingTarget)
open private compile_cell_move from NormalTail

theorem row0_3 : normalizingTarget.program.rom[0][3] = .move 3 .stay 1 := by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 0 3 (.sep) (.stay) 1
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 0)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [r0]
  rfl

theorem row1_3 : normalizingTarget.program.rom[1][3] = .move 3 .right 2 := by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1 3 (.sep) (.right) 2
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [r1]
  rfl

theorem row2_2 : normalizingTarget.program.rom[2][2] = .move 2 .stay 3 := by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 2 2 (.bit true) (.stay) 3
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 2)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [r2]
  rfl

theorem row3_2 : normalizingTarget.program.rom[3][2] = .move 2 .stay 5 := by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 3 2 (.bit true) (.stay) 5
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 3)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [r3]
  rfl

theorem row5_1 : normalizingTarget.program.rom[5][1] = .move 1 .right 8 := by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 5 1 (.bit false) (.right) 8
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 5)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [r5]
  rfl

theorem row5_2 : normalizingTarget.program.rom[5][2] = .move 2 .right 8 := by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 5 2 (.bit true) (.right) 8
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 5)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [r5]
  rfl

theorem row5_3 : normalizingTarget.program.rom[5][3] = .move 3 .right 8 := by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 5 3 (.sep) (.right) 8
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 5)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [r5]
  rfl

theorem row8_0 : normalizingTarget.program.rom[8][0] = .move 0 .left 14 := by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 8 0 (.blank) (.left) 14
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 8)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [r8]
  rfl

end Roadmap45.NormalPrefixFirstBlock
