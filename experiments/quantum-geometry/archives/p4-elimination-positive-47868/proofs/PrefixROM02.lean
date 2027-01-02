import PrefixRepresentatives

set_option autoImplicit false
set_option maxRecDepth 8192

namespace Roadmap45.NormalPrefixFirstBlock

open D5.S0.Computability.WordNetwork
open D5.S0.Computability.BinaryMachine.ControlQuotient
open D5.S0.Rewriting
open TypedSKExecutableAcceptance (normalizingTarget)
open private compile_cell_move from NormalTail

theorem row17_2 : normalizingTarget.program.rom[17][2] = .move 3 .right 5 := by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 17 2 (.sep) (.right) 5
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 17)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [r17]
  rfl

theorem row17_3 : normalizingTarget.program.rom[17][3] = .move 3 .right 5 := by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 17 3 (.sep) (.right) 5
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 17)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [r17]
  rfl

theorem row20_0 : normalizingTarget.program.rom[20][0] = .move 0 .stay 23 := by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 20 0 (.blank) (.stay) 23
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 20)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [r20]
  rfl

theorem row23_0 : normalizingTarget.program.rom[23][0] = .move 0 .left 26 := by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 23 0 (.blank) (.left) 26
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 23)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [r23]
  rfl

theorem row26_3 : normalizingTarget.program.rom[26][3] = .move 3 .stay 29 := by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 26 3 (.sep) (.stay) 29
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 26)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [r26]
  rfl

theorem row29_0 : normalizingTarget.program.rom[29][0] = .move 0 .right 32 := by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 29 0 (.blank) (.right) 32
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 29)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [r29]
  rfl

theorem row29_1 : normalizingTarget.program.rom[29][1] = .move 1 .left 29 := by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 29 1 (.bit false) (.left) 29
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 29)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [r29]
  rfl

theorem row29_2 : normalizingTarget.program.rom[29][2] = .move 2 .left 29 := by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 29 2 (.bit true) (.left) 29
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 29)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [r29]
  rfl

end Roadmap45.NormalPrefixFirstBlock
