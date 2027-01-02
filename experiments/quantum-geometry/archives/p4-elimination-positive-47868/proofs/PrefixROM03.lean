import PrefixRepresentatives

set_option autoImplicit false
set_option maxRecDepth 8192

namespace Roadmap45.NormalPrefixFirstBlock

open D5.S0.Computability.WordNetwork
open D5.S0.Computability.BinaryMachine.ControlQuotient
open D5.S0.Rewriting
open TypedSKExecutableAcceptance (normalizingTarget)
open private compile_cell_move from NormalTail

theorem row29_3 : normalizingTarget.program.rom[29][3] = .move 3 .left 29 := by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 29 3 (.sep) (.left) 29
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 29)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [r29]
  rfl

theorem row32_3 : normalizingTarget.program.rom[32][3] = .move 3 .stay 35 := by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 32 3 (.sep) (.stay) 35
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 32)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [r32]
  rfl

theorem row35_3 : normalizingTarget.program.rom[35][3] = .move 3 .stay 40 := by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 35 3 (.sep) (.stay) 40
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 35)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [r35]
  rfl

theorem row40_3 : normalizingTarget.program.rom[40][3] = .move 3 .right 45 := by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 40 3 (.sep) (.right) 45
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 40)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [r40]
  rfl

theorem row45_2 : normalizingTarget.program.rom[45][2] = .move 2 .stay 56 := by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 45 2 (.bit true) (.stay) 56
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 45)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [r45]
  rfl

theorem row56_2 : normalizingTarget.program.rom[56][2] = .move 2 .stay 64 := by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 56 2 (.bit true) (.stay) 64
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 56)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [r56]
  rfl

theorem row64_1 : normalizingTarget.program.rom[64][1] = .move 1 .right 72 := by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 64 1 (.bit false) (.right) 72
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 64)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [r64]
  rfl

theorem row64_2 : normalizingTarget.program.rom[64][2] = .move 2 .right 72 := by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 64 2 (.bit true) (.right) 72
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 64)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [r64]
  rfl

end Roadmap45.NormalPrefixFirstBlock
