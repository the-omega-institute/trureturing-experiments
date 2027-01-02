import ContinuationKernel

set_option autoImplicit false
set_option maxRecDepth 8192

namespace Roadmap45.NormalFullContinuation

open D5.S0.Computability.WordNetwork
open D5.S0.Rewriting
open D5.S0.Computability.BinaryMachine.ControlQuotient
open private compile_cell_move from NormalTail

private theorem rep15 : TypedSKSharedLoop.certificate.representative 15 = ⟨10709, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row15_3 : CertifiedMove := ⟨⟨15, 3, 1, .right, 5⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 15 3 (.bit false) (.right) 5
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 15)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep15]
  rfl
⟩

private theorem rep17 : TypedSKSharedLoop.certificate.representative 17 = ⟨10711, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row17_1 : CertifiedMove := ⟨⟨17, 1, 3, .right, 5⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 17 1 (.sep) (.right) 5
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 17)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep17]
  rfl
⟩

private theorem rep90 : TypedSKSharedLoop.certificate.representative 90 = ⟨10761, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row90_3 : CertifiedMove := ⟨⟨90, 3, 1, .right, 64⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 90 3 (.bit false) (.right) 64
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 90)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep90]
  rfl
⟩

private theorem rep92 : TypedSKSharedLoop.certificate.representative 92 = ⟨10763, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row92_1 : CertifiedMove := ⟨⟨92, 1, 3, .right, 64⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 92 1 (.sep) (.right) 64
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 92)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep92]
  rfl
⟩

private theorem rep163 : TypedSKSharedLoop.certificate.representative 163 = ⟨341, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row163_2 : CertifiedMove := ⟨⟨163, 2, 2, .stay, 172⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 163 2 (.bit true) (.stay) 172
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 163)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep163]
  rfl
⟩

private theorem rep172 : TypedSKSharedLoop.certificate.representative 172 = ⟨2142, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row172_2 : CertifiedMove := ⟨⟨172, 2, 2, .stay, 185⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 172 2 (.bit true) (.stay) 185
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 172)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep172]
  rfl
⟩

private theorem rep185 : TypedSKSharedLoop.certificate.representative 185 = ⟨11002, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row185_2 : CertifiedMove := ⟨⟨185, 2, 2, .right, 198⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 185 2 (.bit true) (.right) 198
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 185)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep185]
  rfl
⟩

private theorem rep198 : TypedSKSharedLoop.certificate.representative 198 = ⟨11003, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row198_1 : CertifiedMove := ⟨⟨198, 1, 1, .left, 232⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 198 1 (.bit false) (.left) 232
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 198)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep198]
  rfl
⟩

private theorem rep232 : TypedSKSharedLoop.certificate.representative 232 = ⟨11008, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row232_2 : CertifiedMove := ⟨⟨232, 2, 1, .right, 185⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 232 2 (.bit false) (.right) 185
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 232)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep232]
  rfl
⟩

def row185_1 : CertifiedMove := ⟨⟨185, 1, 1, .right, 198⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 185 1 (.bit false) (.right) 198
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 185)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep185]
  rfl
⟩

def row232_1 : CertifiedMove := ⟨⟨232, 1, 1, .right, 185⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 232 1 (.bit false) (.right) 185
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 232)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep232]
  rfl
⟩

def row198_2 : CertifiedMove := ⟨⟨198, 2, 2, .left, 233⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 198 2 (.bit true) (.left) 233
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 198)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep198]
  rfl
⟩

private theorem rep233 : TypedSKSharedLoop.certificate.representative 233 = ⟨11009, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row233_1 : CertifiedMove := ⟨⟨233, 1, 2, .right, 185⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 233 1 (.bit true) (.right) 185
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 233)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep233]
  rfl
⟩

def row233_2 : CertifiedMove := ⟨⟨233, 2, 2, .right, 185⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 233 2 (.bit true) (.right) 185
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 233)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep233]
  rfl
⟩

def row198_3 : CertifiedMove := ⟨⟨198, 3, 3, .left, 234⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 198 3 (.sep) (.left) 234
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 198)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep198]
  rfl
⟩

private theorem rep234 : TypedSKSharedLoop.certificate.representative 234 = ⟨11010, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row234_2 : CertifiedMove := ⟨⟨234, 2, 3, .right, 185⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 234 2 (.sep) (.right) 185
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 234)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep234]
  rfl
⟩

def row185_3 : CertifiedMove := ⟨⟨185, 3, 3, .right, 198⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 185 3 (.sep) (.right) 198
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 185)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep185]
  rfl
⟩

def row232_3 : CertifiedMove := ⟨⟨232, 3, 1, .right, 185⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 232 3 (.bit false) (.right) 185
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 232)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep232]
  rfl
⟩

def row234_1 : CertifiedMove := ⟨⟨234, 1, 3, .right, 185⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 234 1 (.sep) (.right) 185
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 234)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep234]
  rfl
⟩

def row234_3 : CertifiedMove := ⟨⟨234, 3, 3, .right, 185⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 234 3 (.sep) (.right) 185
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 234)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep234]
  rfl
⟩

def row198_0 : CertifiedMove := ⟨⟨198, 0, 0, .left, 231⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 198 0 (.blank) (.left) 231
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 198)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep198]
  rfl
⟩

private theorem rep231 : TypedSKSharedLoop.certificate.representative 231 = ⟨11005, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row231_3 : CertifiedMove := ⟨⟨231, 3, 0, .stay, 246⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 231 3 (.blank) (.stay) 246
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 231)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep231]
  rfl
⟩

private theorem rep246 : TypedSKSharedLoop.certificate.representative 246 = ⟨11006, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row246_0 : CertifiedMove := ⟨⟨246, 0, 0, .stay, 258⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 246 0 (.blank) (.stay) 258
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 246)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep246]
  rfl
⟩

private theorem rep258 : TypedSKSharedLoop.certificate.representative 258 = ⟨11011, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row258_0 : CertifiedMove := ⟨⟨258, 0, 0, .left, 276⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 258 0 (.blank) (.left) 276
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 258)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep258]
  rfl
⟩

private theorem rep276 : TypedSKSharedLoop.certificate.representative 276 = ⟨11012, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row276_3 : CertifiedMove := ⟨⟨276, 3, 3, .stay, 288⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 276 3 (.sep) (.stay) 288
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 276)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep276]
  rfl
⟩

private theorem rep288 : TypedSKSharedLoop.certificate.representative 288 = ⟨11013, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row288_3 : CertifiedMove := ⟨⟨288, 3, 3, .left, 288⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 288 3 (.sep) (.left) 288
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 288)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep288]
  rfl
⟩

def row288_1 : CertifiedMove := ⟨⟨288, 1, 1, .left, 288⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 288 1 (.bit false) (.left) 288
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 288)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep288]
  rfl
⟩

def row288_2 : CertifiedMove := ⟨⟨288, 2, 2, .left, 288⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 288 2 (.bit true) (.left) 288
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 288)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep288]
  rfl
⟩

def row288_0 : CertifiedMove := ⟨⟨288, 0, 0, .right, 300⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 288 0 (.blank) (.right) 300
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 288)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep288]
  rfl
⟩

private theorem rep300 : TypedSKSharedLoop.certificate.representative 300 = ⟨11014, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row300_3 : CertifiedMove := ⟨⟨300, 3, 3, .stay, 310⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 300 3 (.sep) (.stay) 310
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 300)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep300]
  rfl
⟩

private theorem rep310 : TypedSKSharedLoop.certificate.representative 310 = ⟨25, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row310_3 : CertifiedMove := ⟨⟨310, 3, 3, .stay, 320⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 310 3 (.sep) (.stay) 320
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 310)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep310]
  rfl
⟩

private theorem rep320 : TypedSKSharedLoop.certificate.representative 320 = ⟨2915, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row320_3 : CertifiedMove := ⟨⟨320, 3, 3, .right, 330⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 320 3 (.sep) (.right) 330
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 320)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep320]
  rfl
⟩

private theorem rep330 : TypedSKSharedLoop.certificate.representative 330 = ⟨2914, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row330_1 : CertifiedMove := ⟨⟨330, 1, 1, .right, 330⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 330 1 (.bit false) (.right) 330
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 330)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep330]
  rfl
⟩

def row330_2 : CertifiedMove := ⟨⟨330, 2, 2, .right, 330⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 330 2 (.bit true) (.right) 330
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 330)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep330]
  rfl
⟩

def row330_3 : CertifiedMove := ⟨⟨330, 3, 3, .right, 340⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 330 3 (.sep) (.right) 340
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 330)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep330]
  rfl
⟩

private theorem rep340 : TypedSKSharedLoop.certificate.representative 340 = ⟨2913, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row340_1 : CertifiedMove := ⟨⟨340, 1, 1, .stay, 350⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 340 1 (.bit false) (.stay) 350
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 340)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep340]
  rfl
⟩

private theorem rep350 : TypedSKSharedLoop.certificate.representative 350 = ⟨2921, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row350_1 : CertifiedMove := ⟨⟨350, 1, 2, .right, 349⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 350 1 (.bit true) (.right) 349
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 350)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep350]
  rfl
⟩

private theorem rep349 : TypedSKSharedLoop.certificate.representative 349 = ⟨2907, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row349_1 : CertifiedMove := ⟨⟨349, 1, 1, .right, 349⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 349 1 (.bit false) (.right) 349
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 349)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep349]
  rfl
⟩

def row349_2 : CertifiedMove := ⟨⟨349, 2, 1, .right, 350⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 349 2 (.bit false) (.right) 350
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 349)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep349]
  rfl
⟩

def row350_2 : CertifiedMove := ⟨⟨350, 2, 2, .right, 350⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 350 2 (.bit true) (.right) 350
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 350)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep350]
  rfl
⟩

private theorem rep426 : TypedSKSharedLoop.certificate.representative 426 = ⟨2832, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row426_2 : CertifiedMove := ⟨⟨426, 2, 2, .stay, 437⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 426 2 (.bit true) (.stay) 437
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 426)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep426]
  rfl
⟩

private theorem rep437 : TypedSKSharedLoop.certificate.representative 437 = ⟨2840, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row437_2 : CertifiedMove := ⟨⟨437, 2, 2, .right, 437⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 437 2 (.bit true) (.right) 437
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 437)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep437]
  rfl
⟩

private theorem rep457 : TypedSKSharedLoop.certificate.representative 457 = ⟨2839, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row457_1 : CertifiedMove := ⟨⟨457, 1, 1, .right, 457⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 457 1 (.bit false) (.right) 457
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 457)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep457]
  rfl
⟩

def row457_2 : CertifiedMove := ⟨⟨457, 2, 1, .right, 437⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 457 2 (.bit false) (.right) 437
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 457)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep457]
  rfl
⟩

end Roadmap45.NormalFullContinuation
