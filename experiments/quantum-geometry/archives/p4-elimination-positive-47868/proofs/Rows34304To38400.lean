import ContinuationKernel

set_option autoImplicit false
set_option maxRecDepth 8192

namespace Roadmap45.NormalFullContinuation

open D5.S0.Computability.WordNetwork
open D5.S0.Rewriting
open D5.S0.Computability.BinaryMachine.ControlQuotient
open private compile_cell_move from NormalTail

private theorem rep30 : TypedSKSharedLoop.certificate.representative 30 = ⟨767, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row30_3 : CertifiedMove := ⟨⟨30, 3, 3, .stay, 33⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 30 3 (.sep) (.stay) 33
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 30)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep30]
  rfl
⟩

private theorem rep33 : TypedSKSharedLoop.certificate.representative 33 = ⟨2213, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row33_3 : CertifiedMove := ⟨⟨33, 3, 3, .stay, 38⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 33 3 (.sep) (.stay) 38
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 33)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep33]
  rfl
⟩

private theorem rep38 : TypedSKSharedLoop.certificate.representative 38 = ⟨14803, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row38_3 : CertifiedMove := ⟨⟨38, 3, 3, .left, 38⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 38 3 (.sep) (.left) 38
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 38)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep38]
  rfl
⟩

def row38_0 : CertifiedMove := ⟨⟨38, 0, 0, .right, 43⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 38 0 (.blank) (.right) 43
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 38)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep38]
  rfl
⟩

private theorem rep43 : TypedSKSharedLoop.certificate.representative 43 = ⟨14804, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row43_3 : CertifiedMove := ⟨⟨43, 3, 3, .stay, 54⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 43 3 (.sep) (.stay) 54
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 43)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep43]
  rfl
⟩

private theorem rep54 : TypedSKSharedLoop.certificate.representative 54 = ⟨80, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row54_3 : CertifiedMove := ⟨⟨54, 3, 3, .stay, 59⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 54 3 (.sep) (.stay) 59
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 54)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep54]
  rfl
⟩

private theorem rep59 : TypedSKSharedLoop.certificate.representative 59 = ⟨790, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row59_3 : CertifiedMove := ⟨⟨59, 3, 3, .right, 67⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 59 3 (.sep) (.right) 67
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 59)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep59]
  rfl
⟩

private theorem rep67 : TypedSKSharedLoop.certificate.representative 67 = ⟨789, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row67_3 : CertifiedMove := ⟨⟨67, 3, 3, .right, 75⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 67 3 (.sep) (.right) 75
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 67)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep67]
  rfl
⟩

private theorem rep75 : TypedSKSharedLoop.certificate.representative 75 = ⟨788, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row75_3 : CertifiedMove := ⟨⟨75, 3, 3, .right, 95⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 75 3 (.sep) (.right) 95
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 75)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep75]
  rfl
⟩

private theorem rep95 : TypedSKSharedLoop.certificate.representative 95 = ⟨787, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row95_1 : CertifiedMove := ⟨⟨95, 1, 1, .right, 95⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 95 1 (.bit false) (.right) 95
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 95)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep95]
  rfl
⟩

def row95_3 : CertifiedMove := ⟨⟨95, 3, 3, .right, 103⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 95 3 (.sep) (.right) 103
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 95)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep95]
  rfl
⟩

private theorem rep103 : TypedSKSharedLoop.certificate.representative 103 = ⟨786, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row103_1 : CertifiedMove := ⟨⟨103, 1, 1, .right, 103⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 103 1 (.bit false) (.right) 103
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 103)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep103]
  rfl
⟩

def row103_3 : CertifiedMove := ⟨⟨103, 3, 3, .right, 110⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 103 3 (.sep) (.right) 110
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 103)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep103]
  rfl
⟩

private theorem rep110 : TypedSKSharedLoop.certificate.representative 110 = ⟨785, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row110_1 : CertifiedMove := ⟨⟨110, 1, 1, .stay, 117⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 110 1 (.bit false) (.stay) 117
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 110)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep110]
  rfl
⟩

private theorem rep117 : TypedSKSharedLoop.certificate.representative 117 = ⟨2216, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row117_1 : CertifiedMove := ⟨⟨117, 1, 1, .stay, 124⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 117 1 (.bit false) (.stay) 124
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 117)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep117]
  rfl
⟩

private theorem rep124 : TypedSKSharedLoop.certificate.representative 124 = ⟨11730, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row124_1 : CertifiedMove := ⟨⟨124, 1, 1, .right, 133⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 124 1 (.bit false) (.right) 133
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 124)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep124]
  rfl
⟩

private theorem rep133 : TypedSKSharedLoop.certificate.representative 133 = ⟨11731, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row133_2 : CertifiedMove := ⟨⟨133, 2, 2, .left, 144⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 133 2 (.bit true) (.left) 144
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 133)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep133]
  rfl
⟩

private theorem rep144 : TypedSKSharedLoop.certificate.representative 144 = ⟨11737, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row144_1 : CertifiedMove := ⟨⟨144, 1, 2, .right, 124⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 144 1 (.bit true) (.right) 124
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 144)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep144]
  rfl
⟩

def row124_2 : CertifiedMove := ⟨⟨124, 2, 2, .right, 133⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 124 2 (.bit true) (.right) 133
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 124)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep124]
  rfl
⟩

def row144_2 : CertifiedMove := ⟨⟨144, 2, 2, .right, 124⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 144 2 (.bit true) (.right) 124
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 144)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep144]
  rfl
⟩

def row133_1 : CertifiedMove := ⟨⟨133, 1, 1, .left, 143⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 133 1 (.bit false) (.left) 143
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 133)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep133]
  rfl
⟩

private theorem rep143 : TypedSKSharedLoop.certificate.representative 143 = ⟨11736, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row143_2 : CertifiedMove := ⟨⟨143, 2, 1, .right, 124⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 143 2 (.bit false) (.right) 124
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 143)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep143]
  rfl
⟩

def row143_1 : CertifiedMove := ⟨⟨143, 1, 1, .right, 124⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 143 1 (.bit false) (.right) 124
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 143)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep143]
  rfl
⟩

def row133_3 : CertifiedMove := ⟨⟨133, 3, 3, .left, 145⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 133 3 (.sep) (.left) 145
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 133)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep133]
  rfl
⟩

private theorem rep145 : TypedSKSharedLoop.certificate.representative 145 = ⟨11738, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row145_2 : CertifiedMove := ⟨⟨145, 2, 3, .right, 124⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 145 2 (.sep) (.right) 124
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 145)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep145]
  rfl
⟩

def row124_3 : CertifiedMove := ⟨⟨124, 3, 3, .right, 133⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 124 3 (.sep) (.right) 133
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 124)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep124]
  rfl
⟩

def row133_0 : CertifiedMove := ⟨⟨133, 0, 0, .left, 142⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 133 0 (.blank) (.left) 142
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 133)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep133]
  rfl
⟩

private theorem rep142 : TypedSKSharedLoop.certificate.representative 142 = ⟨11733, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row142_3 : CertifiedMove := ⟨⟨142, 3, 0, .stay, 157⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 142 3 (.blank) (.stay) 157
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 142)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep142]
  rfl
⟩

private theorem rep157 : TypedSKSharedLoop.certificate.representative 157 = ⟨11734, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row157_0 : CertifiedMove := ⟨⟨157, 0, 0, .stay, 166⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 157 0 (.blank) (.stay) 166
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 157)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep157]
  rfl
⟩

private theorem rep166 : TypedSKSharedLoop.certificate.representative 166 = ⟨11739, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row166_0 : CertifiedMove := ⟨⟨166, 0, 0, .left, 175⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 166 0 (.blank) (.left) 175
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 166)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep166]
  rfl
⟩

private theorem rep175 : TypedSKSharedLoop.certificate.representative 175 = ⟨11740, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row175_3 : CertifiedMove := ⟨⟨175, 3, 3, .stay, 188⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 175 3 (.sep) (.stay) 188
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 175)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep175]
  rfl
⟩

private theorem rep188 : TypedSKSharedLoop.certificate.representative 188 = ⟨11741, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row188_3 : CertifiedMove := ⟨⟨188, 3, 3, .left, 188⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 188 3 (.sep) (.left) 188
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 188)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep188]
  rfl
⟩

def row188_2 : CertifiedMove := ⟨⟨188, 2, 2, .left, 188⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 188 2 (.bit true) (.left) 188
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 188)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep188]
  rfl
⟩

def row188_1 : CertifiedMove := ⟨⟨188, 1, 1, .left, 188⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 188 1 (.bit false) (.left) 188
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 188)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep188]
  rfl
⟩

def row188_0 : CertifiedMove := ⟨⟨188, 0, 0, .right, 200⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 188 0 (.blank) (.right) 200
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 188)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep188]
  rfl
⟩

private theorem rep200 : TypedSKSharedLoop.certificate.representative 200 = ⟨11742, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row200_3 : CertifiedMove := ⟨⟨200, 3, 3, .stay, 235⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 200 3 (.sep) (.stay) 235
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 200)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep200]
  rfl
⟩

private theorem rep235 : TypedSKSharedLoop.certificate.representative 235 = ⟨81, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row235_3 : CertifiedMove := ⟨⟨235, 3, 3, .stay, 247⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 235 3 (.sep) (.stay) 247
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 235)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep235]
  rfl
⟩

private theorem rep247 : TypedSKSharedLoop.certificate.representative 247 = ⟨4602, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row247_3 : CertifiedMove := ⟨⟨247, 3, 3, .right, 259⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 247 3 (.sep) (.right) 259
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 247)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep247]
  rfl
⟩

private theorem rep259 : TypedSKSharedLoop.certificate.representative 259 = ⟨4601, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row259_3 : CertifiedMove := ⟨⟨259, 3, 3, .stay, 277⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 259 3 (.sep) (.stay) 277
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 259)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep259]
  rfl
⟩

private theorem rep277 : TypedSKSharedLoop.certificate.representative 277 = ⟨4608, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row277_3 : CertifiedMove := ⟨⟨277, 3, 1, .right, 290⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 277 3 (.bit false) (.right) 290
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 277)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep277]
  rfl
⟩

private theorem rep290 : TypedSKSharedLoop.certificate.representative 290 = ⟨4610, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row290_3 : CertifiedMove := ⟨⟨290, 3, 3, .right, 290⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 290 3 (.sep) (.right) 290
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 290)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep290]
  rfl
⟩

def row290_1 : CertifiedMove := ⟨⟨290, 1, 3, .right, 277⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 290 1 (.sep) (.right) 277
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 290)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep290]
  rfl
⟩

def row277_1 : CertifiedMove := ⟨⟨277, 1, 1, .right, 277⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 277 1 (.bit false) (.right) 277
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 277)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep277]
  rfl
⟩

def row290_2 : CertifiedMove := ⟨⟨290, 2, 3, .right, 278⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 290 2 (.sep) (.right) 278
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 290)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep290]
  rfl
⟩

private theorem rep278 : TypedSKSharedLoop.certificate.representative 278 = ⟨4622, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row278_2 : CertifiedMove := ⟨⟨278, 2, 2, .right, 278⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 278 2 (.bit true) (.right) 278
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 278)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep278]
  rfl
⟩

def row278_1 : CertifiedMove := ⟨⟨278, 1, 2, .right, 277⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 278 1 (.bit true) (.right) 277
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 278)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep278]
  rfl
⟩

def row277_2 : CertifiedMove := ⟨⟨277, 2, 1, .right, 278⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 277 2 (.bit false) (.right) 278
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 277)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep277]
  rfl
⟩

def row278_3 : CertifiedMove := ⟨⟨278, 3, 2, .right, 290⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 278 3 (.bit true) (.right) 290
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 278)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep278]
  rfl
⟩

def row290_0 : CertifiedMove := ⟨⟨290, 0, 3, .stay, 289⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 290 0 (.sep) (.stay) 289
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 290)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep290]
  rfl
⟩

private theorem rep289 : TypedSKSharedLoop.certificate.representative 289 = ⟨4611, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row289_3 : CertifiedMove := ⟨⟨289, 3, 3, .stay, 38⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 289 3 (.sep) (.stay) 38
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 289)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep289]
  rfl
⟩

def row38_2 : CertifiedMove := ⟨⟨38, 2, 2, .left, 38⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 38 2 (.bit true) (.left) 38
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 38)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep38]
  rfl
⟩

def row38_1 : CertifiedMove := ⟨⟨38, 1, 1, .left, 38⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 38 1 (.bit false) (.left) 38
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 38)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep38]
  rfl
⟩

def row67_1 : CertifiedMove := ⟨⟨67, 1, 1, .right, 67⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 67 1 (.bit false) (.right) 67
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 67)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep67]
  rfl
⟩

def row110_2 : CertifiedMove := ⟨⟨110, 2, 2, .stay, 117⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 110 2 (.bit true) (.stay) 117
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 110)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep110]
  rfl
⟩

def row117_2 : CertifiedMove := ⟨⟨117, 2, 2, .stay, 125⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 117 2 (.bit true) (.stay) 125
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 117)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep117]
  rfl
⟩

private theorem rep125 : TypedSKSharedLoop.certificate.representative 125 = ⟨11743, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row125_2 : CertifiedMove := ⟨⟨125, 2, 2, .right, 134⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 125 2 (.bit true) (.right) 134
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 125)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep125]
  rfl
⟩

private theorem rep134 : TypedSKSharedLoop.certificate.representative 134 = ⟨11744, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row134_2 : CertifiedMove := ⟨⟨134, 2, 2, .left, 148⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 134 2 (.bit true) (.left) 148
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 134)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep134]
  rfl
⟩

private theorem rep148 : TypedSKSharedLoop.certificate.representative 148 = ⟨11750, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row148_2 : CertifiedMove := ⟨⟨148, 2, 2, .right, 125⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 148 2 (.bit true) (.right) 125
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 148)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep148]
  rfl
⟩

def row134_1 : CertifiedMove := ⟨⟨134, 1, 1, .left, 147⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 134 1 (.bit false) (.left) 147
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 134)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep134]
  rfl
⟩

private theorem rep147 : TypedSKSharedLoop.certificate.representative 147 = ⟨11749, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row147_2 : CertifiedMove := ⟨⟨147, 2, 1, .right, 125⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 147 2 (.bit false) (.right) 125
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 147)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep147]
  rfl
⟩

def row125_1 : CertifiedMove := ⟨⟨125, 1, 1, .right, 134⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 125 1 (.bit false) (.right) 134
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 125)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep125]
  rfl
⟩

def row147_1 : CertifiedMove := ⟨⟨147, 1, 1, .right, 125⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 147 1 (.bit false) (.right) 125
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 147)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep147]
  rfl
⟩

def row148_1 : CertifiedMove := ⟨⟨148, 1, 2, .right, 125⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 148 1 (.bit true) (.right) 125
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 148)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep148]
  rfl
⟩

def row134_3 : CertifiedMove := ⟨⟨134, 3, 3, .left, 149⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 134 3 (.sep) (.left) 149
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 134)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep134]
  rfl
⟩

private theorem rep149 : TypedSKSharedLoop.certificate.representative 149 = ⟨11751, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row149_2 : CertifiedMove := ⟨⟨149, 2, 3, .right, 125⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 149 2 (.sep) (.right) 125
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 149)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep149]
  rfl
⟩

def row125_3 : CertifiedMove := ⟨⟨125, 3, 3, .right, 134⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 125 3 (.sep) (.right) 134
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 125)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep125]
  rfl
⟩

def row134_0 : CertifiedMove := ⟨⟨134, 0, 0, .left, 146⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 134 0 (.blank) (.left) 146
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 134)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep134]
  rfl
⟩

private theorem rep146 : TypedSKSharedLoop.certificate.representative 146 = ⟨11746, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row146_3 : CertifiedMove := ⟨⟨146, 3, 0, .stay, 158⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 146 3 (.blank) (.stay) 158
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 146)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep146]
  rfl
⟩

private theorem rep158 : TypedSKSharedLoop.certificate.representative 158 = ⟨11747, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row158_0 : CertifiedMove := ⟨⟨158, 0, 0, .stay, 167⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 158 0 (.blank) (.stay) 167
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 158)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep158]
  rfl
⟩

private theorem rep167 : TypedSKSharedLoop.certificate.representative 167 = ⟨11752, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row167_0 : CertifiedMove := ⟨⟨167, 0, 0, .left, 176⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 167 0 (.blank) (.left) 176
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 167)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep167]
  rfl
⟩

private theorem rep176 : TypedSKSharedLoop.certificate.representative 176 = ⟨11753, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row176_3 : CertifiedMove := ⟨⟨176, 3, 3, .stay, 189⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 176 3 (.sep) (.stay) 189
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 176)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep176]
  rfl
⟩

private theorem rep189 : TypedSKSharedLoop.certificate.representative 189 = ⟨11754, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row189_3 : CertifiedMove := ⟨⟨189, 3, 3, .left, 189⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 189 3 (.sep) (.left) 189
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 189)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep189]
  rfl
⟩

def row189_2 : CertifiedMove := ⟨⟨189, 2, 2, .left, 189⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 189 2 (.bit true) (.left) 189
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 189)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep189]
  rfl
⟩

def row189_1 : CertifiedMove := ⟨⟨189, 1, 1, .left, 189⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 189 1 (.bit false) (.left) 189
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 189)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep189]
  rfl
⟩

def row189_0 : CertifiedMove := ⟨⟨189, 0, 0, .right, 201⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 189 0 (.blank) (.right) 201
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 189)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep189]
  rfl
⟩

private theorem rep201 : TypedSKSharedLoop.certificate.representative 201 = ⟨11755, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row201_3 : CertifiedMove := ⟨⟨201, 3, 3, .stay, 236⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 201 3 (.sep) (.stay) 236
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 201)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep201]
  rfl
⟩

private theorem rep236 : TypedSKSharedLoop.certificate.representative 236 = ⟨82, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row236_3 : CertifiedMove := ⟨⟨236, 3, 3, .stay, 248⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 236 3 (.sep) (.stay) 248
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 236)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep236]
  rfl
⟩

private theorem rep248 : TypedSKSharedLoop.certificate.representative 248 = ⟨4615, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row248_3 : CertifiedMove := ⟨⟨248, 3, 3, .right, 260⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 248 3 (.sep) (.right) 260
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 248)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep248]
  rfl
⟩

private theorem rep260 : TypedSKSharedLoop.certificate.representative 260 = ⟨4614, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row260_1 : CertifiedMove := ⟨⟨260, 1, 1, .stay, 278⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 260 1 (.bit false) (.stay) 278
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 260)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep260]
  rfl
⟩

def row67_2 : CertifiedMove := ⟨⟨67, 2, 2, .right, 67⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 67 2 (.bit true) (.right) 67
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 67)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep67]
  rfl
⟩

def row260_2 : CertifiedMove := ⟨⟨260, 2, 2, .stay, 278⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 260 2 (.bit true) (.stay) 278
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 260)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep260]
  rfl
⟩

end Roadmap45.NormalFullContinuation
