import ContinuationKernel

set_option autoImplicit false
set_option maxRecDepth 8192

namespace Roadmap45.NormalFullContinuation

open D5.S0.Computability.WordNetwork
open D5.S0.Rewriting
open D5.S0.Computability.BinaryMachine.ControlQuotient
open private compile_cell_move from NormalTail

private theorem rep110 : TypedSKSharedLoop.certificate.representative 110 = ⟨785, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row110_3 : CertifiedMove := ⟨⟨110, 3, 3, .stay, 117⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 110 3 (.sep) (.stay) 117
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 110)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep110]
  rfl
⟩

private theorem rep117 : TypedSKSharedLoop.certificate.representative 117 = ⟨2216, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row117_3 : CertifiedMove := ⟨⟨117, 3, 3, .stay, 126⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 117 3 (.sep) (.stay) 126
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 117)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep117]
  rfl
⟩

private theorem rep126 : TypedSKSharedLoop.certificate.representative 126 = ⟨14809, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row126_3 : CertifiedMove := ⟨⟨126, 3, 3, .left, 126⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 126 3 (.sep) (.left) 126
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 126)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep126]
  rfl
⟩

def row126_1 : CertifiedMove := ⟨⟨126, 1, 1, .left, 126⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 126 1 (.bit false) (.left) 126
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 126)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep126]
  rfl
⟩

def row126_2 : CertifiedMove := ⟨⟨126, 2, 2, .left, 126⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 126 2 (.bit true) (.left) 126
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 126)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep126]
  rfl
⟩

def row126_0 : CertifiedMove := ⟨⟨126, 0, 0, .right, 135⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 126 0 (.blank) (.right) 135
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 126)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep126]
  rfl
⟩

private theorem rep135 : TypedSKSharedLoop.certificate.representative 135 = ⟨14810, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row135_3 : CertifiedMove := ⟨⟨135, 3, 3, .stay, 150⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 135 3 (.sep) (.stay) 150
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 135)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep135]
  rfl
⟩

private theorem rep150 : TypedSKSharedLoop.certificate.representative 150 = ⟨83, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row150_3 : CertifiedMove := ⟨⟨150, 3, 3, .stay, 159⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 150 3 (.sep) (.stay) 159
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 150)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep150]
  rfl
⟩

private theorem rep159 : TypedSKSharedLoop.certificate.representative 159 = ⟨806, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row159_3 : CertifiedMove := ⟨⟨159, 3, 3, .right, 168⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 159 3 (.sep) (.right) 168
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 159)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep159]
  rfl
⟩

private theorem rep168 : TypedSKSharedLoop.certificate.representative 168 = ⟨805, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row168_2 : CertifiedMove := ⟨⟨168, 2, 2, .right, 168⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 168 2 (.bit true) (.right) 168
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 168)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep168]
  rfl
⟩

def row168_1 : CertifiedMove := ⟨⟨168, 1, 1, .right, 168⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 168 1 (.bit false) (.right) 168
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 168)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep168]
  rfl
⟩

def row168_3 : CertifiedMove := ⟨⟨168, 3, 3, .right, 177⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 168 3 (.sep) (.right) 177
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 168)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep168]
  rfl
⟩

private theorem rep177 : TypedSKSharedLoop.certificate.representative 177 = ⟨804, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row177_3 : CertifiedMove := ⟨⟨177, 3, 3, .right, 190⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 177 3 (.sep) (.right) 190
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 177)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep177]
  rfl
⟩

private theorem rep190 : TypedSKSharedLoop.certificate.representative 190 = ⟨803, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row190_1 : CertifiedMove := ⟨⟨190, 1, 1, .stay, 202⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 190 1 (.bit false) (.stay) 202
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 190)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep190]
  rfl
⟩

private theorem rep202 : TypedSKSharedLoop.certificate.representative 202 = ⟨2219, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row202_1 : CertifiedMove := ⟨⟨202, 1, 1, .stay, 237⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 202 1 (.bit false) (.stay) 237
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 202)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep202]
  rfl
⟩

private theorem rep237 : TypedSKSharedLoop.certificate.representative 237 = ⟨11769, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row237_1 : CertifiedMove := ⟨⟨237, 1, 1, .right, 249⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 237 1 (.bit false) (.right) 249
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 237)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep237]
  rfl
⟩

private theorem rep249 : TypedSKSharedLoop.certificate.representative 249 = ⟨11770, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row249_1 : CertifiedMove := ⟨⟨249, 1, 1, .left, 262⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 249 1 (.bit false) (.left) 262
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 249)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep249]
  rfl
⟩

private theorem rep262 : TypedSKSharedLoop.certificate.representative 262 = ⟨11775, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row262_1 : CertifiedMove := ⟨⟨262, 1, 1, .right, 237⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 262 1 (.bit false) (.right) 237
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 262)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep262]
  rfl
⟩

def row249_3 : CertifiedMove := ⟨⟨249, 3, 3, .left, 264⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 249 3 (.sep) (.left) 264
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 249)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep249]
  rfl
⟩

private theorem rep264 : TypedSKSharedLoop.certificate.representative 264 = ⟨11777, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row264_1 : CertifiedMove := ⟨⟨264, 1, 3, .right, 237⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 264 1 (.sep) (.right) 237
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 264)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep264]
  rfl
⟩

def row237_3 : CertifiedMove := ⟨⟨237, 3, 3, .right, 249⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 237 3 (.sep) (.right) 249
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 237)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep237]
  rfl
⟩

def row262_3 : CertifiedMove := ⟨⟨262, 3, 1, .right, 237⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 262 3 (.bit false) (.right) 237
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 262)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep262]
  rfl
⟩

def row264_3 : CertifiedMove := ⟨⟨264, 3, 3, .right, 237⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 264 3 (.sep) (.right) 237
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 264)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep264]
  rfl
⟩

def row249_0 : CertifiedMove := ⟨⟨249, 0, 0, .left, 261⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 249 0 (.blank) (.left) 261
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 249)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep249]
  rfl
⟩

private theorem rep261 : TypedSKSharedLoop.certificate.representative 261 = ⟨11772, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row261_3 : CertifiedMove := ⟨⟨261, 3, 0, .stay, 279⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 261 3 (.blank) (.stay) 279
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 261)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep261]
  rfl
⟩

private theorem rep279 : TypedSKSharedLoop.certificate.representative 279 = ⟨11773, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row279_0 : CertifiedMove := ⟨⟨279, 0, 0, .stay, 291⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 279 0 (.blank) (.stay) 291
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 279)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep279]
  rfl
⟩

private theorem rep291 : TypedSKSharedLoop.certificate.representative 291 = ⟨11778, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row291_0 : CertifiedMove := ⟨⟨291, 0, 0, .left, 301⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 291 0 (.blank) (.left) 301
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 291)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep291]
  rfl
⟩

private theorem rep301 : TypedSKSharedLoop.certificate.representative 301 = ⟨11779, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row301_3 : CertifiedMove := ⟨⟨301, 3, 3, .stay, 311⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 301 3 (.sep) (.stay) 311
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 301)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep301]
  rfl
⟩

private theorem rep311 : TypedSKSharedLoop.certificate.representative 311 = ⟨11780, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row311_3 : CertifiedMove := ⟨⟨311, 3, 3, .left, 311⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 311 3 (.sep) (.left) 311
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 311)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep311]
  rfl
⟩

def row311_1 : CertifiedMove := ⟨⟨311, 1, 1, .left, 311⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 311 1 (.bit false) (.left) 311
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 311)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep311]
  rfl
⟩

def row311_2 : CertifiedMove := ⟨⟨311, 2, 2, .left, 311⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 311 2 (.bit true) (.left) 311
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 311)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep311]
  rfl
⟩

def row311_0 : CertifiedMove := ⟨⟨311, 0, 0, .right, 321⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 311 0 (.blank) (.right) 321
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 311)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep311]
  rfl
⟩

private theorem rep321 : TypedSKSharedLoop.certificate.representative 321 = ⟨11781, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row321_3 : CertifiedMove := ⟨⟨321, 3, 3, .stay, 331⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 321 3 (.sep) (.stay) 331
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 321)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep321]
  rfl
⟩

private theorem rep331 : TypedSKSharedLoop.certificate.representative 331 = ⟨84, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row331_3 : CertifiedMove := ⟨⟨331, 3, 3, .stay, 341⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 331 3 (.sep) (.stay) 341
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 331)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep331]
  rfl
⟩

private theorem rep341 : TypedSKSharedLoop.certificate.representative 341 = ⟨812, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row341_3 : CertifiedMove := ⟨⟨341, 3, 3, .right, 351⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 341 3 (.sep) (.right) 351
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 341)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep341]
  rfl
⟩

private theorem rep351 : TypedSKSharedLoop.certificate.representative 351 = ⟨811, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row351_2 : CertifiedMove := ⟨⟨351, 2, 2, .right, 351⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 351 2 (.bit true) (.right) 351
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 351)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep351]
  rfl
⟩

def row351_1 : CertifiedMove := ⟨⟨351, 1, 1, .right, 351⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 351 1 (.bit false) (.right) 351
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 351)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep351]
  rfl
⟩

def row351_3 : CertifiedMove := ⟨⟨351, 3, 3, .right, 373⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 351 3 (.sep) (.right) 373
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 351)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep351]
  rfl
⟩

private theorem rep373 : TypedSKSharedLoop.certificate.representative 373 = ⟨810, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row373_3 : CertifiedMove := ⟨⟨373, 3, 3, .right, 382⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 373 3 (.sep) (.right) 382
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 373)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep373]
  rfl
⟩

private theorem rep382 : TypedSKSharedLoop.certificate.representative 382 = ⟨809, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row382_1 : CertifiedMove := ⟨⟨382, 1, 1, .stay, 391⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 382 1 (.bit false) (.stay) 391
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 382)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep382]
  rfl
⟩

private theorem rep391 : TypedSKSharedLoop.certificate.representative 391 = ⟨2220, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row391_1 : CertifiedMove := ⟨⟨391, 1, 1, .stay, 237⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 391 1 (.bit false) (.stay) 237
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 391)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep391]
  rfl
⟩

def row382_3 : CertifiedMove := ⟨⟨382, 3, 3, .stay, 391⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 382 3 (.sep) (.stay) 391
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 382)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep382]
  rfl
⟩

def row391_3 : CertifiedMove := ⟨⟨391, 3, 3, .stay, 400⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 391 3 (.sep) (.stay) 400
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 391)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep391]
  rfl
⟩

private theorem rep400 : TypedSKSharedLoop.certificate.representative 400 = ⟨14813, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row400_3 : CertifiedMove := ⟨⟨400, 3, 3, .left, 400⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 400 3 (.sep) (.left) 400
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 400)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep400]
  rfl
⟩

def row400_1 : CertifiedMove := ⟨⟨400, 1, 1, .left, 400⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 400 1 (.bit false) (.left) 400
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 400)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep400]
  rfl
⟩

def row400_2 : CertifiedMove := ⟨⟨400, 2, 2, .left, 400⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 400 2 (.bit true) (.left) 400
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 400)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep400]
  rfl
⟩

def row400_0 : CertifiedMove := ⟨⟨400, 0, 0, .right, 409⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 400 0 (.blank) (.right) 409
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 400)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep400]
  rfl
⟩

private theorem rep409 : TypedSKSharedLoop.certificate.representative 409 = ⟨14814, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row409_3 : CertifiedMove := ⟨⟨409, 3, 3, .stay, 418⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 409 3 (.sep) (.stay) 418
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 409)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep409]
  rfl
⟩

private theorem rep418 : TypedSKSharedLoop.certificate.representative 418 = ⟨85, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row418_3 : CertifiedMove := ⟨⟨418, 3, 3, .stay, 427⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 418 3 (.sep) (.stay) 427
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 418)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep418]
  rfl
⟩

private theorem rep427 : TypedSKSharedLoop.certificate.representative 427 = ⟨819, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row427_3 : CertifiedMove := ⟨⟨427, 3, 3, .right, 438⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 427 3 (.sep) (.right) 438
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 427)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep427]
  rfl
⟩

private theorem rep438 : TypedSKSharedLoop.certificate.representative 438 = ⟨818, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row438_2 : CertifiedMove := ⟨⟨438, 2, 2, .right, 438⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 438 2 (.bit true) (.right) 438
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 438)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep438]
  rfl
⟩

def row438_1 : CertifiedMove := ⟨⟨438, 1, 1, .right, 438⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 438 1 (.bit false) (.right) 438
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 438)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep438]
  rfl
⟩

def row438_3 : CertifiedMove := ⟨⟨438, 3, 3, .right, 459⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 438 3 (.sep) (.right) 459
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 438)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep438]
  rfl
⟩

private theorem rep459 : TypedSKSharedLoop.certificate.representative 459 = ⟨817, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row459_3 : CertifiedMove := ⟨⟨459, 3, 3, .right, 482⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 459 3 (.sep) (.right) 482
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 459)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep459]
  rfl
⟩

private theorem rep482 : TypedSKSharedLoop.certificate.representative 482 = ⟨816, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row482_3 : CertifiedMove := ⟨⟨482, 3, 3, .right, 493⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 482 3 (.sep) (.right) 493
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 482)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep482]
  rfl
⟩

private theorem rep493 : TypedSKSharedLoop.certificate.representative 493 = ⟨815, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row493_1 : CertifiedMove := ⟨⟨493, 1, 1, .stay, 504⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 493 1 (.bit false) (.stay) 504
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 493)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep493]
  rfl
⟩

private theorem rep504 : TypedSKSharedLoop.certificate.representative 504 = ⟨2221, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row504_1 : CertifiedMove := ⟨⟨504, 1, 1, .stay, 515⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 504 1 (.bit false) (.stay) 515
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 504)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep504]
  rfl
⟩

private theorem rep515 : TypedSKSharedLoop.certificate.representative 515 = ⟨11782, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row515_1 : CertifiedMove := ⟨⟨515, 1, 1, .right, 528⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 515 1 (.bit false) (.right) 528
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 515)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep515]
  rfl
⟩

private theorem rep528 : TypedSKSharedLoop.certificate.representative 528 = ⟨11783, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row528_1 : CertifiedMove := ⟨⟨528, 1, 1, .left, 542⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 528 1 (.bit false) (.left) 542
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 528)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep528]
  rfl
⟩

private theorem rep542 : TypedSKSharedLoop.certificate.representative 542 = ⟨11788, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row542_1 : CertifiedMove := ⟨⟨542, 1, 1, .right, 515⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 542 1 (.bit false) (.right) 515
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 542)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep542]
  rfl
⟩

def row528_3 : CertifiedMove := ⟨⟨528, 3, 3, .left, 544⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 528 3 (.sep) (.left) 544
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 528)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep528]
  rfl
⟩

private theorem rep544 : TypedSKSharedLoop.certificate.representative 544 = ⟨11790, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row544_1 : CertifiedMove := ⟨⟨544, 1, 3, .right, 515⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 544 1 (.sep) (.right) 515
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 544)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep544]
  rfl
⟩

def row515_3 : CertifiedMove := ⟨⟨515, 3, 3, .right, 528⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 515 3 (.sep) (.right) 528
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 515)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep515]
  rfl
⟩

def row544_3 : CertifiedMove := ⟨⟨544, 3, 3, .right, 515⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 544 3 (.sep) (.right) 515
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 544)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep544]
  rfl
⟩

def row528_0 : CertifiedMove := ⟨⟨528, 0, 0, .left, 541⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 528 0 (.blank) (.left) 541
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 528)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep528]
  rfl
⟩

private theorem rep541 : TypedSKSharedLoop.certificate.representative 541 = ⟨11785, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row541_3 : CertifiedMove := ⟨⟨541, 3, 0, .stay, 563⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 541 3 (.blank) (.stay) 563
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 541)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep541]
  rfl
⟩

private theorem rep563 : TypedSKSharedLoop.certificate.representative 563 = ⟨11786, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row563_0 : CertifiedMove := ⟨⟨563, 0, 0, .stay, 582⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 563 0 (.blank) (.stay) 582
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 563)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep563]
  rfl
⟩

private theorem rep582 : TypedSKSharedLoop.certificate.representative 582 = ⟨11791, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row582_0 : CertifiedMove := ⟨⟨582, 0, 0, .left, 594⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 582 0 (.blank) (.left) 594
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 582)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep582]
  rfl
⟩

private theorem rep594 : TypedSKSharedLoop.certificate.representative 594 = ⟨11792, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row594_3 : CertifiedMove := ⟨⟨594, 3, 3, .stay, 400⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 594 3 (.sep) (.stay) 400
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 594)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep594]
  rfl
⟩

def row493_3 : CertifiedMove := ⟨⟨493, 3, 3, .stay, 504⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 493 3 (.sep) (.stay) 504
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 493)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep493]
  rfl
⟩

def row504_3 : CertifiedMove := ⟨⟨504, 3, 3, .stay, 516⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 504 3 (.sep) (.stay) 516
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 504)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep504]
  rfl
⟩

private theorem rep516 : TypedSKSharedLoop.certificate.representative 516 = ⟨14817, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row516_3 : CertifiedMove := ⟨⟨516, 3, 3, .left, 516⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 516 3 (.sep) (.left) 516
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 516)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep516]
  rfl
⟩

def row516_1 : CertifiedMove := ⟨⟨516, 1, 1, .left, 516⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 516 1 (.bit false) (.left) 516
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 516)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep516]
  rfl
⟩

def row516_2 : CertifiedMove := ⟨⟨516, 2, 2, .left, 516⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 516 2 (.bit true) (.left) 516
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 516)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep516]
  rfl
⟩

def row516_0 : CertifiedMove := ⟨⟨516, 0, 0, .right, 529⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 516 0 (.blank) (.right) 529
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 516)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep516]
  rfl
⟩

private theorem rep529 : TypedSKSharedLoop.certificate.representative 529 = ⟨14818, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row529_3 : CertifiedMove := ⟨⟨529, 3, 3, .stay, 545⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 529 3 (.sep) (.stay) 545
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 529)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep529]
  rfl
⟩

private theorem rep545 : TypedSKSharedLoop.certificate.representative 545 = ⟨87, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row545_3 : CertifiedMove := ⟨⟨545, 3, 3, .stay, 564⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 545 3 (.sep) (.stay) 564
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 545)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep545]
  rfl
⟩

private theorem rep564 : TypedSKSharedLoop.certificate.representative 564 = ⟨265, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row564_3 : CertifiedMove := ⟨⟨564, 3, 3, .stay, 583⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 564 3 (.sep) (.stay) 583
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 564)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep564]
  rfl
⟩

private theorem rep583 : TypedSKSharedLoop.certificate.representative 583 = ⟨9654, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row583_3 : CertifiedMove := ⟨⟨583, 3, 3, .right, 595⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 583 3 (.sep) (.right) 595
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 583)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep583]
  rfl
⟩

private theorem rep595 : TypedSKSharedLoop.certificate.representative 595 = ⟨9653, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row595_2 : CertifiedMove := ⟨⟨595, 2, 2, .right, 595⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 595 2 (.bit true) (.right) 595
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 595)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep595]
  rfl
⟩

def row595_1 : CertifiedMove := ⟨⟨595, 1, 1, .right, 595⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 595 1 (.bit false) (.right) 595
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 595)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep595]
  rfl
⟩

def row595_3 : CertifiedMove := ⟨⟨595, 3, 3, .right, 606⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 595 3 (.sep) (.right) 606
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 595)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep595]
  rfl
⟩

private theorem rep606 : TypedSKSharedLoop.certificate.representative 606 = ⟨9652, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row606_3 : CertifiedMove := ⟨⟨606, 3, 3, .right, 613⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 606 3 (.sep) (.right) 613
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 606)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep606]
  rfl
⟩

private theorem rep613 : TypedSKSharedLoop.certificate.representative 613 = ⟨9651, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row613_3 : CertifiedMove := ⟨⟨613, 3, 3, .right, 622⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 613 3 (.sep) (.right) 622
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 613)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep613]
  rfl
⟩

private theorem rep622 : TypedSKSharedLoop.certificate.representative 622 = ⟨9650, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row622_3 : CertifiedMove := ⟨⟨622, 3, 3, .stay, 629⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 622 3 (.sep) (.stay) 629
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 622)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep622]
  rfl
⟩

private theorem rep629 : TypedSKSharedLoop.certificate.representative 629 = ⟨9657, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row629_3 : CertifiedMove := ⟨⟨629, 3, 1, .right, 638⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 629 3 (.bit false) (.right) 638
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 629)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep629]
  rfl
⟩

private theorem rep638 : TypedSKSharedLoop.certificate.representative 638 = ⟨9659, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row638_3 : CertifiedMove := ⟨⟨638, 3, 3, .right, 638⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 638 3 (.sep) (.right) 638
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 638)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep638]
  rfl
⟩

def row638_0 : CertifiedMove := ⟨⟨638, 0, 3, .stay, 636⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 638 0 (.sep) (.stay) 636
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 638)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep638]
  rfl
⟩

private theorem rep636 : TypedSKSharedLoop.certificate.representative 636 = ⟨9660, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row636_3 : CertifiedMove := ⟨⟨636, 3, 3, .stay, 645⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 636 3 (.sep) (.stay) 645
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 636)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep636]
  rfl
⟩

private theorem rep645 : TypedSKSharedLoop.certificate.representative 645 = ⟨9661, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row645_3 : CertifiedMove := ⟨⟨645, 3, 3, .left, 645⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 645 3 (.sep) (.left) 645
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 645)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep645]
  rfl
⟩

def row645_1 : CertifiedMove := ⟨⟨645, 1, 1, .left, 645⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 645 1 (.bit false) (.left) 645
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 645)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep645]
  rfl
⟩

def row645_2 : CertifiedMove := ⟨⟨645, 2, 2, .left, 645⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 645 2 (.bit true) (.left) 645
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 645)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep645]
  rfl
⟩

def row645_0 : CertifiedMove := ⟨⟨645, 0, 0, .right, 652⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 645 0 (.blank) (.right) 652
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 645)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep645]
  rfl
⟩

private theorem rep652 : TypedSKSharedLoop.certificate.representative 652 = ⟨9662, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row652_3 : CertifiedMove := ⟨⟨652, 3, 3, .stay, 664⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 652 3 (.sep) (.stay) 664
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 652)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep652]
  rfl
⟩

private theorem rep664 : TypedSKSharedLoop.certificate.representative 664 = ⟨267, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row664_3 : CertifiedMove := ⟨⟨664, 3, 3, .stay, 672⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 664 3 (.sep) (.stay) 672
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 664)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep664]
  rfl
⟩

private theorem rep672 : TypedSKSharedLoop.certificate.representative 672 = ⟨1908, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row672_3 : CertifiedMove := ⟨⟨672, 3, 3, .right, 686⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 672 3 (.sep) (.right) 686
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 672)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep672]
  rfl
⟩

private theorem rep686 : TypedSKSharedLoop.certificate.representative 686 = ⟨1907, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row686_2 : CertifiedMove := ⟨⟨686, 2, 2, .stay, 698⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 686 2 (.bit true) (.stay) 698
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 686)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep686]
  rfl
⟩

private theorem rep698 : TypedSKSharedLoop.certificate.representative 698 = ⟨2403, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row698_2 : CertifiedMove := ⟨⟨698, 2, 2, .stay, 709⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 698 2 (.bit true) (.stay) 709
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 698)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep698]
  rfl
⟩

private theorem rep709 : TypedSKSharedLoop.certificate.representative 709 = ⟨14174, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row709_2 : CertifiedMove := ⟨⟨709, 2, 2, .right, 733⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 709 2 (.bit true) (.right) 733
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 709)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep709]
  rfl
⟩

private theorem rep733 : TypedSKSharedLoop.certificate.representative 733 = ⟨14175, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row733_1 : CertifiedMove := ⟨⟨733, 1, 1, .left, 749⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 733 1 (.bit false) (.left) 749
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 733)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep733]
  rfl
⟩

private theorem rep749 : TypedSKSharedLoop.certificate.representative 749 = ⟨14180, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row749_2 : CertifiedMove := ⟨⟨749, 2, 1, .right, 709⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 749 2 (.bit false) (.right) 709
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 749)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep749]
  rfl
⟩

def row709_1 : CertifiedMove := ⟨⟨709, 1, 1, .right, 733⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 709 1 (.bit false) (.right) 733
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 709)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep709]
  rfl
⟩

def row733_2 : CertifiedMove := ⟨⟨733, 2, 2, .left, 750⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 733 2 (.bit true) (.left) 750
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 733)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep733]
  rfl
⟩

private theorem rep750 : TypedSKSharedLoop.certificate.representative 750 = ⟨14181, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row750_1 : CertifiedMove := ⟨⟨750, 1, 2, .right, 709⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 750 1 (.bit true) (.right) 709
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 750)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep750]
  rfl
⟩

def row749_1 : CertifiedMove := ⟨⟨749, 1, 1, .right, 709⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 749 1 (.bit false) (.right) 709
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 749)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep749]
  rfl
⟩

def row750_2 : CertifiedMove := ⟨⟨750, 2, 2, .right, 709⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 750 2 (.bit true) (.right) 709
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 750)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep750]
  rfl
⟩

def row733_3 : CertifiedMove := ⟨⟨733, 3, 3, .left, 751⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 733 3 (.sep) (.left) 751
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 733)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep733]
  rfl
⟩

private theorem rep751 : TypedSKSharedLoop.certificate.representative 751 = ⟨14182, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row751_1 : CertifiedMove := ⟨⟨751, 1, 3, .right, 709⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 751 1 (.sep) (.right) 709
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 751)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep751]
  rfl
⟩

def row709_3 : CertifiedMove := ⟨⟨709, 3, 3, .right, 733⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 709 3 (.sep) (.right) 733
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 709)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep709]
  rfl
⟩

def row751_3 : CertifiedMove := ⟨⟨751, 3, 3, .right, 709⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 751 3 (.sep) (.right) 709
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 751)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep751]
  rfl
⟩

def row749_3 : CertifiedMove := ⟨⟨749, 3, 1, .right, 709⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 749 3 (.bit false) (.right) 709
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 749)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep749]
  rfl
⟩

def row733_0 : CertifiedMove := ⟨⟨733, 0, 0, .left, 748⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 733 0 (.blank) (.left) 748
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 733)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep733]
  rfl
⟩

private theorem rep748 : TypedSKSharedLoop.certificate.representative 748 = ⟨14177, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row748_3 : CertifiedMove := ⟨⟨748, 3, 0, .stay, 763⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 748 3 (.blank) (.stay) 763
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 748)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep748]
  rfl
⟩

private theorem rep763 : TypedSKSharedLoop.certificate.representative 763 = ⟨14178, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row763_0 : CertifiedMove := ⟨⟨763, 0, 0, .stay, 774⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 763 0 (.blank) (.stay) 774
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 763)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep763]
  rfl
⟩

private theorem rep774 : TypedSKSharedLoop.certificate.representative 774 = ⟨14183, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row774_0 : CertifiedMove := ⟨⟨774, 0, 0, .left, 787⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 774 0 (.blank) (.left) 787
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 774)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep774]
  rfl
⟩

private theorem rep787 : TypedSKSharedLoop.certificate.representative 787 = ⟨14184, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row787_3 : CertifiedMove := ⟨⟨787, 3, 3, .stay, 798⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 787 3 (.sep) (.stay) 798
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 787)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep787]
  rfl
⟩

private theorem rep798 : TypedSKSharedLoop.certificate.representative 798 = ⟨14185, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row798_3 : CertifiedMove := ⟨⟨798, 3, 3, .left, 798⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 798 3 (.sep) (.left) 798
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 798)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep798]
  rfl
⟩

def row798_1 : CertifiedMove := ⟨⟨798, 1, 1, .left, 798⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 798 1 (.bit false) (.left) 798
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 798)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep798]
  rfl
⟩

def row798_2 : CertifiedMove := ⟨⟨798, 2, 2, .left, 798⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 798 2 (.bit true) (.left) 798
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 798)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep798]
  rfl
⟩

def row798_0 : CertifiedMove := ⟨⟨798, 0, 0, .right, 811⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 798 0 (.blank) (.right) 811
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 798)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep798]
  rfl
⟩

private theorem rep811 : TypedSKSharedLoop.certificate.representative 811 = ⟨14186, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row811_3 : CertifiedMove := ⟨⟨811, 3, 3, .stay, 824⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 811 3 (.sep) (.stay) 824
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 811)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep811]
  rfl
⟩

private theorem rep824 : TypedSKSharedLoop.certificate.representative 824 = ⟨269, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row824_3 : CertifiedMove := ⟨⟨824, 3, 3, .stay, 837⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 824 3 (.sep) (.stay) 837
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 824)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep824]
  rfl
⟩

private theorem rep837 : TypedSKSharedLoop.certificate.representative 837 = ⟨1920, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row837_3 : CertifiedMove := ⟨⟨837, 3, 3, .right, 855⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 837 3 (.sep) (.right) 855
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 837)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep837]
  rfl
⟩

private theorem rep855 : TypedSKSharedLoop.certificate.representative 855 = ⟨1919, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row855_1 : CertifiedMove := ⟨⟨855, 1, 1, .stay, 867⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 855 1 (.bit false) (.stay) 867
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 855)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep855]
  rfl
⟩

private theorem rep867 : TypedSKSharedLoop.certificate.representative 867 = ⟨2405, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row867_1 : CertifiedMove := ⟨⟨867, 1, 1, .stay, 886⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 867 1 (.bit false) (.stay) 886
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 867)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep867]
  rfl
⟩

private theorem rep886 : TypedSKSharedLoop.certificate.representative 886 = ⟨14213, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row886_1 : CertifiedMove := ⟨⟨886, 1, 1, .right, 903⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 886 1 (.bit false) (.right) 903
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 886)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep886]
  rfl
⟩

private theorem rep903 : TypedSKSharedLoop.certificate.representative 903 = ⟨14214, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row903_2 : CertifiedMove := ⟨⟨903, 2, 2, .left, 925⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 903 2 (.bit true) (.left) 925
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 903)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep903]
  rfl
⟩

private theorem rep925 : TypedSKSharedLoop.certificate.representative 925 = ⟨14220, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row925_1 : CertifiedMove := ⟨⟨925, 1, 2, .right, 886⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 925 1 (.bit true) (.right) 886
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 925)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep925]
  rfl
⟩

def row886_2 : CertifiedMove := ⟨⟨886, 2, 2, .right, 903⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 886 2 (.bit true) (.right) 903
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 886)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep886]
  rfl
⟩

def row903_1 : CertifiedMove := ⟨⟨903, 1, 1, .left, 924⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 903 1 (.bit false) (.left) 924
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 903)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep903]
  rfl
⟩

private theorem rep924 : TypedSKSharedLoop.certificate.representative 924 = ⟨14219, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row924_2 : CertifiedMove := ⟨⟨924, 2, 1, .right, 886⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 924 2 (.bit false) (.right) 886
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 924)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep924]
  rfl
⟩

def row924_1 : CertifiedMove := ⟨⟨924, 1, 1, .right, 886⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 924 1 (.bit false) (.right) 886
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 924)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep924]
  rfl
⟩

def row925_2 : CertifiedMove := ⟨⟨925, 2, 2, .right, 886⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 925 2 (.bit true) (.right) 886
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 925)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep925]
  rfl
⟩

def row903_3 : CertifiedMove := ⟨⟨903, 3, 3, .left, 926⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 903 3 (.sep) (.left) 926
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 903)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep903]
  rfl
⟩

private theorem rep926 : TypedSKSharedLoop.certificate.representative 926 = ⟨14221, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row926_1 : CertifiedMove := ⟨⟨926, 1, 3, .right, 886⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 926 1 (.sep) (.right) 886
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 926)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep926]
  rfl
⟩

def row886_3 : CertifiedMove := ⟨⟨886, 3, 3, .right, 903⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 886 3 (.sep) (.right) 903
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 886)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep886]
  rfl
⟩

def row926_3 : CertifiedMove := ⟨⟨926, 3, 3, .right, 886⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 926 3 (.sep) (.right) 886
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 926)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep926]
  rfl
⟩

def row924_3 : CertifiedMove := ⟨⟨924, 3, 1, .right, 886⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 924 3 (.bit false) (.right) 886
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 924)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep924]
  rfl
⟩

def row903_0 : CertifiedMove := ⟨⟨903, 0, 0, .left, 923⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 903 0 (.blank) (.left) 923
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 903)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep903]
  rfl
⟩

private theorem rep923 : TypedSKSharedLoop.certificate.representative 923 = ⟨14216, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row923_3 : CertifiedMove := ⟨⟨923, 3, 0, .stay, 943⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 923 3 (.blank) (.stay) 943
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 923)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep923]
  rfl
⟩

private theorem rep943 : TypedSKSharedLoop.certificate.representative 943 = ⟨14217, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row943_0 : CertifiedMove := ⟨⟨943, 0, 0, .stay, 957⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 943 0 (.blank) (.stay) 957
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 943)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep943]
  rfl
⟩

private theorem rep957 : TypedSKSharedLoop.certificate.representative 957 = ⟨14222, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row957_0 : CertifiedMove := ⟨⟨957, 0, 0, .left, 971⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 957 0 (.blank) (.left) 971
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 957)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep957]
  rfl
⟩

private theorem rep971 : TypedSKSharedLoop.certificate.representative 971 = ⟨14223, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row971_3 : CertifiedMove := ⟨⟨971, 3, 3, .stay, 991⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 971 3 (.sep) (.stay) 991
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 971)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep971]
  rfl
⟩

private theorem rep991 : TypedSKSharedLoop.certificate.representative 991 = ⟨14224, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row991_3 : CertifiedMove := ⟨⟨991, 3, 3, .left, 991⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 991 3 (.sep) (.left) 991
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 991)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep991]
  rfl
⟩

def row991_1 : CertifiedMove := ⟨⟨991, 1, 1, .left, 991⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 991 1 (.bit false) (.left) 991
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 991)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep991]
  rfl
⟩

def row991_2 : CertifiedMove := ⟨⟨991, 2, 2, .left, 991⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 991 2 (.bit true) (.left) 991
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 991)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep991]
  rfl
⟩

def row991_0 : CertifiedMove := ⟨⟨991, 0, 0, .right, 1005⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 991 0 (.blank) (.right) 1005
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 991)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep991]
  rfl
⟩

private theorem rep1005 : TypedSKSharedLoop.certificate.representative 1005 = ⟨14225, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1005_3 : CertifiedMove := ⟨⟨1005, 3, 3, .stay, 1019⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1005 3 (.sep) (.stay) 1019
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1005)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1005]
  rfl
⟩

private theorem rep1019 : TypedSKSharedLoop.certificate.representative 1019 = ⟨272, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1019_3 : CertifiedMove := ⟨⟨1019, 3, 3, .stay, 1033⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1019 3 (.sep) (.stay) 1033
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1019)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1019]
  rfl
⟩

private theorem rep1033 : TypedSKSharedLoop.certificate.representative 1033 = ⟨1938, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1033_3 : CertifiedMove := ⟨⟨1033, 3, 3, .right, 1047⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1033 3 (.sep) (.right) 1047
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1033)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1033]
  rfl
⟩

private theorem rep1047 : TypedSKSharedLoop.certificate.representative 1047 = ⟨1937, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1047_2 : CertifiedMove := ⟨⟨1047, 2, 2, .stay, 1059⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1047 2 (.bit true) (.stay) 1059
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1047)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1047]
  rfl
⟩

private theorem rep1059 : TypedSKSharedLoop.certificate.representative 1059 = ⟨2408, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1059_2 : CertifiedMove := ⟨⟨1059, 2, 2, .stay, 1076⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1059 2 (.bit true) (.stay) 1076
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1059)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1059]
  rfl
⟩

private theorem rep1076 : TypedSKSharedLoop.certificate.representative 1076 = ⟨14460, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1076_2 : CertifiedMove := ⟨⟨1076, 2, 2, .right, 1092⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1076 2 (.bit true) (.right) 1092
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1076)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1076]
  rfl
⟩

private theorem rep1092 : TypedSKSharedLoop.certificate.representative 1092 = ⟨14461, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1092_1 : CertifiedMove := ⟨⟨1092, 1, 1, .left, 1134⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1092 1 (.bit false) (.left) 1134
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1092)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1092]
  rfl
⟩

private theorem rep1134 : TypedSKSharedLoop.certificate.representative 1134 = ⟨14466, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1134_2 : CertifiedMove := ⟨⟨1134, 2, 1, .right, 1076⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1134 2 (.bit false) (.right) 1076
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1134)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1134]
  rfl
⟩

def row1076_1 : CertifiedMove := ⟨⟨1076, 1, 1, .right, 1092⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1076 1 (.bit false) (.right) 1092
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1076)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1076]
  rfl
⟩

def row1092_2 : CertifiedMove := ⟨⟨1092, 2, 2, .left, 1135⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1092 2 (.bit true) (.left) 1135
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1092)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1092]
  rfl
⟩

private theorem rep1135 : TypedSKSharedLoop.certificate.representative 1135 = ⟨14467, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1135_1 : CertifiedMove := ⟨⟨1135, 1, 2, .right, 1076⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1135 1 (.bit true) (.right) 1076
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1135)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1135]
  rfl
⟩

def row1134_1 : CertifiedMove := ⟨⟨1134, 1, 1, .right, 1076⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1134 1 (.bit false) (.right) 1076
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1134)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1134]
  rfl
⟩

def row1135_2 : CertifiedMove := ⟨⟨1135, 2, 2, .right, 1076⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1135 2 (.bit true) (.right) 1076
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1135)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1135]
  rfl
⟩

def row1092_3 : CertifiedMove := ⟨⟨1092, 3, 3, .left, 1136⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1092 3 (.sep) (.left) 1136
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1092)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1092]
  rfl
⟩

private theorem rep1136 : TypedSKSharedLoop.certificate.representative 1136 = ⟨14468, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1136_1 : CertifiedMove := ⟨⟨1136, 1, 3, .right, 1076⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1136 1 (.sep) (.right) 1076
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1136)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1136]
  rfl
⟩

def row1076_3 : CertifiedMove := ⟨⟨1076, 3, 3, .right, 1092⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1076 3 (.sep) (.right) 1092
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1076)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1076]
  rfl
⟩

def row1136_3 : CertifiedMove := ⟨⟨1136, 3, 3, .right, 1076⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1136 3 (.sep) (.right) 1076
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1136)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1136]
  rfl
⟩

def row1134_3 : CertifiedMove := ⟨⟨1134, 3, 1, .right, 1076⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1134 3 (.bit false) (.right) 1076
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1134)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1134]
  rfl
⟩

def row1092_0 : CertifiedMove := ⟨⟨1092, 0, 0, .left, 1133⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1092 0 (.blank) (.left) 1133
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1092)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1092]
  rfl
⟩

private theorem rep1133 : TypedSKSharedLoop.certificate.representative 1133 = ⟨14463, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1133_3 : CertifiedMove := ⟨⟨1133, 3, 0, .stay, 1159⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1133 3 (.blank) (.stay) 1159
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1133)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1133]
  rfl
⟩

private theorem rep1159 : TypedSKSharedLoop.certificate.representative 1159 = ⟨14464, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1159_0 : CertifiedMove := ⟨⟨1159, 0, 0, .stay, 1182⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1159 0 (.blank) (.stay) 1182
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1159)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1159]
  rfl
⟩

private theorem rep1182 : TypedSKSharedLoop.certificate.representative 1182 = ⟨14469, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1182_0 : CertifiedMove := ⟨⟨1182, 0, 0, .left, 1197⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1182 0 (.blank) (.left) 1197
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1182)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1182]
  rfl
⟩

private theorem rep1197 : TypedSKSharedLoop.certificate.representative 1197 = ⟨14470, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1197_3 : CertifiedMove := ⟨⟨1197, 3, 3, .stay, 1212⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1197 3 (.sep) (.stay) 1212
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1197)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1197]
  rfl
⟩

private theorem rep1212 : TypedSKSharedLoop.certificate.representative 1212 = ⟨14471, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1212_3 : CertifiedMove := ⟨⟨1212, 3, 3, .left, 1212⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1212 3 (.sep) (.left) 1212
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1212)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1212]
  rfl
⟩

def row1212_1 : CertifiedMove := ⟨⟨1212, 1, 1, .left, 1212⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1212 1 (.bit false) (.left) 1212
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1212)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1212]
  rfl
⟩

def row1212_2 : CertifiedMove := ⟨⟨1212, 2, 2, .left, 1212⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1212 2 (.bit true) (.left) 1212
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1212)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1212]
  rfl
⟩

def row1212_0 : CertifiedMove := ⟨⟨1212, 0, 0, .right, 1226⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1212 0 (.blank) (.right) 1226
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1212)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1212]
  rfl
⟩

private theorem rep1226 : TypedSKSharedLoop.certificate.representative 1226 = ⟨14472, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1226_3 : CertifiedMove := ⟨⟨1226, 3, 3, .stay, 1240⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1226 3 (.sep) (.stay) 1240
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1226)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1226]
  rfl
⟩

private theorem rep1240 : TypedSKSharedLoop.certificate.representative 1240 = ⟨291, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1240_3 : CertifiedMove := ⟨⟨1240, 3, 3, .stay, 1257⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1240 3 (.sep) (.stay) 1257
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1240)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1240]
  rfl
⟩

private theorem rep1257 : TypedSKSharedLoop.certificate.representative 1257 = ⟨10124, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1257_3 : CertifiedMove := ⟨⟨1257, 3, 3, .right, 1272⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1257 3 (.sep) (.right) 1272
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1257)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1257]
  rfl
⟩

private theorem rep1272 : TypedSKSharedLoop.certificate.representative 1272 = ⟨10123, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1272_1 : CertifiedMove := ⟨⟨1272, 1, 1, .right, 1272⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1272 1 (.bit false) (.right) 1272
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1272)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1272]
  rfl
⟩

def row1272_2 : CertifiedMove := ⟨⟨1272, 2, 2, .right, 1272⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1272 2 (.bit true) (.right) 1272
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1272)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1272]
  rfl
⟩

def row1272_3 : CertifiedMove := ⟨⟨1272, 3, 3, .right, 1287⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1272 3 (.sep) (.right) 1287
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1272)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1272]
  rfl
⟩

private theorem rep1287 : TypedSKSharedLoop.certificate.representative 1287 = ⟨10122, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1287_3 : CertifiedMove := ⟨⟨1287, 3, 3, .stay, 1307⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1287 3 (.sep) (.stay) 1307
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1287)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1287]
  rfl
⟩

private theorem rep1307 : TypedSKSharedLoop.certificate.representative 1307 = ⟨10130, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1307_3 : CertifiedMove := ⟨⟨1307, 3, 2, .right, 1329⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1307 3 (.bit true) (.right) 1329
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1307)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1307]
  rfl
⟩

private theorem rep1329 : TypedSKSharedLoop.certificate.representative 1329 = ⟨10118, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1329_3 : CertifiedMove := ⟨⟨1329, 3, 3, .right, 1329⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1329 3 (.sep) (.right) 1329
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1329)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1329]
  rfl
⟩

def row1329_1 : CertifiedMove := ⟨⟨1329, 1, 3, .right, 1306⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1329 1 (.sep) (.right) 1306
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1329)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1329]
  rfl
⟩

private theorem rep1306 : TypedSKSharedLoop.certificate.representative 1306 = ⟨10116, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1306_3 : CertifiedMove := ⟨⟨1306, 3, 1, .right, 1329⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1306 3 (.bit false) (.right) 1329
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1306)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1306]
  rfl
⟩

def row1329_0 : CertifiedMove := ⟨⟨1329, 0, 3, .stay, 1328⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1329 0 (.sep) (.stay) 1328
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1329)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1329]
  rfl
⟩

private theorem rep1328 : TypedSKSharedLoop.certificate.representative 1328 = ⟨10119, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1328_3 : CertifiedMove := ⟨⟨1328, 3, 3, .stay, 1342⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1328 3 (.sep) (.stay) 1342
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1328)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1328]
  rfl
⟩

private theorem rep1342 : TypedSKSharedLoop.certificate.representative 1342 = ⟨10120, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1342_3 : CertifiedMove := ⟨⟨1342, 3, 3, .left, 1342⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1342 3 (.sep) (.left) 1342
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1342)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1342]
  rfl
⟩

def row1342_1 : CertifiedMove := ⟨⟨1342, 1, 1, .left, 1342⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1342 1 (.bit false) (.left) 1342
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1342)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1342]
  rfl
⟩

def row1342_2 : CertifiedMove := ⟨⟨1342, 2, 2, .left, 1342⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1342 2 (.bit true) (.left) 1342
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1342)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1342]
  rfl
⟩

def row1342_0 : CertifiedMove := ⟨⟨1342, 0, 0, .right, 1354⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1342 0 (.blank) (.right) 1354
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1342)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1342]
  rfl
⟩

private theorem rep1354 : TypedSKSharedLoop.certificate.representative 1354 = ⟨10121, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1354_3 : CertifiedMove := ⟨⟨1354, 3, 3, .stay, 1368⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1354 3 (.sep) (.stay) 1368
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1354)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1354]
  rfl
⟩

private theorem rep1368 : TypedSKSharedLoop.certificate.representative 1368 = ⟨284, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1368_3 : CertifiedMove := ⟨⟨1368, 3, 3, .stay, 1379⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1368 3 (.sep) (.stay) 1379
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1368)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1368]
  rfl
⟩

private theorem rep1379 : TypedSKSharedLoop.certificate.representative 1379 = ⟨10030, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1379_3 : CertifiedMove := ⟨⟨1379, 3, 3, .right, 1390⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1379 3 (.sep) (.right) 1390
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1379)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1379]
  rfl
⟩

private theorem rep1390 : TypedSKSharedLoop.certificate.representative 1390 = ⟨10029, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1390_1 : CertifiedMove := ⟨⟨1390, 1, 1, .right, 1390⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1390 1 (.bit false) (.right) 1390
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1390)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1390]
  rfl
⟩

def row1390_2 : CertifiedMove := ⟨⟨1390, 2, 2, .right, 1390⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1390 2 (.bit true) (.right) 1390
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1390)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1390]
  rfl
⟩

def row1390_3 : CertifiedMove := ⟨⟨1390, 3, 3, .right, 1401⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1390 3 (.sep) (.right) 1401
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1390)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1390]
  rfl
⟩

private theorem rep1401 : TypedSKSharedLoop.certificate.representative 1401 = ⟨10028, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1401_2 : CertifiedMove := ⟨⟨1401, 2, 2, .stay, 1416⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1401 2 (.bit true) (.stay) 1416
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1401)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1401]
  rfl
⟩

private theorem rep1416 : TypedSKSharedLoop.certificate.representative 1416 = ⟨10035, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1416_2 : CertifiedMove := ⟨⟨1416, 2, 1, .right, 1417⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1416 2 (.bit false) (.right) 1417
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1416)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1416]
  rfl
⟩

private theorem rep1417 : TypedSKSharedLoop.certificate.representative 1417 = ⟨10049, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1417_3 : CertifiedMove := ⟨⟨1417, 3, 2, .right, 1430⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1417 3 (.bit true) (.right) 1430
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1417)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1417]
  rfl
⟩

private theorem rep1430 : TypedSKSharedLoop.certificate.representative 1430 = ⟨10037, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1430_3 : CertifiedMove := ⟨⟨1430, 3, 3, .right, 1430⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1430 3 (.sep) (.right) 1430
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1430)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1430]
  rfl
⟩

def row1430_1 : CertifiedMove := ⟨⟨1430, 1, 3, .right, 1416⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1430 1 (.sep) (.right) 1416
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1430)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1430]
  rfl
⟩

def row1416_3 : CertifiedMove := ⟨⟨1416, 3, 1, .right, 1430⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1416 3 (.bit false) (.right) 1430
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1416)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1416]
  rfl
⟩

def row1430_0 : CertifiedMove := ⟨⟨1430, 0, 3, .stay, 1429⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1430 0 (.sep) (.stay) 1429
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1430)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1430]
  rfl
⟩

private theorem rep1429 : TypedSKSharedLoop.certificate.representative 1429 = ⟨10038, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1429_3 : CertifiedMove := ⟨⟨1429, 3, 3, .stay, 1453⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1429 3 (.sep) (.stay) 1453
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1429)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1429]
  rfl
⟩

private theorem rep1453 : TypedSKSharedLoop.certificate.representative 1453 = ⟨10039, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1453_3 : CertifiedMove := ⟨⟨1453, 3, 3, .left, 1453⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1453 3 (.sep) (.left) 1453
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1453)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1453]
  rfl
⟩

def row1453_1 : CertifiedMove := ⟨⟨1453, 1, 1, .left, 1453⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1453 1 (.bit false) (.left) 1453
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1453)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1453]
  rfl
⟩

def row1453_2 : CertifiedMove := ⟨⟨1453, 2, 2, .left, 1453⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1453 2 (.bit true) (.left) 1453
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1453)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1453]
  rfl
⟩

def row1453_0 : CertifiedMove := ⟨⟨1453, 0, 0, .right, 1464⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1453 0 (.blank) (.right) 1464
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1453)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1453]
  rfl
⟩

private theorem rep1464 : TypedSKSharedLoop.certificate.representative 1464 = ⟨10040, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1464_3 : CertifiedMove := ⟨⟨1464, 3, 3, .stay, 1481⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1464 3 (.sep) (.stay) 1481
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1464)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1464]
  rfl
⟩

private theorem rep1481 : TypedSKSharedLoop.certificate.representative 1481 = ⟨281, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1481_3 : CertifiedMove := ⟨⟨1481, 3, 3, .stay, 1491⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1481 3 (.sep) (.stay) 1491
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1481)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1481]
  rfl
⟩

private theorem rep1491 : TypedSKSharedLoop.certificate.representative 1491 = ⟨9665, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1491_3 : CertifiedMove := ⟨⟨1491, 3, 3, .right, 1501⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1491 3 (.sep) (.right) 1501
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1491)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1491]
  rfl
⟩

private theorem rep1501 : TypedSKSharedLoop.certificate.representative 1501 = ⟨9664, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1501_1 : CertifiedMove := ⟨⟨1501, 1, 1, .right, 1501⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1501 1 (.bit false) (.right) 1501
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1501)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1501]
  rfl
⟩

def row1501_2 : CertifiedMove := ⟨⟨1501, 2, 2, .right, 1501⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1501 2 (.bit true) (.right) 1501
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1501)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1501]
  rfl
⟩

def row1501_3 : CertifiedMove := ⟨⟨1501, 3, 3, .right, 1510⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1501 3 (.sep) (.right) 1510
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1501)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1501]
  rfl
⟩

private theorem rep1510 : TypedSKSharedLoop.certificate.representative 1510 = ⟨9663, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1510_1 : CertifiedMove := ⟨⟨1510, 1, 1, .stay, 637⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1510 1 (.bit false) (.stay) 637
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1510)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1510]
  rfl
⟩

private theorem rep637 : TypedSKSharedLoop.certificate.representative 637 = ⟨9658, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row637_1 : CertifiedMove := ⟨⟨637, 1, 2, .right, 629⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 637 1 (.bit true) (.right) 629
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 637)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep637]
  rfl
⟩

def row629_2 : CertifiedMove := ⟨⟨629, 2, 1, .right, 637⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 629 2 (.bit false) (.right) 637
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 629)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep629]
  rfl
⟩

def row637_3 : CertifiedMove := ⟨⟨637, 3, 2, .right, 638⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 637 3 (.bit true) (.right) 638
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 637)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep637]
  rfl
⟩

def row638_1 : CertifiedMove := ⟨⟨638, 1, 3, .right, 629⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 638 1 (.sep) (.right) 629
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 638)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep638]
  rfl
⟩

def row686_1 : CertifiedMove := ⟨⟨686, 1, 1, .stay, 698⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 686 1 (.bit false) (.stay) 698
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 686)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep686]
  rfl
⟩

def row698_1 : CertifiedMove := ⟨⟨698, 1, 1, .stay, 708⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 698 1 (.bit false) (.stay) 708
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 698)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep698]
  rfl
⟩

private theorem rep708 : TypedSKSharedLoop.certificate.representative 708 = ⟨14161, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row708_1 : CertifiedMove := ⟨⟨708, 1, 1, .right, 732⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 708 1 (.bit false) (.right) 732
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 708)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep708]
  rfl
⟩

private theorem rep732 : TypedSKSharedLoop.certificate.representative 732 = ⟨14162, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row732_2 : CertifiedMove := ⟨⟨732, 2, 2, .left, 746⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 732 2 (.bit true) (.left) 746
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 732)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep732]
  rfl
⟩

private theorem rep746 : TypedSKSharedLoop.certificate.representative 746 = ⟨14168, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row746_1 : CertifiedMove := ⟨⟨746, 1, 2, .right, 708⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 746 1 (.bit true) (.right) 708
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 746)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep746]
  rfl
⟩

def row708_2 : CertifiedMove := ⟨⟨708, 2, 2, .right, 732⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 708 2 (.bit true) (.right) 732
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 708)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep708]
  rfl
⟩

def row732_1 : CertifiedMove := ⟨⟨732, 1, 1, .left, 745⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 732 1 (.bit false) (.left) 745
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 732)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep732]
  rfl
⟩

private theorem rep745 : TypedSKSharedLoop.certificate.representative 745 = ⟨14167, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row745_2 : CertifiedMove := ⟨⟨745, 2, 1, .right, 708⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 745 2 (.bit false) (.right) 708
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 745)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep745]
  rfl
⟩

def row745_1 : CertifiedMove := ⟨⟨745, 1, 1, .right, 708⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 745 1 (.bit false) (.right) 708
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 745)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep745]
  rfl
⟩

def row746_2 : CertifiedMove := ⟨⟨746, 2, 2, .right, 708⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 746 2 (.bit true) (.right) 708
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 746)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep746]
  rfl
⟩

def row732_3 : CertifiedMove := ⟨⟨732, 3, 3, .left, 747⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 732 3 (.sep) (.left) 747
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 732)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep732]
  rfl
⟩

private theorem rep747 : TypedSKSharedLoop.certificate.representative 747 = ⟨14169, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row747_1 : CertifiedMove := ⟨⟨747, 1, 3, .right, 708⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 747 1 (.sep) (.right) 708
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 747)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep747]
  rfl
⟩

def row708_3 : CertifiedMove := ⟨⟨708, 3, 3, .right, 732⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 708 3 (.sep) (.right) 732
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 708)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep708]
  rfl
⟩

def row746_3 : CertifiedMove := ⟨⟨746, 3, 2, .right, 708⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 746 3 (.bit true) (.right) 708
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 746)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep746]
  rfl
⟩

def row747_2 : CertifiedMove := ⟨⟨747, 2, 3, .right, 708⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 747 2 (.sep) (.right) 708
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 747)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep747]
  rfl
⟩

def row747_3 : CertifiedMove := ⟨⟨747, 3, 3, .right, 708⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 747 3 (.sep) (.right) 708
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 747)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep747]
  rfl
⟩

def row745_3 : CertifiedMove := ⟨⟨745, 3, 1, .right, 708⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 745 3 (.bit false) (.right) 708
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 745)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep745]
  rfl
⟩

def row732_0 : CertifiedMove := ⟨⟨732, 0, 0, .left, 744⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 732 0 (.blank) (.left) 744
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 732)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep732]
  rfl
⟩

private theorem rep744 : TypedSKSharedLoop.certificate.representative 744 = ⟨14164, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row744_3 : CertifiedMove := ⟨⟨744, 3, 0, .stay, 762⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 744 3 (.blank) (.stay) 762
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 744)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep744]
  rfl
⟩

private theorem rep762 : TypedSKSharedLoop.certificate.representative 762 = ⟨14165, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row762_0 : CertifiedMove := ⟨⟨762, 0, 0, .stay, 773⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 762 0 (.blank) (.stay) 773
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 762)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep762]
  rfl
⟩

private theorem rep773 : TypedSKSharedLoop.certificate.representative 773 = ⟨14170, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row773_0 : CertifiedMove := ⟨⟨773, 0, 0, .left, 786⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 773 0 (.blank) (.left) 786
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 773)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep773]
  rfl
⟩

private theorem rep786 : TypedSKSharedLoop.certificate.representative 786 = ⟨14171, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row786_3 : CertifiedMove := ⟨⟨786, 3, 3, .stay, 797⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 786 3 (.sep) (.stay) 797
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 786)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep786]
  rfl
⟩

private theorem rep797 : TypedSKSharedLoop.certificate.representative 797 = ⟨14172, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row797_3 : CertifiedMove := ⟨⟨797, 3, 3, .left, 797⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 797 3 (.sep) (.left) 797
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 797)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep797]
  rfl
⟩

def row797_1 : CertifiedMove := ⟨⟨797, 1, 1, .left, 797⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 797 1 (.bit false) (.left) 797
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 797)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep797]
  rfl
⟩

def row797_2 : CertifiedMove := ⟨⟨797, 2, 2, .left, 797⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 797 2 (.bit true) (.left) 797
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 797)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep797]
  rfl
⟩

end Roadmap45.NormalFullContinuation
