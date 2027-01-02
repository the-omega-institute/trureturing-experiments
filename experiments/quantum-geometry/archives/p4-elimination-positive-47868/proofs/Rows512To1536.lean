import ContinuationKernel

set_option autoImplicit false
set_option maxRecDepth 8192

namespace Roadmap45.NormalFullContinuation

open D5.S0.Computability.WordNetwork
open D5.S0.Rewriting
open D5.S0.Computability.BinaryMachine.ControlQuotient
open private compile_cell_move from NormalTail

private theorem rep229 : TypedSKSharedLoop.certificate.representative 229 = ⟨10996, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row229_2 : CertifiedMove := ⟨⟨229, 2, 2, .right, 184⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 229 2 (.bit true) (.right) 184
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 229)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep229]
  rfl
⟩

private theorem rep197 : TypedSKSharedLoop.certificate.representative 197 = ⟨10990, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row197_3 : CertifiedMove := ⟨⟨197, 3, 3, .left, 230⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 197 3 (.sep) (.left) 230
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 197)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep197]
  rfl
⟩

private theorem rep230 : TypedSKSharedLoop.certificate.representative 230 = ⟨10997, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row230_2 : CertifiedMove := ⟨⟨230, 2, 3, .right, 184⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 230 2 (.sep) (.right) 184
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 230)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep230]
  rfl
⟩

private theorem rep184 : TypedSKSharedLoop.certificate.representative 184 = ⟨10989, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row184_3 : CertifiedMove := ⟨⟨184, 3, 3, .right, 197⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 184 3 (.sep) (.right) 197
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 184)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep184]
  rfl
⟩

def row230_3 : CertifiedMove := ⟨⟨230, 3, 3, .right, 184⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 230 3 (.sep) (.right) 184
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 230)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep230]
  rfl
⟩

def row197_0 : CertifiedMove := ⟨⟨197, 0, 0, .left, 227⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 197 0 (.blank) (.left) 227
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 197)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep197]
  rfl
⟩

private theorem rep227 : TypedSKSharedLoop.certificate.representative 227 = ⟨10992, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row227_3 : CertifiedMove := ⟨⟨227, 3, 0, .stay, 245⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 227 3 (.blank) (.stay) 245
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 227)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep227]
  rfl
⟩

private theorem rep245 : TypedSKSharedLoop.certificate.representative 245 = ⟨10993, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row245_0 : CertifiedMove := ⟨⟨245, 0, 0, .stay, 257⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 245 0 (.blank) (.stay) 257
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 245)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep245]
  rfl
⟩

private theorem rep257 : TypedSKSharedLoop.certificate.representative 257 = ⟨10998, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row257_0 : CertifiedMove := ⟨⟨257, 0, 0, .left, 275⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 257 0 (.blank) (.left) 275
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 257)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep257]
  rfl
⟩

private theorem rep275 : TypedSKSharedLoop.certificate.representative 275 = ⟨10999, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row275_3 : CertifiedMove := ⟨⟨275, 3, 3, .stay, 287⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 275 3 (.sep) (.stay) 287
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 275)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep275]
  rfl
⟩

private theorem rep287 : TypedSKSharedLoop.certificate.representative 287 = ⟨11000, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row287_3 : CertifiedMove := ⟨⟨287, 3, 3, .left, 287⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 287 3 (.sep) (.left) 287
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 287)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep287]
  rfl
⟩

def row287_2 : CertifiedMove := ⟨⟨287, 2, 2, .left, 287⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 287 2 (.bit true) (.left) 287
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 287)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep287]
  rfl
⟩

def row287_1 : CertifiedMove := ⟨⟨287, 1, 1, .left, 287⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 287 1 (.bit false) (.left) 287
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 287)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep287]
  rfl
⟩

def row287_0 : CertifiedMove := ⟨⟨287, 0, 0, .right, 299⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 287 0 (.blank) (.right) 299
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 287)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep287]
  rfl
⟩

private theorem rep299 : TypedSKSharedLoop.certificate.representative 299 = ⟨11001, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row299_3 : CertifiedMove := ⟨⟨299, 3, 3, .stay, 309⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 299 3 (.sep) (.stay) 309
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 299)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep299]
  rfl
⟩

private theorem rep309 : TypedSKSharedLoop.certificate.representative 309 = ⟨24, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row309_3 : CertifiedMove := ⟨⟨309, 3, 3, .stay, 319⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 309 3 (.sep) (.stay) 319
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 309)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep309]
  rfl
⟩

private theorem rep319 : TypedSKSharedLoop.certificate.representative 319 = ⟨2902, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row319_3 : CertifiedMove := ⟨⟨319, 3, 3, .right, 329⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 319 3 (.sep) (.right) 329
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 319)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep319]
  rfl
⟩

private theorem rep329 : TypedSKSharedLoop.certificate.representative 329 = ⟨2901, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row329_1 : CertifiedMove := ⟨⟨329, 1, 1, .right, 329⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 329 1 (.bit false) (.right) 329
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 329)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep329]
  rfl
⟩

def row329_2 : CertifiedMove := ⟨⟨329, 2, 2, .right, 329⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 329 2 (.bit true) (.right) 329
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 329)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep329]
  rfl
⟩

def row329_3 : CertifiedMove := ⟨⟨329, 3, 3, .right, 339⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 329 3 (.sep) (.right) 339
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 329)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep329]
  rfl
⟩

private theorem rep339 : TypedSKSharedLoop.certificate.representative 339 = ⟨2900, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row339_3 : CertifiedMove := ⟨⟨339, 3, 3, .stay, 349⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 339 3 (.sep) (.stay) 349
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 339)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep339]
  rfl
⟩

private theorem rep349 : TypedSKSharedLoop.certificate.representative 349 = ⟨2907, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row349_3 : CertifiedMove := ⟨⟨349, 3, 1, .right, 372⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 349 3 (.bit false) (.right) 372
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 349)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep349]
  rfl
⟩

private theorem rep372 : TypedSKSharedLoop.certificate.representative 372 = ⟨2909, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row372_3 : CertifiedMove := ⟨⟨372, 3, 3, .right, 372⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 372 3 (.sep) (.right) 372
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 372)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep372]
  rfl
⟩

def row372_0 : CertifiedMove := ⟨⟨372, 0, 3, .stay, 371⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 372 0 (.sep) (.stay) 371
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 372)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep372]
  rfl
⟩

private theorem rep371 : TypedSKSharedLoop.certificate.representative 371 = ⟨2910, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row371_3 : CertifiedMove := ⟨⟨371, 3, 3, .stay, 381⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 371 3 (.sep) (.stay) 381
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 371)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep371]
  rfl
⟩

private theorem rep381 : TypedSKSharedLoop.certificate.representative 381 = ⟨2911, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row381_3 : CertifiedMove := ⟨⟨381, 3, 3, .left, 381⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 381 3 (.sep) (.left) 381
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 381)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep381]
  rfl
⟩

def row381_1 : CertifiedMove := ⟨⟨381, 1, 1, .left, 381⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 381 1 (.bit false) (.left) 381
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 381)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep381]
  rfl
⟩

def row381_2 : CertifiedMove := ⟨⟨381, 2, 2, .left, 381⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 381 2 (.bit true) (.left) 381
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 381)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep381]
  rfl
⟩

def row381_0 : CertifiedMove := ⟨⟨381, 0, 0, .right, 390⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 381 0 (.blank) (.right) 390
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 381)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep381]
  rfl
⟩

private theorem rep390 : TypedSKSharedLoop.certificate.representative 390 = ⟨2912, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row390_3 : CertifiedMove := ⟨⟨390, 3, 3, .stay, 399⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 390 3 (.sep) (.stay) 399
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 390)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep390]
  rfl
⟩

private theorem rep399 : TypedSKSharedLoop.certificate.representative 399 = ⟨17, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row399_3 : CertifiedMove := ⟨⟨399, 3, 3, .stay, 408⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 399 3 (.sep) (.stay) 408
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 399)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep399]
  rfl
⟩

private theorem rep408 : TypedSKSharedLoop.certificate.representative 408 = ⟨2834, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row408_3 : CertifiedMove := ⟨⟨408, 3, 3, .right, 417⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 408 3 (.sep) (.right) 417
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 408)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep408]
  rfl
⟩

private theorem rep417 : TypedSKSharedLoop.certificate.representative 417 = ⟨2833, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row417_1 : CertifiedMove := ⟨⟨417, 1, 1, .right, 417⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 417 1 (.bit false) (.right) 417
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 417)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep417]
  rfl
⟩

def row417_2 : CertifiedMove := ⟨⟨417, 2, 2, .right, 417⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 417 2 (.bit true) (.right) 417
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 417)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep417]
  rfl
⟩

def row417_3 : CertifiedMove := ⟨⟨417, 3, 3, .right, 426⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 417 3 (.sep) (.right) 426
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 417)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep417]
  rfl
⟩

private theorem rep426 : TypedSKSharedLoop.certificate.representative 426 = ⟨2832, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row426_1 : CertifiedMove := ⟨⟨426, 1, 1, .stay, 437⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 426 1 (.bit false) (.stay) 437
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 426)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep426]
  rfl
⟩

private theorem rep437 : TypedSKSharedLoop.certificate.representative 437 = ⟨2840, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row437_1 : CertifiedMove := ⟨⟨437, 1, 2, .right, 457⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 437 1 (.bit true) (.right) 457
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 437)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep437]
  rfl
⟩

private theorem rep457 : TypedSKSharedLoop.certificate.representative 457 = ⟨2839, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row457_3 : CertifiedMove := ⟨⟨457, 3, 1, .right, 458⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 457 3 (.bit false) (.right) 458
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 457)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep457]
  rfl
⟩

private theorem rep458 : TypedSKSharedLoop.certificate.representative 458 = ⟨2841, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row458_3 : CertifiedMove := ⟨⟨458, 3, 3, .right, 458⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 458 3 (.sep) (.right) 458
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 458)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep458]
  rfl
⟩

def row458_0 : CertifiedMove := ⟨⟨458, 0, 3, .stay, 456⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 458 0 (.sep) (.stay) 456
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 458)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep458]
  rfl
⟩

private theorem rep456 : TypedSKSharedLoop.certificate.representative 456 = ⟨2842, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row456_3 : CertifiedMove := ⟨⟨456, 3, 3, .stay, 481⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 456 3 (.sep) (.stay) 481
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 456)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep456]
  rfl
⟩

private theorem rep481 : TypedSKSharedLoop.certificate.representative 481 = ⟨2843, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row481_3 : CertifiedMove := ⟨⟨481, 3, 3, .left, 481⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 481 3 (.sep) (.left) 481
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 481)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep481]
  rfl
⟩

def row481_1 : CertifiedMove := ⟨⟨481, 1, 1, .left, 481⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 481 1 (.bit false) (.left) 481
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 481)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep481]
  rfl
⟩

def row481_2 : CertifiedMove := ⟨⟨481, 2, 2, .left, 481⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 481 2 (.bit true) (.left) 481
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 481)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep481]
  rfl
⟩

def row481_0 : CertifiedMove := ⟨⟨481, 0, 0, .right, 492⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 481 0 (.blank) (.right) 492
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 481)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep481]
  rfl
⟩

private theorem rep492 : TypedSKSharedLoop.certificate.representative 492 = ⟨2844, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row492_3 : CertifiedMove := ⟨⟨492, 3, 3, .stay, 503⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 492 3 (.sep) (.stay) 503
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 492)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep492]
  rfl
⟩

private theorem rep503 : TypedSKSharedLoop.certificate.representative 503 = ⟨14, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row503_3 : CertifiedMove := ⟨⟨503, 3, 3, .stay, 514⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 503 3 (.sep) (.stay) 514
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 503)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep503]
  rfl
⟩

private theorem rep514 : TypedSKSharedLoop.certificate.representative 514 = ⟨2456, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row514_3 : CertifiedMove := ⟨⟨514, 3, 3, .right, 527⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 514 3 (.sep) (.right) 527
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 514)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep514]
  rfl
⟩

private theorem rep527 : TypedSKSharedLoop.certificate.representative 527 = ⟨2455, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row527_1 : CertifiedMove := ⟨⟨527, 1, 1, .right, 527⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 527 1 (.bit false) (.right) 527
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 527)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep527]
  rfl
⟩

def row527_2 : CertifiedMove := ⟨⟨527, 2, 2, .right, 527⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 527 2 (.bit true) (.right) 527
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 527)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep527]
  rfl
⟩

def row527_3 : CertifiedMove := ⟨⟨527, 3, 3, .right, 540⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 527 3 (.sep) (.right) 540
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 527)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep527]
  rfl
⟩

private theorem rep540 : TypedSKSharedLoop.certificate.representative 540 = ⟨2454, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row540_2 : CertifiedMove := ⟨⟨540, 2, 2, .stay, 562⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 540 2 (.bit true) (.stay) 562
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 540)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep540]
  rfl
⟩

private theorem rep562 : TypedSKSharedLoop.certificate.representative 562 = ⟨2462, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row562_2 : CertifiedMove := ⟨⟨562, 2, 2, .right, 562⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 562 2 (.bit true) (.right) 562
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 562)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep562]
  rfl
⟩

def row562_1 : CertifiedMove := ⟨⟨562, 1, 2, .right, 556⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 562 1 (.bit true) (.right) 556
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 562)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep562]
  rfl
⟩

private theorem rep556 : TypedSKSharedLoop.certificate.representative 556 = ⟨2448, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row556_3 : CertifiedMove := ⟨⟨556, 3, 1, .right, 570⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 556 3 (.bit false) (.right) 570
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 556)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep556]
  rfl
⟩

private theorem rep570 : TypedSKSharedLoop.certificate.representative 570 = ⟨2450, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row570_3 : CertifiedMove := ⟨⟨570, 3, 3, .right, 570⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 570 3 (.sep) (.right) 570
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 570)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep570]
  rfl
⟩

def row570_0 : CertifiedMove := ⟨⟨570, 0, 3, .stay, 569⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 570 0 (.sep) (.stay) 569
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 570)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep570]
  rfl
⟩

private theorem rep569 : TypedSKSharedLoop.certificate.representative 569 = ⟨2451, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row569_3 : CertifiedMove := ⟨⟨569, 3, 3, .stay, 588⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 569 3 (.sep) (.stay) 588
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 569)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep569]
  rfl
⟩

private theorem rep588 : TypedSKSharedLoop.certificate.representative 588 = ⟨2452, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row588_3 : CertifiedMove := ⟨⟨588, 3, 3, .left, 588⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 588 3 (.sep) (.left) 588
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 588)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep588]
  rfl
⟩

def row588_1 : CertifiedMove := ⟨⟨588, 1, 1, .left, 588⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 588 1 (.bit false) (.left) 588
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 588)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep588]
  rfl
⟩

def row588_2 : CertifiedMove := ⟨⟨588, 2, 2, .left, 588⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 588 2 (.bit true) (.left) 588
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 588)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep588]
  rfl
⟩

def row588_0 : CertifiedMove := ⟨⟨588, 0, 0, .right, 600⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 588 0 (.blank) (.right) 600
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 588)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep588]
  rfl
⟩

private theorem rep600 : TypedSKSharedLoop.certificate.representative 600 = ⟨2453, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row600_3 : CertifiedMove := ⟨⟨600, 3, 3, .stay, 0⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 600 3 (.sep) (.stay) 0
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 600)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep600]
  rfl
⟩

private theorem rep2 : TypedSKSharedLoop.certificate.representative 2 = ⟨305, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row2_1 : CertifiedMove := ⟨⟨2, 1, 1, .stay, 3⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 2 1 (.bit false) (.stay) 3
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 2)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep2]
  rfl
⟩

private theorem rep3 : TypedSKSharedLoop.certificate.representative 3 = ⟨2136, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row3_1 : CertifiedMove := ⟨⟨3, 1, 1, .stay, 4⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 3 1 (.bit false) (.stay) 4
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 3)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep3]
  rfl
⟩

private theorem rep4 : TypedSKSharedLoop.certificate.representative 4 = ⟨10690, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row4_1 : CertifiedMove := ⟨⟨4, 1, 1, .right, 7⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 4 1 (.bit false) (.right) 7
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 4)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep4]
  rfl
⟩

private theorem rep7 : TypedSKSharedLoop.certificate.representative 7 = ⟨10691, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row7_1 : CertifiedMove := ⟨⟨7, 1, 1, .left, 11⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 7 1 (.bit false) (.left) 11
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 7)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep7]
  rfl
⟩

private theorem rep11 : TypedSKSharedLoop.certificate.representative 11 = ⟨10696, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row11_1 : CertifiedMove := ⟨⟨11, 1, 1, .right, 4⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 11 1 (.bit false) (.right) 4
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 11)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep11]
  rfl
⟩

def row7_2 : CertifiedMove := ⟨⟨7, 2, 2, .left, 12⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 7 2 (.bit true) (.left) 12
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 7)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep7]
  rfl
⟩

private theorem rep12 : TypedSKSharedLoop.certificate.representative 12 = ⟨10697, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row12_1 : CertifiedMove := ⟨⟨12, 1, 2, .right, 4⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 12 1 (.bit true) (.right) 4
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 12)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep12]
  rfl
⟩

def row4_2 : CertifiedMove := ⟨⟨4, 2, 2, .right, 7⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 4 2 (.bit true) (.right) 7
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 4)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep4]
  rfl
⟩

def row11_2 : CertifiedMove := ⟨⟨11, 2, 1, .right, 4⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 11 2 (.bit false) (.right) 4
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 11)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep11]
  rfl
⟩

def row12_2 : CertifiedMove := ⟨⟨12, 2, 2, .right, 4⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 12 2 (.bit true) (.right) 4
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 12)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep12]
  rfl
⟩

def row7_3 : CertifiedMove := ⟨⟨7, 3, 3, .left, 13⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 7 3 (.sep) (.left) 13
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 7)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep7]
  rfl
⟩

private theorem rep13 : TypedSKSharedLoop.certificate.representative 13 = ⟨10698, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row13_2 : CertifiedMove := ⟨⟨13, 2, 3, .right, 4⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 13 2 (.sep) (.right) 4
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 13)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep13]
  rfl
⟩

def row4_3 : CertifiedMove := ⟨⟨4, 3, 3, .right, 7⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 4 3 (.sep) (.right) 7
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 4)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep4]
  rfl
⟩

def row12_3 : CertifiedMove := ⟨⟨12, 3, 2, .right, 4⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 12 3 (.bit true) (.right) 4
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 12)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep12]
  rfl
⟩

def row13_1 : CertifiedMove := ⟨⟨13, 1, 3, .right, 4⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 13 1 (.sep) (.right) 4
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 13)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep13]
  rfl
⟩

def row13_3 : CertifiedMove := ⟨⟨13, 3, 3, .right, 4⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 13 3 (.sep) (.right) 4
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 13)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep13]
  rfl
⟩

def row7_0 : CertifiedMove := ⟨⟨7, 0, 0, .left, 10⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 7 0 (.blank) (.left) 10
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 7)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep7]
  rfl
⟩

private theorem rep10 : TypedSKSharedLoop.certificate.representative 10 = ⟨10693, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row10_3 : CertifiedMove := ⟨⟨10, 3, 0, .stay, 19⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 10 3 (.blank) (.stay) 19
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 10)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep10]
  rfl
⟩

private theorem rep19 : TypedSKSharedLoop.certificate.representative 19 = ⟨10694, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row19_0 : CertifiedMove := ⟨⟨19, 0, 0, .stay, 22⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 19 0 (.blank) (.stay) 22
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 19)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep19]
  rfl
⟩

private theorem rep22 : TypedSKSharedLoop.certificate.representative 22 = ⟨10699, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row22_0 : CertifiedMove := ⟨⟨22, 0, 0, .left, 25⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 22 0 (.blank) (.left) 25
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 22)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep22]
  rfl
⟩

private theorem rep25 : TypedSKSharedLoop.certificate.representative 25 = ⟨10700, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row25_3 : CertifiedMove := ⟨⟨25, 3, 3, .stay, 28⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 25 3 (.sep) (.stay) 28
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 25)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep25]
  rfl
⟩

private theorem rep28 : TypedSKSharedLoop.certificate.representative 28 = ⟨10701, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row28_3 : CertifiedMove := ⟨⟨28, 3, 3, .left, 28⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 28 3 (.sep) (.left) 28
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 28)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep28]
  rfl
⟩

def row28_1 : CertifiedMove := ⟨⟨28, 1, 1, .left, 28⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 28 1 (.bit false) (.left) 28
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 28)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep28]
  rfl
⟩

def row28_2 : CertifiedMove := ⟨⟨28, 2, 2, .left, 28⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 28 2 (.bit true) (.left) 28
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 28)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep28]
  rfl
⟩

def row28_0 : CertifiedMove := ⟨⟨28, 0, 0, .right, 31⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 28 0 (.blank) (.right) 31
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 28)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep28]
  rfl
⟩

private theorem rep31 : TypedSKSharedLoop.certificate.representative 31 = ⟨10702, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row31_3 : CertifiedMove := ⟨⟨31, 3, 3, .stay, 34⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 31 3 (.sep) (.stay) 34
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 31)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep31]
  rfl
⟩

private theorem rep34 : TypedSKSharedLoop.certificate.representative 34 = ⟨1, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row34_3 : CertifiedMove := ⟨⟨34, 3, 3, .stay, 39⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 34 3 (.sep) (.stay) 39
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 34)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep34]
  rfl
⟩

private theorem rep39 : TypedSKSharedLoop.certificate.representative 39 = ⟨312, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row39_3 : CertifiedMove := ⟨⟨39, 3, 3, .right, 44⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 39 3 (.sep) (.right) 44
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 39)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep39]
  rfl
⟩

private theorem rep44 : TypedSKSharedLoop.certificate.representative 44 = ⟨311, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row44_1 : CertifiedMove := ⟨⟨44, 1, 1, .stay, 55⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 44 1 (.bit false) (.stay) 55
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 44)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep44]
  rfl
⟩

private theorem rep55 : TypedSKSharedLoop.certificate.representative 55 = ⟨2137, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row55_1 : CertifiedMove := ⟨⟨55, 1, 1, .stay, 60⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 55 1 (.bit false) (.stay) 60
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 55)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep55]
  rfl
⟩

private theorem rep60 : TypedSKSharedLoop.certificate.representative 60 = ⟨10716, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row60_1 : CertifiedMove := ⟨⟨60, 1, 1, .right, 68⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 60 1 (.bit false) (.right) 68
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 60)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep60]
  rfl
⟩

private theorem rep68 : TypedSKSharedLoop.certificate.representative 68 = ⟨10717, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row68_1 : CertifiedMove := ⟨⟨68, 1, 1, .left, 77⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 68 1 (.bit false) (.left) 77
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 68)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep68]
  rfl
⟩

private theorem rep77 : TypedSKSharedLoop.certificate.representative 77 = ⟨10722, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row77_1 : CertifiedMove := ⟨⟨77, 1, 1, .right, 60⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 77 1 (.bit false) (.right) 60
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 77)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep77]
  rfl
⟩

def row68_2 : CertifiedMove := ⟨⟨68, 2, 2, .left, 78⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 68 2 (.bit true) (.left) 78
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 68)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep68]
  rfl
⟩

private theorem rep78 : TypedSKSharedLoop.certificate.representative 78 = ⟨10723, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row78_1 : CertifiedMove := ⟨⟨78, 1, 2, .right, 60⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 78 1 (.bit true) (.right) 60
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 78)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep78]
  rfl
⟩

def row60_2 : CertifiedMove := ⟨⟨60, 2, 2, .right, 68⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 60 2 (.bit true) (.right) 68
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 60)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep60]
  rfl
⟩

def row77_2 : CertifiedMove := ⟨⟨77, 2, 1, .right, 60⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 77 2 (.bit false) (.right) 60
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 77)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep77]
  rfl
⟩

def row78_2 : CertifiedMove := ⟨⟨78, 2, 2, .right, 60⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 78 2 (.bit true) (.right) 60
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 78)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep78]
  rfl
⟩

def row68_3 : CertifiedMove := ⟨⟨68, 3, 3, .left, 79⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 68 3 (.sep) (.left) 79
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 68)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep68]
  rfl
⟩

private theorem rep79 : TypedSKSharedLoop.certificate.representative 79 = ⟨10724, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row79_2 : CertifiedMove := ⟨⟨79, 2, 3, .right, 60⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 79 2 (.sep) (.right) 60
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 79)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep79]
  rfl
⟩

def row60_3 : CertifiedMove := ⟨⟨60, 3, 3, .right, 68⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 60 3 (.sep) (.right) 68
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 60)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep60]
  rfl
⟩

def row78_3 : CertifiedMove := ⟨⟨78, 3, 2, .right, 60⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 78 3 (.bit true) (.right) 60
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 78)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep78]
  rfl
⟩

def row79_1 : CertifiedMove := ⟨⟨79, 1, 3, .right, 60⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 79 1 (.sep) (.right) 60
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 79)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep79]
  rfl
⟩

def row79_3 : CertifiedMove := ⟨⟨79, 3, 3, .right, 60⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 79 3 (.sep) (.right) 60
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 79)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep79]
  rfl
⟩

def row68_0 : CertifiedMove := ⟨⟨68, 0, 0, .left, 76⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 68 0 (.blank) (.left) 76
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 68)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep68]
  rfl
⟩

private theorem rep76 : TypedSKSharedLoop.certificate.representative 76 = ⟨10719, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row76_3 : CertifiedMove := ⟨⟨76, 3, 0, .stay, 96⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 76 3 (.blank) (.stay) 96
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 76)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep76]
  rfl
⟩

private theorem rep96 : TypedSKSharedLoop.certificate.representative 96 = ⟨10720, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row96_0 : CertifiedMove := ⟨⟨96, 0, 0, .stay, 104⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 96 0 (.blank) (.stay) 104
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 96)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep96]
  rfl
⟩

private theorem rep104 : TypedSKSharedLoop.certificate.representative 104 = ⟨10725, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row104_0 : CertifiedMove := ⟨⟨104, 0, 0, .left, 111⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 104 0 (.blank) (.left) 111
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 104)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep104]
  rfl
⟩

private theorem rep111 : TypedSKSharedLoop.certificate.representative 111 = ⟨10726, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row111_3 : CertifiedMove := ⟨⟨111, 3, 3, .stay, 118⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 111 3 (.sep) (.stay) 118
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 111)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep111]
  rfl
⟩

private theorem rep118 : TypedSKSharedLoop.certificate.representative 118 = ⟨10727, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row118_3 : CertifiedMove := ⟨⟨118, 3, 3, .left, 118⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 118 3 (.sep) (.left) 118
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 118)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep118]
  rfl
⟩

def row118_1 : CertifiedMove := ⟨⟨118, 1, 1, .left, 118⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 118 1 (.bit false) (.left) 118
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 118)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep118]
  rfl
⟩

def row118_2 : CertifiedMove := ⟨⟨118, 2, 2, .left, 118⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 118 2 (.bit true) (.left) 118
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 118)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep118]
  rfl
⟩

def row118_0 : CertifiedMove := ⟨⟨118, 0, 0, .right, 127⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 118 0 (.blank) (.right) 127
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 118)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep118]
  rfl
⟩

private theorem rep127 : TypedSKSharedLoop.certificate.representative 127 = ⟨10728, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row127_3 : CertifiedMove := ⟨⟨127, 3, 3, .stay, 136⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 127 3 (.sep) (.stay) 136
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 127)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep127]
  rfl
⟩

private theorem rep136 : TypedSKSharedLoop.certificate.representative 136 = ⟨3, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row136_3 : CertifiedMove := ⟨⟨136, 3, 3, .stay, 151⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 136 3 (.sep) (.stay) 151
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 136)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep136]
  rfl
⟩

private theorem rep151 : TypedSKSharedLoop.certificate.representative 151 = ⟨324, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row151_3 : CertifiedMove := ⟨⟨151, 3, 3, .right, 160⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 151 3 (.sep) (.right) 160
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 151)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep151]
  rfl
⟩

private theorem rep160 : TypedSKSharedLoop.certificate.representative 160 = ⟨323, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row160_1 : CertifiedMove := ⟨⟨160, 1, 1, .stay, 169⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 160 1 (.bit false) (.stay) 169
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 160)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep160]
  rfl
⟩

private theorem rep169 : TypedSKSharedLoop.certificate.representative 169 = ⟨2139, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row169_1 : CertifiedMove := ⟨⟨169, 1, 1, .stay, 178⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 169 1 (.bit false) (.stay) 178
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 169)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep169]
  rfl
⟩

private theorem rep178 : TypedSKSharedLoop.certificate.representative 178 = ⟨10768, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row178_1 : CertifiedMove := ⟨⟨178, 1, 1, .right, 191⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 178 1 (.bit false) (.right) 191
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 178)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep178]
  rfl
⟩

private theorem rep191 : TypedSKSharedLoop.certificate.representative 191 = ⟨10769, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row191_1 : CertifiedMove := ⟨⟨191, 1, 1, .left, 204⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 191 1 (.bit false) (.left) 204
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 191)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep191]
  rfl
⟩

private theorem rep204 : TypedSKSharedLoop.certificate.representative 204 = ⟨10774, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row204_1 : CertifiedMove := ⟨⟨204, 1, 1, .right, 178⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 204 1 (.bit false) (.right) 178
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 204)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep204]
  rfl
⟩

def row191_2 : CertifiedMove := ⟨⟨191, 2, 2, .left, 205⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 191 2 (.bit true) (.left) 205
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 191)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep191]
  rfl
⟩

private theorem rep205 : TypedSKSharedLoop.certificate.representative 205 = ⟨10775, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row205_1 : CertifiedMove := ⟨⟨205, 1, 2, .right, 178⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 205 1 (.bit true) (.right) 178
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 205)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep205]
  rfl
⟩

def row178_2 : CertifiedMove := ⟨⟨178, 2, 2, .right, 191⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 178 2 (.bit true) (.right) 191
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 178)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep178]
  rfl
⟩

def row204_2 : CertifiedMove := ⟨⟨204, 2, 1, .right, 178⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 204 2 (.bit false) (.right) 178
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 204)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep204]
  rfl
⟩

def row205_2 : CertifiedMove := ⟨⟨205, 2, 2, .right, 178⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 205 2 (.bit true) (.right) 178
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 205)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep205]
  rfl
⟩

end Roadmap45.NormalFullContinuation
