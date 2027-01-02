import ContinuationKernel

set_option autoImplicit false
set_option maxRecDepth 8192

namespace Roadmap45.NormalFullContinuation

open D5.S0.Computability.WordNetwork
open D5.S0.Rewriting
open D5.S0.Computability.BinaryMachine.ControlQuotient
open private compile_cell_move from NormalTail

private theorem rep1204 : TypedSKSharedLoop.certificate.representative 1204 = ⟨11286, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1204_0 : CertifiedMove := ⟨⟨1204, 0, 0, .right, 1218⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1204 0 (.blank) (.right) 1218
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1204)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1204]
  rfl
⟩

private theorem rep1218 : TypedSKSharedLoop.certificate.representative 1218 = ⟨11287, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1218_3 : CertifiedMove := ⟨⟨1218, 3, 3, .stay, 1232⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1218 3 (.sep) (.stay) 1232
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1218)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1218]
  rfl
⟩

private theorem rep1232 : TypedSKSharedLoop.certificate.representative 1232 = ⟨46, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1232_3 : CertifiedMove := ⟨⟨1232, 3, 3, .stay, 1249⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1232 3 (.sep) (.stay) 1249
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1232)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1232]
  rfl
⟩

private theorem rep1249 : TypedSKSharedLoop.certificate.representative 1249 = ⟨3769, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1249_3 : CertifiedMove := ⟨⟨1249, 3, 3, .right, 1264⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1249 3 (.sep) (.right) 1264
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1249)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1249]
  rfl
⟩

private theorem rep1264 : TypedSKSharedLoop.certificate.representative 1264 = ⟨3768, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1264_3 : CertifiedMove := ⟨⟨1264, 3, 3, .right, 1279⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1264 3 (.sep) (.right) 1279
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1264)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1264]
  rfl
⟩

private theorem rep1279 : TypedSKSharedLoop.certificate.representative 1279 = ⟨3767, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1279_2 : CertifiedMove := ⟨⟨1279, 2, 2, .right, 1279⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1279 2 (.bit true) (.right) 1279
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1279)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1279]
  rfl
⟩

def row1279_1 : CertifiedMove := ⟨⟨1279, 1, 1, .right, 1279⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1279 1 (.bit false) (.right) 1279
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1279)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1279]
  rfl
⟩

def row1279_3 : CertifiedMove := ⟨⟨1279, 3, 3, .right, 1299⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1279 3 (.sep) (.right) 1299
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1279)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1279]
  rfl
⟩

private theorem rep1299 : TypedSKSharedLoop.certificate.representative 1299 = ⟨3766, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1299_1 : CertifiedMove := ⟨⟨1299, 1, 1, .right, 1299⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1299 1 (.bit false) (.right) 1299
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1299)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1299]
  rfl
⟩

def row1299_3 : CertifiedMove := ⟨⟨1299, 3, 3, .right, 1313⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1299 3 (.sep) (.right) 1313
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1299)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1299]
  rfl
⟩

private theorem rep1313 : TypedSKSharedLoop.certificate.representative 1313 = ⟨3765, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1313_3 : CertifiedMove := ⟨⟨1313, 3, 3, .right, 1335⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1313 3 (.sep) (.right) 1335
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1313)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1313]
  rfl
⟩

private theorem rep1335 : TypedSKSharedLoop.certificate.representative 1335 = ⟨3764, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1335_3 : CertifiedMove := ⟨⟨1335, 3, 3, .stay, 1347⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1335 3 (.sep) (.stay) 1347
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1335)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1335]
  rfl
⟩

private theorem rep1347 : TypedSKSharedLoop.certificate.representative 1347 = ⟨3771, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1347_3 : CertifiedMove := ⟨⟨1347, 3, 1, .right, 1360⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1347 3 (.bit false) (.right) 1360
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1347)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1347]
  rfl
⟩

private theorem rep1360 : TypedSKSharedLoop.certificate.representative 1360 = ⟨3773, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1360_0 : CertifiedMove := ⟨⟨1360, 0, 3, .stay, 1359⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1360 0 (.sep) (.stay) 1359
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1360)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1360]
  rfl
⟩

private theorem rep1359 : TypedSKSharedLoop.certificate.representative 1359 = ⟨3774, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1359_3 : CertifiedMove := ⟨⟨1359, 3, 3, .stay, 1373⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1359 3 (.sep) (.stay) 1373
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1359)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1359]
  rfl
⟩

private theorem rep1373 : TypedSKSharedLoop.certificate.representative 1373 = ⟨3775, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1373_3 : CertifiedMove := ⟨⟨1373, 3, 3, .left, 1373⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1373 3 (.sep) (.left) 1373
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1373)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1373]
  rfl
⟩

def row1373_1 : CertifiedMove := ⟨⟨1373, 1, 1, .left, 1373⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1373 1 (.bit false) (.left) 1373
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1373)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1373]
  rfl
⟩

def row1373_2 : CertifiedMove := ⟨⟨1373, 2, 2, .left, 1373⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1373 2 (.bit true) (.left) 1373
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1373)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1373]
  rfl
⟩

def row1373_0 : CertifiedMove := ⟨⟨1373, 0, 0, .right, 1384⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1373 0 (.blank) (.right) 1384
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1373)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1373]
  rfl
⟩

private theorem rep1384 : TypedSKSharedLoop.certificate.representative 1384 = ⟨3776, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1384_3 : CertifiedMove := ⟨⟨1384, 3, 3, .stay, 1395⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1384 3 (.sep) (.stay) 1395
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1384)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1384]
  rfl
⟩

private theorem rep1395 : TypedSKSharedLoop.certificate.representative 1395 = ⟨49, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1395_3 : CertifiedMove := ⟨⟨1395, 3, 3, .stay, 1408⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1395 3 (.sep) (.stay) 1408
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1395)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1395]
  rfl
⟩

private theorem rep1408 : TypedSKSharedLoop.certificate.representative 1408 = ⟨3822, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1408_3 : CertifiedMove := ⟨⟨1408, 3, 3, .right, 1421⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1408 3 (.sep) (.right) 1421
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1408)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1408]
  rfl
⟩

private theorem rep1421 : TypedSKSharedLoop.certificate.representative 1421 = ⟨3821, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1421_3 : CertifiedMove := ⟨⟨1421, 3, 3, .right, 1434⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1421 3 (.sep) (.right) 1434
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1421)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1421]
  rfl
⟩

private theorem rep1434 : TypedSKSharedLoop.certificate.representative 1434 = ⟨3820, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1434_2 : CertifiedMove := ⟨⟨1434, 2, 2, .right, 1434⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1434 2 (.bit true) (.right) 1434
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1434)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1434]
  rfl
⟩

def row1434_1 : CertifiedMove := ⟨⟨1434, 1, 1, .right, 1434⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1434 1 (.bit false) (.right) 1434
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1434)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1434]
  rfl
⟩

def row1434_3 : CertifiedMove := ⟨⟨1434, 3, 3, .right, 1457⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1434 3 (.sep) (.right) 1457
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1434)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1434]
  rfl
⟩

private theorem rep1457 : TypedSKSharedLoop.certificate.representative 1457 = ⟨3819, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1457_1 : CertifiedMove := ⟨⟨1457, 1, 1, .right, 1457⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1457 1 (.bit false) (.right) 1457
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1457)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1457]
  rfl
⟩

def row1457_3 : CertifiedMove := ⟨⟨1457, 3, 3, .right, 1474⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1457 3 (.sep) (.right) 1474
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1457)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1457]
  rfl
⟩

private theorem rep1474 : TypedSKSharedLoop.certificate.representative 1474 = ⟨3818, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1474_3 : CertifiedMove := ⟨⟨1474, 3, 3, .stay, 1485⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1474 3 (.sep) (.stay) 1485
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1474)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1474]
  rfl
⟩

private theorem rep1485 : TypedSKSharedLoop.certificate.representative 1485 = ⟨3825, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1485_3 : CertifiedMove := ⟨⟨1485, 3, 1, .right, 1496⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1485 3 (.bit false) (.right) 1496
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1485)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1485]
  rfl
⟩

private theorem rep1496 : TypedSKSharedLoop.certificate.representative 1496 = ⟨3827, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1496_1 : CertifiedMove := ⟨⟨1496, 1, 3, .right, 1485⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1496 1 (.sep) (.right) 1485
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1496)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1496]
  rfl
⟩

def row1496_0 : CertifiedMove := ⟨⟨1496, 0, 3, .stay, 1495⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1496 0 (.sep) (.stay) 1495
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1496)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1496]
  rfl
⟩

private theorem rep1495 : TypedSKSharedLoop.certificate.representative 1495 = ⟨3828, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1495_3 : CertifiedMove := ⟨⟨1495, 3, 3, .stay, 1505⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1495 3 (.sep) (.stay) 1505
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1495)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1495]
  rfl
⟩

private theorem rep1505 : TypedSKSharedLoop.certificate.representative 1505 = ⟨3829, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1505_3 : CertifiedMove := ⟨⟨1505, 3, 3, .left, 1505⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1505 3 (.sep) (.left) 1505
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1505)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1505]
  rfl
⟩

def row1505_1 : CertifiedMove := ⟨⟨1505, 1, 1, .left, 1505⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1505 1 (.bit false) (.left) 1505
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1505)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1505]
  rfl
⟩

def row1505_2 : CertifiedMove := ⟨⟨1505, 2, 2, .left, 1505⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1505 2 (.bit true) (.left) 1505
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1505)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1505]
  rfl
⟩

def row1505_0 : CertifiedMove := ⟨⟨1505, 0, 0, .right, 1514⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1505 0 (.blank) (.right) 1514
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1505)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1505]
  rfl
⟩

private theorem rep1514 : TypedSKSharedLoop.certificate.representative 1514 = ⟨3830, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1514_3 : CertifiedMove := ⟨⟨1514, 3, 3, .stay, 1525⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1514 3 (.sep) (.stay) 1525
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1514)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1514]
  rfl
⟩

private theorem rep1525 : TypedSKSharedLoop.certificate.representative 1525 = ⟨51, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1525_3 : CertifiedMove := ⟨⟨1525, 3, 3, .stay, 1533⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1525 3 (.sep) (.stay) 1533
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1525)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1525]
  rfl
⟩

private theorem rep1533 : TypedSKSharedLoop.certificate.representative 1533 = ⟨614, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1533_3 : CertifiedMove := ⟨⟨1533, 3, 3, .right, 1541⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1533 3 (.sep) (.right) 1541
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1533)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1533]
  rfl
⟩

private theorem rep1541 : TypedSKSharedLoop.certificate.representative 1541 = ⟨613, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1541_3 : CertifiedMove := ⟨⟨1541, 3, 3, .right, 1549⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1541 3 (.sep) (.right) 1549
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1541)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1541]
  rfl
⟩

private theorem rep1549 : TypedSKSharedLoop.certificate.representative 1549 = ⟨612, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1549_2 : CertifiedMove := ⟨⟨1549, 2, 2, .right, 1549⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1549 2 (.bit true) (.right) 1549
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1549)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1549]
  rfl
⟩

def row1549_1 : CertifiedMove := ⟨⟨1549, 1, 1, .right, 1549⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1549 1 (.bit false) (.right) 1549
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1549)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1549]
  rfl
⟩

def row1549_3 : CertifiedMove := ⟨⟨1549, 3, 3, .right, 1553⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1549 3 (.sep) (.right) 1553
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1549)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1549]
  rfl
⟩

private theorem rep1553 : TypedSKSharedLoop.certificate.representative 1553 = ⟨611, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1553_1 : CertifiedMove := ⟨⟨1553, 1, 1, .stay, 1557⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1553 1 (.bit false) (.stay) 1557
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1553)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1553]
  rfl
⟩

private theorem rep1557 : TypedSKSharedLoop.certificate.representative 1557 = ⟨2187, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1557_1 : CertifiedMove := ⟨⟨1557, 1, 1, .stay, 1561⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1557 1 (.bit false) (.stay) 1561
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1557)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1557]
  rfl
⟩

private theorem rep1561 : TypedSKSharedLoop.certificate.representative 1561 = ⟨11418, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1561_1 : CertifiedMove := ⟨⟨1561, 1, 1, .right, 1572⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1561 1 (.bit false) (.right) 1572
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1561)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1561]
  rfl
⟩

private theorem rep1572 : TypedSKSharedLoop.certificate.representative 1572 = ⟨11419, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1572_3 : CertifiedMove := ⟨⟨1572, 3, 3, .left, 1580⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1572 3 (.sep) (.left) 1580
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1572)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1572]
  rfl
⟩

private theorem rep1580 : TypedSKSharedLoop.certificate.representative 1580 = ⟨11426, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1580_1 : CertifiedMove := ⟨⟨1580, 1, 3, .right, 1561⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1580 1 (.sep) (.right) 1561
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1580)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1580]
  rfl
⟩

def row1561_3 : CertifiedMove := ⟨⟨1561, 3, 3, .right, 1572⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1561 3 (.sep) (.right) 1572
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1561)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1561]
  rfl
⟩

def row1572_1 : CertifiedMove := ⟨⟨1572, 1, 1, .left, 1578⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1572 1 (.bit false) (.left) 1578
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1572)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1572]
  rfl
⟩

private theorem rep1578 : TypedSKSharedLoop.certificate.representative 1578 = ⟨11424, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1578_3 : CertifiedMove := ⟨⟨1578, 3, 1, .right, 1561⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1578 3 (.bit false) (.right) 1561
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1578)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1578]
  rfl
⟩

def row1572_0 : CertifiedMove := ⟨⟨1572, 0, 0, .left, 1577⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1572 0 (.blank) (.left) 1577
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1572)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1572]
  rfl
⟩

private theorem rep1577 : TypedSKSharedLoop.certificate.representative 1577 = ⟨11421, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1577_3 : CertifiedMove := ⟨⟨1577, 3, 0, .stay, 1588⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1577 3 (.blank) (.stay) 1588
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1577)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1577]
  rfl
⟩

private theorem rep1588 : TypedSKSharedLoop.certificate.representative 1588 = ⟨11422, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1588_0 : CertifiedMove := ⟨⟨1588, 0, 0, .stay, 1593⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1588 0 (.blank) (.stay) 1593
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1588)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1588]
  rfl
⟩

private theorem rep1593 : TypedSKSharedLoop.certificate.representative 1593 = ⟨11427, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1593_0 : CertifiedMove := ⟨⟨1593, 0, 0, .left, 1600⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1593 0 (.blank) (.left) 1600
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1593)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1593]
  rfl
⟩

private theorem rep1600 : TypedSKSharedLoop.certificate.representative 1600 = ⟨11428, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1600_3 : CertifiedMove := ⟨⟨1600, 3, 3, .stay, 1605⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1600 3 (.sep) (.stay) 1605
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1600)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1600]
  rfl
⟩

private theorem rep1605 : TypedSKSharedLoop.certificate.representative 1605 = ⟨11429, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1605_3 : CertifiedMove := ⟨⟨1605, 3, 3, .left, 1605⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1605 3 (.sep) (.left) 1605
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1605)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1605]
  rfl
⟩

def row1605_1 : CertifiedMove := ⟨⟨1605, 1, 1, .left, 1605⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1605 1 (.bit false) (.left) 1605
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1605)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1605]
  rfl
⟩

def row1605_2 : CertifiedMove := ⟨⟨1605, 2, 2, .left, 1605⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1605 2 (.bit true) (.left) 1605
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1605)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1605]
  rfl
⟩

def row1605_0 : CertifiedMove := ⟨⟨1605, 0, 0, .right, 1610⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1605 0 (.blank) (.right) 1610
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1605)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1605]
  rfl
⟩

private theorem rep1610 : TypedSKSharedLoop.certificate.representative 1610 = ⟨11430, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1610_3 : CertifiedMove := ⟨⟨1610, 3, 3, .stay, 1615⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1610 3 (.sep) (.stay) 1615
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1610)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1610]
  rfl
⟩

private theorem rep1615 : TypedSKSharedLoop.certificate.representative 1615 = ⟨57, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1615_3 : CertifiedMove := ⟨⟨1615, 3, 3, .stay, 1620⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1615 3 (.sep) (.stay) 1620
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1615)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1615]
  rfl
⟩

private theorem rep1620 : TypedSKSharedLoop.certificate.representative 1620 = ⟨4280, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1620_3 : CertifiedMove := ⟨⟨1620, 3, 3, .right, 1625⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1620 3 (.sep) (.right) 1625
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1620)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1620]
  rfl
⟩

private theorem rep1625 : TypedSKSharedLoop.certificate.representative 1625 = ⟨4279, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1625_3 : CertifiedMove := ⟨⟨1625, 3, 3, .right, 1630⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1625 3 (.sep) (.right) 1630
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1625)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1625]
  rfl
⟩

private theorem rep1630 : TypedSKSharedLoop.certificate.representative 1630 = ⟨4278, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1630_2 : CertifiedMove := ⟨⟨1630, 2, 2, .right, 1630⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1630 2 (.bit true) (.right) 1630
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1630)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1630]
  rfl
⟩

def row1630_1 : CertifiedMove := ⟨⟨1630, 1, 1, .right, 1630⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1630 1 (.bit false) (.right) 1630
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1630)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1630]
  rfl
⟩

def row1630_3 : CertifiedMove := ⟨⟨1630, 3, 3, .right, 1635⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1630 3 (.sep) (.right) 1635
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1630)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1630]
  rfl
⟩

private theorem rep1635 : TypedSKSharedLoop.certificate.representative 1635 = ⟨4277, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1635_3 : CertifiedMove := ⟨⟨1635, 3, 3, .stay, 1646⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1635 3 (.sep) (.stay) 1646
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1635)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1635]
  rfl
⟩

private theorem rep1646 : TypedSKSharedLoop.certificate.representative 1646 = ⟨4284, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1646_3 : CertifiedMove := ⟨⟨1646, 3, 1, .right, 1653⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1646 3 (.bit false) (.right) 1653
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1646)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1646]
  rfl
⟩

private theorem rep1653 : TypedSKSharedLoop.certificate.representative 1653 = ⟨4286, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1653_1 : CertifiedMove := ⟨⟨1653, 1, 3, .right, 1646⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1653 1 (.sep) (.right) 1646
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1653)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1653]
  rfl
⟩

def row1653_0 : CertifiedMove := ⟨⟨1653, 0, 3, .stay, 1651⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1653 0 (.sep) (.stay) 1651
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1653)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1653]
  rfl
⟩

private theorem rep1651 : TypedSKSharedLoop.certificate.representative 1651 = ⟨4287, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1651_3 : CertifiedMove := ⟨⟨1651, 3, 3, .stay, 1659⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1651 3 (.sep) (.stay) 1659
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1651)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1651]
  rfl
⟩

private theorem rep1659 : TypedSKSharedLoop.certificate.representative 1659 = ⟨4288, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1659_3 : CertifiedMove := ⟨⟨1659, 3, 3, .left, 1659⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1659 3 (.sep) (.left) 1659
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1659)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1659]
  rfl
⟩

def row1659_1 : CertifiedMove := ⟨⟨1659, 1, 1, .left, 1659⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1659 1 (.bit false) (.left) 1659
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1659)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1659]
  rfl
⟩

def row1659_2 : CertifiedMove := ⟨⟨1659, 2, 2, .left, 1659⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1659 2 (.bit true) (.left) 1659
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1659)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1659]
  rfl
⟩

def row1659_0 : CertifiedMove := ⟨⟨1659, 0, 0, .right, 1665⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1659 0 (.blank) (.right) 1665
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1659)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1659]
  rfl
⟩

private theorem rep1665 : TypedSKSharedLoop.certificate.representative 1665 = ⟨4289, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1665_3 : CertifiedMove := ⟨⟨1665, 3, 3, .stay, 1677⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1665 3 (.sep) (.stay) 1677
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1665)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1665]
  rfl
⟩

private theorem rep1677 : TypedSKSharedLoop.certificate.representative 1677 = ⟨68, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1677_3 : CertifiedMove := ⟨⟨1677, 3, 3, .stay, 1686⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1677 3 (.sep) (.stay) 1686
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1677)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1677]
  rfl
⟩

private theorem rep1686 : TypedSKSharedLoop.certificate.representative 1686 = ⟨4308, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1686_3 : CertifiedMove := ⟨⟨1686, 3, 3, .right, 1692⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1686 3 (.sep) (.right) 1692
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1686)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1686]
  rfl
⟩

private theorem rep1692 : TypedSKSharedLoop.certificate.representative 1692 = ⟨4307, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1692_3 : CertifiedMove := ⟨⟨1692, 3, 3, .right, 1698⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1692 3 (.sep) (.right) 1698
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1692)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1692]
  rfl
⟩

private theorem rep1698 : TypedSKSharedLoop.certificate.representative 1698 = ⟨4306, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1698_2 : CertifiedMove := ⟨⟨1698, 2, 2, .right, 1698⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1698 2 (.bit true) (.right) 1698
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1698)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1698]
  rfl
⟩

def row1698_1 : CertifiedMove := ⟨⟨1698, 1, 1, .right, 1698⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1698 1 (.bit false) (.right) 1698
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1698)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1698]
  rfl
⟩

def row1698_3 : CertifiedMove := ⟨⟨1698, 3, 3, .right, 1704⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1698 3 (.sep) (.right) 1704
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1698)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1698]
  rfl
⟩

private theorem rep1704 : TypedSKSharedLoop.certificate.representative 1704 = ⟨4305, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1704_1 : CertifiedMove := ⟨⟨1704, 1, 1, .right, 1704⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1704 1 (.bit false) (.right) 1704
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1704)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1704]
  rfl
⟩

def row1704_3 : CertifiedMove := ⟨⟨1704, 3, 3, .right, 1710⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1704 3 (.sep) (.right) 1710
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1704)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1704]
  rfl
⟩

private theorem rep1710 : TypedSKSharedLoop.certificate.representative 1710 = ⟨4304, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1710_1 : CertifiedMove := ⟨⟨1710, 1, 1, .stay, 1716⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1710 1 (.bit false) (.stay) 1716
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1710)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1710]
  rfl
⟩

private theorem rep1716 : TypedSKSharedLoop.certificate.representative 1716 = ⟨4311, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1716_1 : CertifiedMove := ⟨⟨1716, 1, 1, .right, 1716⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1716 1 (.bit false) (.right) 1716
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1716)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1716]
  rfl
⟩

def row1716_3 : CertifiedMove := ⟨⟨1716, 3, 1, .right, 1724⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1716 3 (.bit false) (.right) 1724
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1716)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1716]
  rfl
⟩

private theorem rep1724 : TypedSKSharedLoop.certificate.representative 1724 = ⟨4313, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1724_1 : CertifiedMove := ⟨⟨1724, 1, 3, .right, 1716⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1724 1 (.sep) (.right) 1716
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1724)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1724]
  rfl
⟩

def row1724_0 : CertifiedMove := ⟨⟨1724, 0, 3, .stay, 1722⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1724 0 (.sep) (.stay) 1722
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1724)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1724]
  rfl
⟩

private theorem rep1722 : TypedSKSharedLoop.certificate.representative 1722 = ⟨4314, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1722_3 : CertifiedMove := ⟨⟨1722, 3, 3, .stay, 1730⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1722 3 (.sep) (.stay) 1730
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1722)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1722]
  rfl
⟩

private theorem rep1730 : TypedSKSharedLoop.certificate.representative 1730 = ⟨4315, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1730_3 : CertifiedMove := ⟨⟨1730, 3, 3, .left, 1730⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1730 3 (.sep) (.left) 1730
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1730)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1730]
  rfl
⟩

def row1730_1 : CertifiedMove := ⟨⟨1730, 1, 1, .left, 1730⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1730 1 (.bit false) (.left) 1730
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1730)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1730]
  rfl
⟩

def row1730_2 : CertifiedMove := ⟨⟨1730, 2, 2, .left, 1730⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1730 2 (.bit true) (.left) 1730
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1730)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1730]
  rfl
⟩

def row1730_0 : CertifiedMove := ⟨⟨1730, 0, 0, .right, 1738⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1730 0 (.blank) (.right) 1738
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1730)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1730]
  rfl
⟩

private theorem rep1738 : TypedSKSharedLoop.certificate.representative 1738 = ⟨4316, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1738_3 : CertifiedMove := ⟨⟨1738, 3, 3, .stay, 1746⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1738 3 (.sep) (.stay) 1746
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1738)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1738]
  rfl
⟩

private theorem rep1746 : TypedSKSharedLoop.certificate.representative 1746 = ⟨69, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1746_3 : CertifiedMove := ⟨⟨1746, 3, 3, .stay, 1753⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1746 3 (.sep) (.stay) 1753
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1746)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1746]
  rfl
⟩

private theorem rep1753 : TypedSKSharedLoop.certificate.representative 1753 = ⟨724, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1753_3 : CertifiedMove := ⟨⟨1753, 3, 3, .right, 1763⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1753 3 (.sep) (.right) 1763
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1753)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1753]
  rfl
⟩

private theorem rep1763 : TypedSKSharedLoop.certificate.representative 1763 = ⟨723, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1763_3 : CertifiedMove := ⟨⟨1763, 3, 3, .right, 1777⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1763 3 (.sep) (.right) 1777
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1763)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1763]
  rfl
⟩

private theorem rep1777 : TypedSKSharedLoop.certificate.representative 1777 = ⟨722, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1777_2 : CertifiedMove := ⟨⟨1777, 2, 2, .right, 1777⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1777 2 (.bit true) (.right) 1777
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1777)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1777]
  rfl
⟩

def row1777_1 : CertifiedMove := ⟨⟨1777, 1, 1, .right, 1777⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1777 1 (.bit false) (.right) 1777
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1777)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1777]
  rfl
⟩

def row1777_3 : CertifiedMove := ⟨⟨1777, 3, 3, .right, 1791⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1777 3 (.sep) (.right) 1791
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1777)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1777]
  rfl
⟩

private theorem rep1791 : TypedSKSharedLoop.certificate.representative 1791 = ⟨721, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1791_1 : CertifiedMove := ⟨⟨1791, 1, 1, .right, 1791⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1791 1 (.bit false) (.right) 1791
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1791)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1791]
  rfl
⟩

def row1791_3 : CertifiedMove := ⟨⟨1791, 3, 3, .right, 1799⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1791 3 (.sep) (.right) 1799
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1791)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1791]
  rfl
⟩

private theorem rep1799 : TypedSKSharedLoop.certificate.representative 1799 = ⟨720, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1799_1 : CertifiedMove := ⟨⟨1799, 1, 1, .right, 1799⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1799 1 (.bit false) (.right) 1799
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1799)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1799]
  rfl
⟩

def row1799_3 : CertifiedMove := ⟨⟨1799, 3, 3, .right, 1807⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1799 3 (.sep) (.right) 1807
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1799)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1799]
  rfl
⟩

private theorem rep1807 : TypedSKSharedLoop.certificate.representative 1807 = ⟨719, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1807_1 : CertifiedMove := ⟨⟨1807, 1, 1, .stay, 1815⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1807 1 (.bit false) (.stay) 1815
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1807)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1807]
  rfl
⟩

private theorem rep1815 : TypedSKSharedLoop.certificate.representative 1815 = ⟨2205, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1815_1 : CertifiedMove := ⟨⟨1815, 1, 1, .stay, 1825⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1815 1 (.bit false) (.stay) 1825
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1815)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1815]
  rfl
⟩

private theorem rep1825 : TypedSKSharedLoop.certificate.representative 1825 = ⟨11587, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1825_1 : CertifiedMove := ⟨⟨1825, 1, 1, .right, 1834⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1825 1 (.bit false) (.right) 1834
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1825)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1825]
  rfl
⟩

private theorem rep1834 : TypedSKSharedLoop.certificate.representative 1834 = ⟨11588, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1834_3 : CertifiedMove := ⟨⟨1834, 3, 3, .left, 1846⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1834 3 (.sep) (.left) 1846
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1834)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1834]
  rfl
⟩

private theorem rep1846 : TypedSKSharedLoop.certificate.representative 1846 = ⟨11595, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1846_1 : CertifiedMove := ⟨⟨1846, 1, 3, .right, 1825⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1846 1 (.sep) (.right) 1825
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1846)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1846]
  rfl
⟩

def row1825_3 : CertifiedMove := ⟨⟨1825, 3, 3, .right, 1834⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1825 3 (.sep) (.right) 1834
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1825)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1825]
  rfl
⟩

def row1834_0 : CertifiedMove := ⟨⟨1834, 0, 0, .left, 1843⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1834 0 (.blank) (.left) 1843
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1834)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1834]
  rfl
⟩

private theorem rep1843 : TypedSKSharedLoop.certificate.representative 1843 = ⟨11590, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1843_3 : CertifiedMove := ⟨⟨1843, 3, 0, .stay, 1862⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1843 3 (.blank) (.stay) 1862
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1843)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1843]
  rfl
⟩

private theorem rep1862 : TypedSKSharedLoop.certificate.representative 1862 = ⟨11591, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1862_0 : CertifiedMove := ⟨⟨1862, 0, 0, .stay, 1871⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1862 0 (.blank) (.stay) 1871
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1862)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1862]
  rfl
⟩

private theorem rep1871 : TypedSKSharedLoop.certificate.representative 1871 = ⟨11596, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1871_0 : CertifiedMove := ⟨⟨1871, 0, 0, .left, 781⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1871 0 (.blank) (.left) 781
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1871)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1871]
  rfl
⟩

private theorem rep570 : TypedSKSharedLoop.certificate.representative 570 = ⟨2450, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row570_1 : CertifiedMove := ⟨⟨570, 1, 3, .right, 556⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 570 1 (.sep) (.right) 556
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 570)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep570]
  rfl
⟩

private theorem rep2 : TypedSKSharedLoop.certificate.representative 2 = ⟨305, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row2_3 : CertifiedMove := ⟨⟨2, 3, 3, .stay, 3⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 2 3 (.sep) (.stay) 3
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 2)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep2]
  rfl
⟩

private theorem rep3 : TypedSKSharedLoop.certificate.representative 3 = ⟨2136, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row3_3 : CertifiedMove := ⟨⟨3, 3, 3, .stay, 6⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 3 3 (.sep) (.stay) 6
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 3)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep3]
  rfl
⟩

private theorem rep6 : TypedSKSharedLoop.certificate.representative 6 = ⟨14721, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row6_3 : CertifiedMove := ⟨⟨6, 3, 3, .left, 6⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 6 3 (.sep) (.left) 6
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 6)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep6]
  rfl
⟩

def row6_0 : CertifiedMove := ⟨⟨6, 0, 0, .right, 9⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 6 0 (.blank) (.right) 9
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 6)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep6]
  rfl
⟩

private theorem rep9 : TypedSKSharedLoop.certificate.representative 9 = ⟨14722, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row9_3 : CertifiedMove := ⟨⟨9, 3, 3, .stay, 18⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 9 3 (.sep) (.stay) 18
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 9)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep9]
  rfl
⟩

private theorem rep18 : TypedSKSharedLoop.certificate.representative 18 = ⟨39, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row18_3 : CertifiedMove := ⟨⟨18, 3, 3, .stay, 21⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 18 3 (.sep) (.stay) 21
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 18)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep18]
  rfl
⟩

private theorem rep21 : TypedSKSharedLoop.certificate.representative 21 = ⟨77, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row21_3 : CertifiedMove := ⟨⟨21, 3, 3, .stay, 24⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 21 3 (.sep) (.stay) 24
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 21)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep21]
  rfl
⟩

private theorem rep24 : TypedSKSharedLoop.certificate.representative 24 = ⟨769, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row24_3 : CertifiedMove := ⟨⟨24, 3, 3, .right, 27⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 24 3 (.sep) (.right) 27
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 24)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep24]
  rfl
⟩

private theorem rep27 : TypedSKSharedLoop.certificate.representative 27 = ⟨768, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row27_3 : CertifiedMove := ⟨⟨27, 3, 3, .right, 30⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 27 3 (.sep) (.right) 30
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 27)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep27]
  rfl
⟩

private theorem rep30 : TypedSKSharedLoop.certificate.representative 30 = ⟨767, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row30_2 : CertifiedMove := ⟨⟨30, 2, 2, .stay, 33⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 30 2 (.bit true) (.stay) 33
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 30)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep30]
  rfl
⟩

private theorem rep33 : TypedSKSharedLoop.certificate.representative 33 = ⟨2213, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row33_2 : CertifiedMove := ⟨⟨33, 2, 2, .stay, 37⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 33 2 (.bit true) (.stay) 37
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 33)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep33]
  rfl
⟩

private theorem rep37 : TypedSKSharedLoop.certificate.representative 37 = ⟨11704, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row37_2 : CertifiedMove := ⟨⟨37, 2, 2, .right, 42⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 37 2 (.bit true) (.right) 42
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 37)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep37]
  rfl
⟩

private theorem rep42 : TypedSKSharedLoop.certificate.representative 42 = ⟨11705, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row42_1 : CertifiedMove := ⟨⟨42, 1, 1, .left, 51⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 42 1 (.bit false) (.left) 51
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 42)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep42]
  rfl
⟩

private theorem rep51 : TypedSKSharedLoop.certificate.representative 51 = ⟨11710, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row51_2 : CertifiedMove := ⟨⟨51, 2, 1, .right, 37⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 51 2 (.bit false) (.right) 37
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 51)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep51]
  rfl
⟩

def row37_1 : CertifiedMove := ⟨⟨37, 1, 1, .right, 42⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 37 1 (.bit false) (.right) 42
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 37)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep37]
  rfl
⟩

def row42_2 : CertifiedMove := ⟨⟨42, 2, 2, .left, 52⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 42 2 (.bit true) (.left) 52
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 42)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep42]
  rfl
⟩

private theorem rep52 : TypedSKSharedLoop.certificate.representative 52 = ⟨11711, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row52_1 : CertifiedMove := ⟨⟨52, 1, 2, .right, 37⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 52 1 (.bit true) (.right) 37
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 52)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep52]
  rfl
⟩

def row51_1 : CertifiedMove := ⟨⟨51, 1, 1, .right, 37⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 51 1 (.bit false) (.right) 37
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 51)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep51]
  rfl
⟩

def row52_2 : CertifiedMove := ⟨⟨52, 2, 2, .right, 37⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 52 2 (.bit true) (.right) 37
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 52)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep52]
  rfl
⟩

def row42_3 : CertifiedMove := ⟨⟨42, 3, 3, .left, 53⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 42 3 (.sep) (.left) 53
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 42)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep42]
  rfl
⟩

private theorem rep53 : TypedSKSharedLoop.certificate.representative 53 = ⟨11712, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row53_1 : CertifiedMove := ⟨⟨53, 1, 3, .right, 37⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 53 1 (.sep) (.right) 37
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 53)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep53]
  rfl
⟩

def row37_3 : CertifiedMove := ⟨⟨37, 3, 3, .right, 42⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 37 3 (.sep) (.right) 42
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 37)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep37]
  rfl
⟩

def row51_3 : CertifiedMove := ⟨⟨51, 3, 1, .right, 37⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 51 3 (.bit false) (.right) 37
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 51)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep51]
  rfl
⟩

def row53_3 : CertifiedMove := ⟨⟨53, 3, 3, .right, 37⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 53 3 (.sep) (.right) 37
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 53)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep53]
  rfl
⟩

def row42_0 : CertifiedMove := ⟨⟨42, 0, 0, .left, 50⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 42 0 (.blank) (.left) 50
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 42)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep42]
  rfl
⟩

private theorem rep50 : TypedSKSharedLoop.certificate.representative 50 = ⟨11707, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row50_3 : CertifiedMove := ⟨⟨50, 3, 0, .stay, 58⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 50 3 (.blank) (.stay) 58
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 50)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep50]
  rfl
⟩

private theorem rep58 : TypedSKSharedLoop.certificate.representative 58 = ⟨11708, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row58_0 : CertifiedMove := ⟨⟨58, 0, 0, .stay, 66⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 58 0 (.blank) (.stay) 66
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 58)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep58]
  rfl
⟩

private theorem rep66 : TypedSKSharedLoop.certificate.representative 66 = ⟨11713, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row66_0 : CertifiedMove := ⟨⟨66, 0, 0, .left, 74⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 66 0 (.blank) (.left) 74
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 66)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep66]
  rfl
⟩

private theorem rep74 : TypedSKSharedLoop.certificate.representative 74 = ⟨11714, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row74_3 : CertifiedMove := ⟨⟨74, 3, 3, .stay, 94⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 74 3 (.sep) (.stay) 94
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 74)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep74]
  rfl
⟩

private theorem rep94 : TypedSKSharedLoop.certificate.representative 94 = ⟨11715, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row94_3 : CertifiedMove := ⟨⟨94, 3, 3, .left, 94⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 94 3 (.sep) (.left) 94
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 94)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep94]
  rfl
⟩

def row94_1 : CertifiedMove := ⟨⟨94, 1, 1, .left, 94⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 94 1 (.bit false) (.left) 94
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 94)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep94]
  rfl
⟩

def row94_2 : CertifiedMove := ⟨⟨94, 2, 2, .left, 94⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 94 2 (.bit true) (.left) 94
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 94)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep94]
  rfl
⟩

def row94_0 : CertifiedMove := ⟨⟨94, 0, 0, .right, 102⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 94 0 (.blank) (.right) 102
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 94)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep94]
  rfl
⟩

private theorem rep102 : TypedSKSharedLoop.certificate.representative 102 = ⟨11716, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row102_3 : CertifiedMove := ⟨⟨102, 3, 3, .stay, 109⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 102 3 (.sep) (.stay) 109
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 102)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep102]
  rfl
⟩

private theorem rep109 : TypedSKSharedLoop.certificate.representative 109 = ⟨79, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row109_3 : CertifiedMove := ⟨⟨109, 3, 3, .stay, 116⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 109 3 (.sep) (.stay) 116
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 109)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep109]
  rfl
⟩

private theorem rep116 : TypedSKSharedLoop.certificate.representative 116 = ⟨4538, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row116_3 : CertifiedMove := ⟨⟨116, 3, 3, .right, 123⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 116 3 (.sep) (.right) 123
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 116)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep116]
  rfl
⟩

private theorem rep123 : TypedSKSharedLoop.certificate.representative 123 = ⟨4537, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row123_3 : CertifiedMove := ⟨⟨123, 3, 3, .right, 132⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 123 3 (.sep) (.right) 132
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 123)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep123]
  rfl
⟩

private theorem rep132 : TypedSKSharedLoop.certificate.representative 132 = ⟨4536, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row132_1 : CertifiedMove := ⟨⟨132, 1, 1, .right, 132⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 132 1 (.bit false) (.right) 132
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 132)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep132]
  rfl
⟩

def row132_2 : CertifiedMove := ⟨⟨132, 2, 2, .right, 132⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 132 2 (.bit true) (.right) 132
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 132)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep132]
  rfl
⟩

def row132_3 : CertifiedMove := ⟨⟨132, 3, 3, .right, 141⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 132 3 (.sep) (.right) 141
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 132)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep132]
  rfl
⟩

private theorem rep141 : TypedSKSharedLoop.certificate.representative 141 = ⟨4535, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row141_1 : CertifiedMove := ⟨⟨141, 1, 1, .right, 141⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 141 1 (.bit false) (.right) 141
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 141)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep141]
  rfl
⟩

def row141_3 : CertifiedMove := ⟨⟨141, 3, 3, .right, 156⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 141 3 (.sep) (.right) 156
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 141)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep141]
  rfl
⟩

private theorem rep156 : TypedSKSharedLoop.certificate.representative 156 = ⟨4534, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row156_1 : CertifiedMove := ⟨⟨156, 1, 1, .right, 156⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 156 1 (.bit false) (.right) 156
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 156)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep156]
  rfl
⟩

def row156_3 : CertifiedMove := ⟨⟨156, 3, 3, .right, 165⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 156 3 (.sep) (.right) 165
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 156)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep156]
  rfl
⟩

private theorem rep165 : TypedSKSharedLoop.certificate.representative 165 = ⟨4533, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row165_3 : CertifiedMove := ⟨⟨165, 3, 3, .stay, 174⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 165 3 (.sep) (.stay) 174
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 165)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep165]
  rfl
⟩

private theorem rep174 : TypedSKSharedLoop.certificate.representative 174 = ⟨4541, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row174_3 : CertifiedMove := ⟨⟨174, 3, 2, .right, 187⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 174 3 (.bit true) (.right) 187
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 174)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep174]
  rfl
⟩

private theorem rep187 : TypedSKSharedLoop.certificate.representative 187 = ⟨4529, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row187_0 : CertifiedMove := ⟨⟨187, 0, 3, .stay, 186⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 187 0 (.sep) (.stay) 186
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 187)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep187]
  rfl
⟩

private theorem rep186 : TypedSKSharedLoop.certificate.representative 186 = ⟨4530, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row186_3 : CertifiedMove := ⟨⟨186, 3, 3, .stay, 199⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 186 3 (.sep) (.stay) 199
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 186)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep186]
  rfl
⟩

private theorem rep199 : TypedSKSharedLoop.certificate.representative 199 = ⟨4531, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row199_3 : CertifiedMove := ⟨⟨199, 3, 3, .left, 199⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 199 3 (.sep) (.left) 199
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 199)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep199]
  rfl
⟩

def row199_2 : CertifiedMove := ⟨⟨199, 2, 2, .left, 199⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 199 2 (.bit true) (.left) 199
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 199)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep199]
  rfl
⟩

def row199_1 : CertifiedMove := ⟨⟨199, 1, 1, .left, 199⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 199 1 (.bit false) (.left) 199
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 199)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep199]
  rfl
⟩

def row199_0 : CertifiedMove := ⟨⟨199, 0, 0, .right, 18⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 199 0 (.blank) (.right) 18
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 199)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep199]
  rfl
⟩

def row30_1 : CertifiedMove := ⟨⟨30, 1, 1, .stay, 33⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 30 1 (.bit false) (.stay) 33
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 30)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep30]
  rfl
⟩

def row33_1 : CertifiedMove := ⟨⟨33, 1, 1, .stay, 36⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 33 1 (.bit false) (.stay) 36
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 33)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep33]
  rfl
⟩

private theorem rep36 : TypedSKSharedLoop.certificate.representative 36 = ⟨11691, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row36_1 : CertifiedMove := ⟨⟨36, 1, 1, .right, 41⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 36 1 (.bit false) (.right) 41
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 36)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep36]
  rfl
⟩

private theorem rep41 : TypedSKSharedLoop.certificate.representative 41 = ⟨11692, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row41_2 : CertifiedMove := ⟨⟨41, 2, 2, .left, 48⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 41 2 (.bit true) (.left) 48
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 41)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep41]
  rfl
⟩

private theorem rep48 : TypedSKSharedLoop.certificate.representative 48 = ⟨11698, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row48_1 : CertifiedMove := ⟨⟨48, 1, 2, .right, 36⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 48 1 (.bit true) (.right) 36
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 48)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep48]
  rfl
⟩

def row36_2 : CertifiedMove := ⟨⟨36, 2, 2, .right, 41⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 36 2 (.bit true) (.right) 41
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 36)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep36]
  rfl
⟩

def row41_1 : CertifiedMove := ⟨⟨41, 1, 1, .left, 47⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 41 1 (.bit false) (.left) 47
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 41)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep41]
  rfl
⟩

private theorem rep47 : TypedSKSharedLoop.certificate.representative 47 = ⟨11697, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row47_2 : CertifiedMove := ⟨⟨47, 2, 1, .right, 36⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 47 2 (.bit false) (.right) 36
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 47)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep47]
  rfl
⟩

def row47_1 : CertifiedMove := ⟨⟨47, 1, 1, .right, 36⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 47 1 (.bit false) (.right) 36
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 47)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep47]
  rfl
⟩

def row48_2 : CertifiedMove := ⟨⟨48, 2, 2, .right, 36⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 48 2 (.bit true) (.right) 36
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 48)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep48]
  rfl
⟩

def row41_3 : CertifiedMove := ⟨⟨41, 3, 3, .left, 49⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 41 3 (.sep) (.left) 49
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 41)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep41]
  rfl
⟩

private theorem rep49 : TypedSKSharedLoop.certificate.representative 49 = ⟨11699, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row49_1 : CertifiedMove := ⟨⟨49, 1, 3, .right, 36⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 49 1 (.sep) (.right) 36
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 49)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep49]
  rfl
⟩

def row36_3 : CertifiedMove := ⟨⟨36, 3, 3, .right, 41⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 36 3 (.sep) (.right) 41
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 36)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep36]
  rfl
⟩

def row47_3 : CertifiedMove := ⟨⟨47, 3, 1, .right, 36⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 47 3 (.bit false) (.right) 36
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 47)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep47]
  rfl
⟩

def row48_3 : CertifiedMove := ⟨⟨48, 3, 2, .right, 36⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 48 3 (.bit true) (.right) 36
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 48)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep48]
  rfl
⟩

def row49_2 : CertifiedMove := ⟨⟨49, 2, 3, .right, 36⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 49 2 (.sep) (.right) 36
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 49)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep49]
  rfl
⟩

def row41_0 : CertifiedMove := ⟨⟨41, 0, 0, .left, 46⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 41 0 (.blank) (.left) 46
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 41)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep41]
  rfl
⟩

private theorem rep46 : TypedSKSharedLoop.certificate.representative 46 = ⟨11694, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row46_3 : CertifiedMove := ⟨⟨46, 3, 0, .stay, 57⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 46 3 (.blank) (.stay) 57
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 46)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep46]
  rfl
⟩

private theorem rep57 : TypedSKSharedLoop.certificate.representative 57 = ⟨11695, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row57_0 : CertifiedMove := ⟨⟨57, 0, 0, .stay, 65⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 57 0 (.blank) (.stay) 65
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 57)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep57]
  rfl
⟩

private theorem rep65 : TypedSKSharedLoop.certificate.representative 65 = ⟨11700, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row65_0 : CertifiedMove := ⟨⟨65, 0, 0, .left, 73⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 65 0 (.blank) (.left) 73
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 65)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep65]
  rfl
⟩

private theorem rep73 : TypedSKSharedLoop.certificate.representative 73 = ⟨11701, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row73_3 : CertifiedMove := ⟨⟨73, 3, 3, .stay, 93⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 73 3 (.sep) (.stay) 93
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 73)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep73]
  rfl
⟩

private theorem rep93 : TypedSKSharedLoop.certificate.representative 93 = ⟨11702, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row93_3 : CertifiedMove := ⟨⟨93, 3, 3, .left, 93⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 93 3 (.sep) (.left) 93
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 93)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep93]
  rfl
⟩

def row93_2 : CertifiedMove := ⟨⟨93, 2, 2, .left, 93⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 93 2 (.bit true) (.left) 93
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 93)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep93]
  rfl
⟩

def row93_1 : CertifiedMove := ⟨⟨93, 1, 1, .left, 93⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 93 1 (.bit false) (.left) 93
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 93)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep93]
  rfl
⟩

def row93_0 : CertifiedMove := ⟨⟨93, 0, 0, .right, 101⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 93 0 (.blank) (.right) 101
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 93)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep93]
  rfl
⟩

private theorem rep101 : TypedSKSharedLoop.certificate.representative 101 = ⟨11703, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row101_3 : CertifiedMove := ⟨⟨101, 3, 3, .stay, 108⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 101 3 (.sep) (.stay) 108
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 101)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep101]
  rfl
⟩

private theorem rep108 : TypedSKSharedLoop.certificate.representative 108 = ⟨78, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row108_3 : CertifiedMove := ⟨⟨108, 3, 3, .stay, 115⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 108 3 (.sep) (.stay) 115
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 108)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep108]
  rfl
⟩

private theorem rep115 : TypedSKSharedLoop.certificate.representative 115 = ⟨4525, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row115_3 : CertifiedMove := ⟨⟨115, 3, 3, .right, 122⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 115 3 (.sep) (.right) 122
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 115)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep115]
  rfl
⟩

private theorem rep122 : TypedSKSharedLoop.certificate.representative 122 = ⟨4524, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row122_3 : CertifiedMove := ⟨⟨122, 3, 3, .right, 131⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 122 3 (.sep) (.right) 131
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 122)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep122]
  rfl
⟩

private theorem rep131 : TypedSKSharedLoop.certificate.representative 131 = ⟨4523, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row131_2 : CertifiedMove := ⟨⟨131, 2, 2, .right, 131⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 131 2 (.bit true) (.right) 131
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 131)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep131]
  rfl
⟩

def row131_1 : CertifiedMove := ⟨⟨131, 1, 1, .right, 131⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 131 1 (.bit false) (.right) 131
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 131)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep131]
  rfl
⟩

def row131_3 : CertifiedMove := ⟨⟨131, 3, 3, .right, 140⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 131 3 (.sep) (.right) 140
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 131)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep131]
  rfl
⟩

private theorem rep140 : TypedSKSharedLoop.certificate.representative 140 = ⟨4522, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row140_1 : CertifiedMove := ⟨⟨140, 1, 1, .right, 140⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 140 1 (.bit false) (.right) 140
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 140)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep140]
  rfl
⟩

def row140_3 : CertifiedMove := ⟨⟨140, 3, 3, .right, 155⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 140 3 (.sep) (.right) 155
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 140)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep140]
  rfl
⟩

private theorem rep155 : TypedSKSharedLoop.certificate.representative 155 = ⟨4521, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row155_1 : CertifiedMove := ⟨⟨155, 1, 1, .right, 155⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 155 1 (.bit false) (.right) 155
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 155)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep155]
  rfl
⟩

def row155_3 : CertifiedMove := ⟨⟨155, 3, 3, .right, 164⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 155 3 (.sep) (.right) 164
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 155)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep155]
  rfl
⟩

private theorem rep164 : TypedSKSharedLoop.certificate.representative 164 = ⟨4520, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row164_2 : CertifiedMove := ⟨⟨164, 2, 2, .stay, 173⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 164 2 (.bit true) (.stay) 173
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 164)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep164]
  rfl
⟩

private theorem rep173 : TypedSKSharedLoop.certificate.representative 173 = ⟨4527, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row173_2 : CertifiedMove := ⟨⟨173, 2, 1, .right, 174⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 173 2 (.bit false) (.right) 174
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 173)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep173]
  rfl
⟩

def row53_2 : CertifiedMove := ⟨⟨53, 2, 3, .right, 37⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 53 2 (.sep) (.right) 37
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 53)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep53]
  rfl
⟩

def row165_1 : CertifiedMove := ⟨⟨165, 1, 1, .stay, 174⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 165 1 (.bit false) (.stay) 174
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 165)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep165]
  rfl
⟩

def row174_1 : CertifiedMove := ⟨⟨174, 1, 2, .right, 173⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 174 1 (.bit true) (.right) 173
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 174)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep174]
  rfl
⟩

def row164_1 : CertifiedMove := ⟨⟨164, 1, 1, .stay, 173⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 164 1 (.bit false) (.stay) 173
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 164)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep164]
  rfl
⟩

def row173_1 : CertifiedMove := ⟨⟨173, 1, 1, .right, 173⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 173 1 (.bit false) (.right) 173
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 173)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep173]
  rfl
⟩

end Roadmap45.NormalFullContinuation
