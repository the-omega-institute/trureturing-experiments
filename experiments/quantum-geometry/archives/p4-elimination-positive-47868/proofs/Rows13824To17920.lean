import ContinuationKernel

set_option autoImplicit false
set_option maxRecDepth 8192

namespace Roadmap45.NormalFullContinuation

open D5.S0.Computability.WordNetwork
open D5.S0.Rewriting
open D5.S0.Computability.BinaryMachine.ControlQuotient
open private compile_cell_move from NormalTail

private theorem rep477 : TypedSKSharedLoop.certificate.representative 477 = ⟨10841, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row477_1 : CertifiedMove := ⟨⟨477, 1, 3, .right, 433⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 477 1 (.sep) (.right) 433
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 477)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep477]
  rfl
⟩

def row477_3 : CertifiedMove := ⟨⟨477, 3, 3, .right, 433⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 477 3 (.sep) (.right) 433
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 477)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep477]
  rfl
⟩

private theorem rep446 : TypedSKSharedLoop.certificate.representative 446 = ⟨10834, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row446_0 : CertifiedMove := ⟨⟨446, 0, 0, .left, 474⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 446 0 (.blank) (.left) 474
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 446)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep446]
  rfl
⟩

private theorem rep474 : TypedSKSharedLoop.certificate.representative 474 = ⟨10836, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row474_3 : CertifiedMove := ⟨⟨474, 3, 0, .stay, 488⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 474 3 (.blank) (.stay) 488
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 474)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep474]
  rfl
⟩

private theorem rep488 : TypedSKSharedLoop.certificate.representative 488 = ⟨10837, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row488_0 : CertifiedMove := ⟨⟨488, 0, 0, .stay, 499⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 488 0 (.blank) (.stay) 499
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 488)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep488]
  rfl
⟩

private theorem rep499 : TypedSKSharedLoop.certificate.representative 499 = ⟨10842, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row499_0 : CertifiedMove := ⟨⟨499, 0, 0, .left, 510⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 499 0 (.blank) (.left) 510
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 499)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep499]
  rfl
⟩

private theorem rep510 : TypedSKSharedLoop.certificate.representative 510 = ⟨10843, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row510_3 : CertifiedMove := ⟨⟨510, 3, 3, .stay, 523⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 510 3 (.sep) (.stay) 523
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 510)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep510]
  rfl
⟩

private theorem rep523 : TypedSKSharedLoop.certificate.representative 523 = ⟨10844, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row523_3 : CertifiedMove := ⟨⟨523, 3, 3, .left, 523⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 523 3 (.sep) (.left) 523
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 523)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep523]
  rfl
⟩

def row523_1 : CertifiedMove := ⟨⟨523, 1, 1, .left, 523⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 523 1 (.bit false) (.left) 523
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 523)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep523]
  rfl
⟩

def row523_2 : CertifiedMove := ⟨⟨523, 2, 2, .left, 523⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 523 2 (.bit true) (.left) 523
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 523)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep523]
  rfl
⟩

def row523_0 : CertifiedMove := ⟨⟨523, 0, 0, .right, 536⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 523 0 (.blank) (.right) 536
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 523)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep523]
  rfl
⟩

private theorem rep536 : TypedSKSharedLoop.certificate.representative 536 = ⟨10845, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row536_3 : CertifiedMove := ⟨⟨536, 3, 3, .stay, 558⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 536 3 (.sep) (.stay) 558
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 536)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep536]
  rfl
⟩

private theorem rep558 : TypedSKSharedLoop.certificate.representative 558 = ⟨12, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row558_3 : CertifiedMove := ⟨⟨558, 3, 3, .stay, 572⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 558 3 (.sep) (.stay) 572
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 558)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep558]
  rfl
⟩

private theorem rep572 : TypedSKSharedLoop.certificate.representative 572 = ⟨2753, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row572_3 : CertifiedMove := ⟨⟨572, 3, 3, .right, 590⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 572 3 (.sep) (.right) 590
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 572)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep572]
  rfl
⟩

private theorem rep590 : TypedSKSharedLoop.certificate.representative 590 = ⟨2752, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row590_1 : CertifiedMove := ⟨⟨590, 1, 1, .right, 590⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 590 1 (.bit false) (.right) 590
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 590)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep590]
  rfl
⟩

def row590_2 : CertifiedMove := ⟨⟨590, 2, 2, .right, 590⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 590 2 (.bit true) (.right) 590
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 590)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep590]
  rfl
⟩

def row590_3 : CertifiedMove := ⟨⟨590, 3, 3, .right, 602⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 590 3 (.sep) (.right) 602
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 590)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep590]
  rfl
⟩

private theorem rep602 : TypedSKSharedLoop.certificate.representative 602 = ⟨2751, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row602_1 : CertifiedMove := ⟨⟨602, 1, 1, .stay, 360⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 602 1 (.bit false) (.stay) 360
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 602)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep602]
  rfl
⟩

private theorem rep413 : TypedSKSharedLoop.certificate.representative 413 = ⟨371, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row413_1 : CertifiedMove := ⟨⟨413, 1, 1, .stay, 422⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 413 1 (.bit false) (.stay) 422
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 413)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep413]
  rfl
⟩

private theorem rep422 : TypedSKSharedLoop.certificate.representative 422 = ⟨2147, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row422_1 : CertifiedMove := ⟨⟨422, 1, 1, .stay, 432⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 422 1 (.bit false) (.stay) 432
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 422)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep422]
  rfl
⟩

private theorem rep432 : TypedSKSharedLoop.certificate.representative 432 = ⟨10937, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row432_1 : CertifiedMove := ⟨⟨432, 1, 1, .right, 445⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 432 1 (.bit false) (.right) 445
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 432)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep432]
  rfl
⟩

private theorem rep445 : TypedSKSharedLoop.certificate.representative 445 = ⟨10938, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row445_1 : CertifiedMove := ⟨⟨445, 1, 1, .left, 471⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 445 1 (.bit false) (.left) 471
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 445)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep445]
  rfl
⟩

private theorem rep471 : TypedSKSharedLoop.certificate.representative 471 = ⟨10943, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row471_1 : CertifiedMove := ⟨⟨471, 1, 1, .right, 432⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 471 1 (.bit false) (.right) 432
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 471)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep471]
  rfl
⟩

def row445_2 : CertifiedMove := ⟨⟨445, 2, 2, .left, 472⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 445 2 (.bit true) (.left) 472
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 445)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep445]
  rfl
⟩

private theorem rep472 : TypedSKSharedLoop.certificate.representative 472 = ⟨10944, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row472_1 : CertifiedMove := ⟨⟨472, 1, 2, .right, 432⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 472 1 (.bit true) (.right) 432
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 472)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep472]
  rfl
⟩

def row432_2 : CertifiedMove := ⟨⟨432, 2, 2, .right, 445⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 432 2 (.bit true) (.right) 445
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 432)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep432]
  rfl
⟩

def row471_2 : CertifiedMove := ⟨⟨471, 2, 1, .right, 432⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 471 2 (.bit false) (.right) 432
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 471)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep471]
  rfl
⟩

def row445_3 : CertifiedMove := ⟨⟨445, 3, 3, .left, 473⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 445 3 (.sep) (.left) 473
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 445)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep445]
  rfl
⟩

private theorem rep473 : TypedSKSharedLoop.certificate.representative 473 = ⟨10945, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row473_2 : CertifiedMove := ⟨⟨473, 2, 3, .right, 432⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 473 2 (.sep) (.right) 432
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 473)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep473]
  rfl
⟩

def row432_3 : CertifiedMove := ⟨⟨432, 3, 3, .right, 445⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 432 3 (.sep) (.right) 445
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 432)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep432]
  rfl
⟩

def row472_3 : CertifiedMove := ⟨⟨472, 3, 2, .right, 432⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 472 3 (.bit true) (.right) 432
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 472)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep472]
  rfl
⟩

def row472_2 : CertifiedMove := ⟨⟨472, 2, 2, .right, 432⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 472 2 (.bit true) (.right) 432
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 472)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep472]
  rfl
⟩

def row473_1 : CertifiedMove := ⟨⟨473, 1, 3, .right, 432⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 473 1 (.sep) (.right) 432
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 473)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep473]
  rfl
⟩

def row473_3 : CertifiedMove := ⟨⟨473, 3, 3, .right, 432⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 473 3 (.sep) (.right) 432
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 473)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep473]
  rfl
⟩

def row445_0 : CertifiedMove := ⟨⟨445, 0, 0, .left, 470⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 445 0 (.blank) (.left) 470
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 445)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep445]
  rfl
⟩

private theorem rep470 : TypedSKSharedLoop.certificate.representative 470 = ⟨10940, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row470_3 : CertifiedMove := ⟨⟨470, 3, 0, .stay, 487⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 470 3 (.blank) (.stay) 487
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 470)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep470]
  rfl
⟩

private theorem rep487 : TypedSKSharedLoop.certificate.representative 487 = ⟨10941, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row487_0 : CertifiedMove := ⟨⟨487, 0, 0, .stay, 498⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 487 0 (.blank) (.stay) 498
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 487)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep487]
  rfl
⟩

private theorem rep498 : TypedSKSharedLoop.certificate.representative 498 = ⟨10946, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row498_0 : CertifiedMove := ⟨⟨498, 0, 0, .left, 509⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 498 0 (.blank) (.left) 509
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 498)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep498]
  rfl
⟩

private theorem rep509 : TypedSKSharedLoop.certificate.representative 509 = ⟨10947, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row509_3 : CertifiedMove := ⟨⟨509, 3, 3, .stay, 522⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 509 3 (.sep) (.stay) 522
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 509)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep509]
  rfl
⟩

private theorem rep522 : TypedSKSharedLoop.certificate.representative 522 = ⟨10948, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row522_3 : CertifiedMove := ⟨⟨522, 3, 3, .left, 522⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 522 3 (.sep) (.left) 522
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 522)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep522]
  rfl
⟩

def row522_1 : CertifiedMove := ⟨⟨522, 1, 1, .left, 522⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 522 1 (.bit false) (.left) 522
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 522)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep522]
  rfl
⟩

def row522_2 : CertifiedMove := ⟨⟨522, 2, 2, .left, 522⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 522 2 (.bit true) (.left) 522
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 522)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep522]
  rfl
⟩

def row522_0 : CertifiedMove := ⟨⟨522, 0, 0, .right, 535⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 522 0 (.blank) (.right) 535
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 522)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep522]
  rfl
⟩

private theorem rep535 : TypedSKSharedLoop.certificate.representative 535 = ⟨10949, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row535_3 : CertifiedMove := ⟨⟨535, 3, 3, .stay, 557⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 535 3 (.sep) (.stay) 557
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 535)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep535]
  rfl
⟩

private theorem rep557 : TypedSKSharedLoop.certificate.representative 557 = ⟨20, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row557_3 : CertifiedMove := ⟨⟨557, 3, 3, .stay, 571⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 557 3 (.sep) (.stay) 571
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 557)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep557]
  rfl
⟩

private theorem rep571 : TypedSKSharedLoop.certificate.representative 571 = ⟨3145, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row571_3 : CertifiedMove := ⟨⟨571, 3, 3, .right, 589⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 571 3 (.sep) (.right) 589
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 571)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep571]
  rfl
⟩

private theorem rep589 : TypedSKSharedLoop.certificate.representative 589 = ⟨3144, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row589_1 : CertifiedMove := ⟨⟨589, 1, 1, .right, 589⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 589 1 (.bit false) (.right) 589
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 589)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep589]
  rfl
⟩

def row589_2 : CertifiedMove := ⟨⟨589, 2, 2, .right, 589⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 589 2 (.bit true) (.right) 589
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 589)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep589]
  rfl
⟩

def row589_3 : CertifiedMove := ⟨⟨589, 3, 3, .right, 601⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 589 3 (.sep) (.right) 601
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 589)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep589]
  rfl
⟩

private theorem rep601 : TypedSKSharedLoop.certificate.representative 601 = ⟨3143, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row601_2 : CertifiedMove := ⟨⟨601, 2, 2, .stay, 609⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 601 2 (.bit true) (.stay) 609
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 601)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep601]
  rfl
⟩

private theorem rep609 : TypedSKSharedLoop.certificate.representative 609 = ⟨3150, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row609_2 : CertifiedMove := ⟨⟨609, 2, 1, .right, 617⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 609 2 (.bit false) (.right) 617
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 609)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep609]
  rfl
⟩

private theorem rep617 : TypedSKSharedLoop.certificate.representative 617 = ⟨3151, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row617_1 : CertifiedMove := ⟨⟨617, 1, 2, .right, 609⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 617 1 (.bit true) (.right) 609
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 617)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep617]
  rfl
⟩

def row617_2 : CertifiedMove := ⟨⟨617, 2, 2, .right, 617⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 617 2 (.bit true) (.right) 617
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 617)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep617]
  rfl
⟩

def row609_1 : CertifiedMove := ⟨⟨609, 1, 1, .right, 609⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 609 1 (.bit false) (.right) 609
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 609)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep609]
  rfl
⟩

def row609_3 : CertifiedMove := ⟨⟨609, 3, 1, .right, 618⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 609 3 (.bit false) (.right) 618
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 609)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep609]
  rfl
⟩

private theorem rep618 : TypedSKSharedLoop.certificate.representative 618 = ⟨3152, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row618_3 : CertifiedMove := ⟨⟨618, 3, 3, .right, 618⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 618 3 (.sep) (.right) 618
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 618)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep618]
  rfl
⟩

def row618_0 : CertifiedMove := ⟨⟨618, 0, 3, .stay, 616⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 618 0 (.sep) (.stay) 616
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 618)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep618]
  rfl
⟩

private theorem rep616 : TypedSKSharedLoop.certificate.representative 616 = ⟨3153, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row616_3 : CertifiedMove := ⟨⟨616, 3, 3, .stay, 625⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 616 3 (.sep) (.stay) 625
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 616)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep616]
  rfl
⟩

private theorem rep625 : TypedSKSharedLoop.certificate.representative 625 = ⟨3154, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row625_3 : CertifiedMove := ⟨⟨625, 3, 3, .left, 625⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 625 3 (.sep) (.left) 625
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 625)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep625]
  rfl
⟩

def row625_1 : CertifiedMove := ⟨⟨625, 1, 1, .left, 625⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 625 1 (.bit false) (.left) 625
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 625)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep625]
  rfl
⟩

def row625_2 : CertifiedMove := ⟨⟨625, 2, 2, .left, 625⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 625 2 (.bit true) (.left) 625
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 625)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep625]
  rfl
⟩

def row625_0 : CertifiedMove := ⟨⟨625, 0, 0, .right, 632⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 625 0 (.blank) (.right) 632
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 625)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep625]
  rfl
⟩

private theorem rep632 : TypedSKSharedLoop.certificate.representative 632 = ⟨3155, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row632_3 : CertifiedMove := ⟨⟨632, 3, 3, .stay, 641⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 632 3 (.sep) (.stay) 641
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 632)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep632]
  rfl
⟩

private theorem rep641 : TypedSKSharedLoop.certificate.representative 641 = ⟨26, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row641_3 : CertifiedMove := ⟨⟨641, 3, 3, .stay, 648⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 641 3 (.sep) (.stay) 648
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 641)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep641]
  rfl
⟩

private theorem rep648 : TypedSKSharedLoop.certificate.representative 648 = ⟨3266, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row648_3 : CertifiedMove := ⟨⟨648, 3, 3, .right, 655⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 648 3 (.sep) (.right) 655
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 648)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep648]
  rfl
⟩

private theorem rep655 : TypedSKSharedLoop.certificate.representative 655 = ⟨3265, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row655_1 : CertifiedMove := ⟨⟨655, 1, 1, .right, 655⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 655 1 (.bit false) (.right) 655
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 655)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep655]
  rfl
⟩

def row655_2 : CertifiedMove := ⟨⟨655, 2, 2, .right, 655⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 655 2 (.bit true) (.right) 655
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 655)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep655]
  rfl
⟩

def row655_3 : CertifiedMove := ⟨⟨655, 3, 3, .right, 667⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 655 3 (.sep) (.right) 667
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 655)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep655]
  rfl
⟩

private theorem rep667 : TypedSKSharedLoop.certificate.representative 667 = ⟨3264, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row667_1 : CertifiedMove := ⟨⟨667, 1, 1, .stay, 675⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 667 1 (.bit false) (.stay) 675
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 667)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep667]
  rfl
⟩

private theorem rep675 : TypedSKSharedLoop.certificate.representative 675 = ⟨3272, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row675_1 : CertifiedMove := ⟨⟨675, 1, 2, .right, 692⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 675 1 (.bit true) (.right) 692
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 675)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep675]
  rfl
⟩

private theorem rep692 : TypedSKSharedLoop.certificate.representative 692 = ⟨3271, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row692_2 : CertifiedMove := ⟨⟨692, 2, 1, .right, 675⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 692 2 (.bit false) (.right) 675
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 692)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep692]
  rfl
⟩

def row675_2 : CertifiedMove := ⟨⟨675, 2, 2, .right, 675⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 675 2 (.bit true) (.right) 675
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 675)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep675]
  rfl
⟩

def row692_1 : CertifiedMove := ⟨⟨692, 1, 1, .right, 692⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 692 1 (.bit false) (.right) 692
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 692)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep692]
  rfl
⟩

def row692_3 : CertifiedMove := ⟨⟨692, 3, 1, .right, 693⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 692 3 (.bit false) (.right) 693
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 692)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep692]
  rfl
⟩

private theorem rep693 : TypedSKSharedLoop.certificate.representative 693 = ⟨3273, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row693_3 : CertifiedMove := ⟨⟨693, 3, 3, .right, 693⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 693 3 (.sep) (.right) 693
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 693)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep693]
  rfl
⟩

def row693_0 : CertifiedMove := ⟨⟨693, 0, 3, .stay, 691⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 693 0 (.sep) (.stay) 691
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 693)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep693]
  rfl
⟩

private theorem rep691 : TypedSKSharedLoop.certificate.representative 691 = ⟨3274, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row691_3 : CertifiedMove := ⟨⟨691, 3, 3, .stay, 703⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 691 3 (.sep) (.stay) 703
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 691)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep691]
  rfl
⟩

private theorem rep703 : TypedSKSharedLoop.certificate.representative 703 = ⟨3275, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row703_3 : CertifiedMove := ⟨⟨703, 3, 3, .left, 703⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 703 3 (.sep) (.left) 703
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 703)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep703]
  rfl
⟩

def row703_1 : CertifiedMove := ⟨⟨703, 1, 1, .left, 703⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 703 1 (.bit false) (.left) 703
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 703)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep703]
  rfl
⟩

def row703_2 : CertifiedMove := ⟨⟨703, 2, 2, .left, 703⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 703 2 (.bit true) (.left) 703
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 703)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep703]
  rfl
⟩

def row703_0 : CertifiedMove := ⟨⟨703, 0, 0, .right, 727⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 703 0 (.blank) (.right) 727
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 703)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep703]
  rfl
⟩

private theorem rep727 : TypedSKSharedLoop.certificate.representative 727 = ⟨3276, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row727_3 : CertifiedMove := ⟨⟨727, 3, 3, .stay, 739⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 727 3 (.sep) (.stay) 739
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 727)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep727]
  rfl
⟩

private theorem rep739 : TypedSKSharedLoop.certificate.representative 739 = ⟨30, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row739_3 : CertifiedMove := ⟨⟨739, 3, 3, .stay, 757⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 739 3 (.sep) (.stay) 757
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 739)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep739]
  rfl
⟩

private theorem rep757 : TypedSKSharedLoop.certificate.representative 757 = ⟨3334, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row757_3 : CertifiedMove := ⟨⟨757, 3, 3, .right, 769⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 757 3 (.sep) (.right) 769
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 757)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep757]
  rfl
⟩

private theorem rep769 : TypedSKSharedLoop.certificate.representative 769 = ⟨3333, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row769_1 : CertifiedMove := ⟨⟨769, 1, 1, .right, 769⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 769 1 (.bit false) (.right) 769
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 769)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep769]
  rfl
⟩

def row769_2 : CertifiedMove := ⟨⟨769, 2, 2, .right, 769⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 769 2 (.bit true) (.right) 769
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 769)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep769]
  rfl
⟩

def row769_3 : CertifiedMove := ⟨⟨769, 3, 3, .right, 780⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 769 3 (.sep) (.right) 780
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 769)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep769]
  rfl
⟩

private theorem rep780 : TypedSKSharedLoop.certificate.representative 780 = ⟨3332, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row780_2 : CertifiedMove := ⟨⟨780, 2, 2, .stay, 793⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 780 2 (.bit true) (.stay) 793
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 780)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep780]
  rfl
⟩

private theorem rep793 : TypedSKSharedLoop.certificate.representative 793 = ⟨3339, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row793_2 : CertifiedMove := ⟨⟨793, 2, 1, .right, 805⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 793 2 (.bit false) (.right) 805
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 793)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep793]
  rfl
⟩

private theorem rep805 : TypedSKSharedLoop.certificate.representative 805 = ⟨3340, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row805_1 : CertifiedMove := ⟨⟨805, 1, 2, .right, 793⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 805 1 (.bit true) (.right) 793
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 805)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep805]
  rfl
⟩

def row805_2 : CertifiedMove := ⟨⟨805, 2, 2, .right, 805⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 805 2 (.bit true) (.right) 805
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 805)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep805]
  rfl
⟩

def row793_1 : CertifiedMove := ⟨⟨793, 1, 1, .right, 793⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 793 1 (.bit false) (.right) 793
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 793)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep793]
  rfl
⟩

def row793_3 : CertifiedMove := ⟨⟨793, 3, 1, .right, 806⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 793 3 (.bit false) (.right) 806
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 793)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep793]
  rfl
⟩

private theorem rep806 : TypedSKSharedLoop.certificate.representative 806 = ⟨3341, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row806_3 : CertifiedMove := ⟨⟨806, 3, 3, .right, 806⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 806 3 (.sep) (.right) 806
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 806)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep806]
  rfl
⟩

def row806_0 : CertifiedMove := ⟨⟨806, 0, 3, .stay, 804⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 806 0 (.sep) (.stay) 804
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 806)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep806]
  rfl
⟩

private theorem rep804 : TypedSKSharedLoop.certificate.representative 804 = ⟨3342, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row804_3 : CertifiedMove := ⟨⟨804, 3, 3, .stay, 819⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 804 3 (.sep) (.stay) 819
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 804)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep804]
  rfl
⟩

private theorem rep819 : TypedSKSharedLoop.certificate.representative 819 = ⟨3343, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row819_3 : CertifiedMove := ⟨⟨819, 3, 3, .left, 819⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 819 3 (.sep) (.left) 819
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 819)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep819]
  rfl
⟩

def row819_1 : CertifiedMove := ⟨⟨819, 1, 1, .left, 819⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 819 1 (.bit false) (.left) 819
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 819)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep819]
  rfl
⟩

def row819_2 : CertifiedMove := ⟨⟨819, 2, 2, .left, 819⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 819 2 (.bit true) (.left) 819
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 819)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep819]
  rfl
⟩

def row819_0 : CertifiedMove := ⟨⟨819, 0, 0, .right, 832⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 819 0 (.blank) (.right) 832
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 819)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep819]
  rfl
⟩

private theorem rep832 : TypedSKSharedLoop.certificate.representative 832 = ⟨3344, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row832_3 : CertifiedMove := ⟨⟨832, 3, 3, .stay, 851⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 832 3 (.sep) (.stay) 851
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 832)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep832]
  rfl
⟩

private theorem rep851 : TypedSKSharedLoop.certificate.representative 851 = ⟨33, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row851_3 : CertifiedMove := ⟨⟨851, 3, 3, .stay, 863⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 851 3 (.sep) (.stay) 863
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 851)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep851]
  rfl
⟩

private theorem rep863 : TypedSKSharedLoop.certificate.representative 863 = ⟨3416, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row863_3 : CertifiedMove := ⟨⟨863, 3, 3, .right, 875⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 863 3 (.sep) (.right) 875
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 863)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep863]
  rfl
⟩

private theorem rep875 : TypedSKSharedLoop.certificate.representative 875 = ⟨3415, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row875_1 : CertifiedMove := ⟨⟨875, 1, 1, .right, 875⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 875 1 (.bit false) (.right) 875
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 875)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep875]
  rfl
⟩

def row875_2 : CertifiedMove := ⟨⟨875, 2, 2, .right, 875⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 875 2 (.bit true) (.right) 875
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 875)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep875]
  rfl
⟩

def row875_3 : CertifiedMove := ⟨⟨875, 3, 3, .right, 898⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 875 3 (.sep) (.right) 898
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 875)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep875]
  rfl
⟩

private theorem rep898 : TypedSKSharedLoop.certificate.representative 898 = ⟨3414, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row898_1 : CertifiedMove := ⟨⟨898, 1, 1, .right, 898⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 898 1 (.bit false) (.right) 898
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 898)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep898]
  rfl
⟩

def row898_2 : CertifiedMove := ⟨⟨898, 2, 2, .right, 898⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 898 2 (.bit true) (.right) 898
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 898)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep898]
  rfl
⟩

def row898_3 : CertifiedMove := ⟨⟨898, 3, 3, .right, 912⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 898 3 (.sep) (.right) 912
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 898)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep898]
  rfl
⟩

private theorem rep912 : TypedSKSharedLoop.certificate.representative 912 = ⟨3413, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row912_3 : CertifiedMove := ⟨⟨912, 3, 3, .stay, 782⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 912 3 (.sep) (.stay) 782
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 912)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep912]
  rfl
⟩

private theorem rep782 : TypedSKSharedLoop.certificate.representative 782 = ⟨3433, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row782_3 : CertifiedMove := ⟨⟨782, 3, 1, .right, 783⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 782 3 (.bit false) (.right) 783
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 782)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep782]
  rfl
⟩

private theorem rep783 : TypedSKSharedLoop.certificate.representative 783 = ⟨3435, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row783_3 : CertifiedMove := ⟨⟨783, 3, 3, .right, 783⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 783 3 (.sep) (.right) 783
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 783)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep783]
  rfl
⟩

def row783_0 : CertifiedMove := ⟨⟨783, 0, 3, .stay, 781⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 783 0 (.sep) (.stay) 781
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 783)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep783]
  rfl
⟩

private theorem rep781 : TypedSKSharedLoop.certificate.representative 781 = ⟨3436, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row781_3 : CertifiedMove := ⟨⟨781, 3, 3, .stay, 794⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 781 3 (.sep) (.stay) 794
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 781)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep781]
  rfl
⟩

private theorem rep794 : TypedSKSharedLoop.certificate.representative 794 = ⟨3437, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row794_3 : CertifiedMove := ⟨⟨794, 3, 3, .left, 794⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 794 3 (.sep) (.left) 794
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 794)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep794]
  rfl
⟩

def row794_1 : CertifiedMove := ⟨⟨794, 1, 1, .left, 794⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 794 1 (.bit false) (.left) 794
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 794)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep794]
  rfl
⟩

def row794_2 : CertifiedMove := ⟨⟨794, 2, 2, .left, 794⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 794 2 (.bit true) (.left) 794
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 794)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep794]
  rfl
⟩

def row794_0 : CertifiedMove := ⟨⟨794, 0, 0, .right, 807⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 794 0 (.blank) (.right) 807
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 794)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep794]
  rfl
⟩

private theorem rep807 : TypedSKSharedLoop.certificate.representative 807 = ⟨3438, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row807_3 : CertifiedMove := ⟨⟨807, 3, 3, .stay, 820⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 807 3 (.sep) (.stay) 820
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 807)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep807]
  rfl
⟩

private theorem rep820 : TypedSKSharedLoop.certificate.representative 820 = ⟨36, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row820_3 : CertifiedMove := ⟨⟨820, 3, 3, .stay, 833⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 820 3 (.sep) (.stay) 833
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 820)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep820]
  rfl
⟩

private theorem rep833 : TypedSKSharedLoop.certificate.representative 833 = ⟨2444, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row833_3 : CertifiedMove := ⟨⟨833, 3, 3, .right, 508⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 833 3 (.sep) (.right) 508
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 833)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep833]
  rfl
⟩

private theorem rep508 : TypedSKSharedLoop.certificate.representative 508 = ⟨2443, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row508_1 : CertifiedMove := ⟨⟨508, 1, 1, .right, 508⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 508 1 (.bit false) (.right) 508
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 508)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep508]
  rfl
⟩

def row508_2 : CertifiedMove := ⟨⟨508, 2, 2, .right, 508⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 508 2 (.bit true) (.right) 508
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 508)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep508]
  rfl
⟩

private theorem rep81 : TypedSKSharedLoop.certificate.representative 81 = ⟨10735, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row81_3 : CertifiedMove := ⟨⟨81, 3, 1, .right, 61⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 81 3 (.bit false) (.right) 61
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 81)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep81]
  rfl
⟩

private theorem rep212 : TypedSKSharedLoop.certificate.representative 212 = ⟨10813, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row212_3 : CertifiedMove := ⟨⟨212, 3, 1, .right, 180⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 212 3 (.bit false) (.right) 180
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 212)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep212]
  rfl
⟩

private theorem rep335 : TypedSKSharedLoop.certificate.representative 335 = ⟨2738, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row335_1 : CertifiedMove := ⟨⟨335, 1, 1, .stay, 345⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 335 1 (.bit false) (.stay) 345
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 335)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep335]
  rfl
⟩

private theorem rep361 : TypedSKSharedLoop.certificate.representative 361 = ⟨2747, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row361_1 : CertifiedMove := ⟨⟨361, 1, 3, .right, 345⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 361 1 (.sep) (.right) 345
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 361)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep361]
  rfl
⟩

def row471_3 : CertifiedMove := ⟨⟨471, 3, 1, .right, 432⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 471 3 (.bit false) (.right) 432
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 471)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep471]
  rfl
⟩

def row601_1 : CertifiedMove := ⟨⟨601, 1, 1, .stay, 609⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 601 1 (.bit false) (.stay) 609
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 601)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep601]
  rfl
⟩

def row618_1 : CertifiedMove := ⟨⟨618, 1, 3, .right, 609⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 618 1 (.sep) (.right) 609
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 618)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep618]
  rfl
⟩

def row693_1 : CertifiedMove := ⟨⟨693, 1, 3, .right, 692⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 693 1 (.sep) (.right) 692
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 693)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep693]
  rfl
⟩

def row806_1 : CertifiedMove := ⟨⟨806, 1, 3, .right, 793⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 806 1 (.sep) (.right) 793
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 806)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep806]
  rfl
⟩

def row912_1 : CertifiedMove := ⟨⟨912, 1, 1, .stay, 782⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 912 1 (.bit false) (.stay) 782
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 912)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep912]
  rfl
⟩

def row782_1 : CertifiedMove := ⟨⟨782, 1, 1, .right, 782⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 782 1 (.bit false) (.right) 782
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 782)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep782]
  rfl
⟩

private theorem rep45 : TypedSKSharedLoop.certificate.representative 45 = ⟨317, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row45_1 : CertifiedMove := ⟨⟨45, 1, 1, .stay, 56⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 45 1 (.bit false) (.stay) 56
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 45)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep45]
  rfl
⟩

private theorem rep56 : TypedSKSharedLoop.certificate.representative 56 = ⟨2138, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row56_1 : CertifiedMove := ⟨⟨56, 1, 1, .stay, 63⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 56 1 (.bit false) (.stay) 63
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 56)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep56]
  rfl
⟩

private theorem rep63 : TypedSKSharedLoop.certificate.representative 63 = ⟨10742, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row63_1 : CertifiedMove := ⟨⟨63, 1, 1, .right, 71⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 63 1 (.bit false) (.right) 71
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 63)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep63]
  rfl
⟩

private theorem rep71 : TypedSKSharedLoop.certificate.representative 71 = ⟨10743, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row71_2 : CertifiedMove := ⟨⟨71, 2, 2, .left, 87⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 71 2 (.bit true) (.left) 87
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 71)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep71]
  rfl
⟩

private theorem rep87 : TypedSKSharedLoop.certificate.representative 87 = ⟨10749, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row87_1 : CertifiedMove := ⟨⟨87, 1, 2, .right, 63⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 87 1 (.bit true) (.right) 63
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 87)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep87]
  rfl
⟩

def row63_2 : CertifiedMove := ⟨⟨63, 2, 2, .right, 71⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 63 2 (.bit true) (.right) 71
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 63)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep63]
  rfl
⟩

def row71_3 : CertifiedMove := ⟨⟨71, 3, 3, .left, 88⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 71 3 (.sep) (.left) 88
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 71)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep71]
  rfl
⟩

private theorem rep88 : TypedSKSharedLoop.certificate.representative 88 = ⟨10750, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row88_2 : CertifiedMove := ⟨⟨88, 2, 3, .right, 63⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 88 2 (.sep) (.right) 63
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 88)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep88]
  rfl
⟩

def row63_3 : CertifiedMove := ⟨⟨63, 3, 3, .right, 71⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 63 3 (.sep) (.right) 71
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 63)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep63]
  rfl
⟩

def row71_1 : CertifiedMove := ⟨⟨71, 1, 1, .left, 86⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 71 1 (.bit false) (.left) 86
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 71)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep71]
  rfl
⟩

private theorem rep86 : TypedSKSharedLoop.certificate.representative 86 = ⟨10748, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row86_3 : CertifiedMove := ⟨⟨86, 3, 1, .right, 63⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 86 3 (.bit false) (.right) 63
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 86)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep86]
  rfl
⟩

def row86_2 : CertifiedMove := ⟨⟨86, 2, 1, .right, 63⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 86 2 (.bit false) (.right) 63
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 86)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep86]
  rfl
⟩

def row86_1 : CertifiedMove := ⟨⟨86, 1, 1, .right, 63⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 86 1 (.bit false) (.right) 63
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 86)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep86]
  rfl
⟩

def row87_2 : CertifiedMove := ⟨⟨87, 2, 2, .right, 63⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 87 2 (.bit true) (.right) 63
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 87)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep87]
  rfl
⟩

def row88_1 : CertifiedMove := ⟨⟨88, 1, 3, .right, 63⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 88 1 (.sep) (.right) 63
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 88)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep88]
  rfl
⟩

def row88_3 : CertifiedMove := ⟨⟨88, 3, 3, .right, 63⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 88 3 (.sep) (.right) 63
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 88)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep88]
  rfl
⟩

def row71_0 : CertifiedMove := ⟨⟨71, 0, 0, .left, 85⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 71 0 (.blank) (.left) 85
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 71)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep71]
  rfl
⟩

private theorem rep85 : TypedSKSharedLoop.certificate.representative 85 = ⟨10745, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row85_3 : CertifiedMove := ⟨⟨85, 3, 0, .stay, 99⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 85 3 (.blank) (.stay) 99
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 85)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep85]
  rfl
⟩

private theorem rep99 : TypedSKSharedLoop.certificate.representative 99 = ⟨10746, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row99_0 : CertifiedMove := ⟨⟨99, 0, 0, .stay, 106⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 99 0 (.blank) (.stay) 106
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 99)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep99]
  rfl
⟩

private theorem rep106 : TypedSKSharedLoop.certificate.representative 106 = ⟨10751, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row106_0 : CertifiedMove := ⟨⟨106, 0, 0, .left, 113⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 106 0 (.blank) (.left) 113
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 106)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep106]
  rfl
⟩

private theorem rep113 : TypedSKSharedLoop.certificate.representative 113 = ⟨10752, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row113_3 : CertifiedMove := ⟨⟨113, 3, 3, .stay, 120⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 113 3 (.sep) (.stay) 120
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 113)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep113]
  rfl
⟩

private theorem rep120 : TypedSKSharedLoop.certificate.representative 120 = ⟨10753, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row120_3 : CertifiedMove := ⟨⟨120, 3, 3, .left, 120⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 120 3 (.sep) (.left) 120
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 120)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep120]
  rfl
⟩

def row120_1 : CertifiedMove := ⟨⟨120, 1, 1, .left, 120⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 120 1 (.bit false) (.left) 120
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 120)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep120]
  rfl
⟩

def row120_2 : CertifiedMove := ⟨⟨120, 2, 2, .left, 120⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 120 2 (.bit true) (.left) 120
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 120)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep120]
  rfl
⟩

def row120_0 : CertifiedMove := ⟨⟨120, 0, 0, .right, 129⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 120 0 (.blank) (.right) 129
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 120)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep120]
  rfl
⟩

private theorem rep129 : TypedSKSharedLoop.certificate.representative 129 = ⟨10754, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row129_3 : CertifiedMove := ⟨⟨129, 3, 3, .stay, 138⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 129 3 (.sep) (.stay) 138
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 129)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep129]
  rfl
⟩

private theorem rep138 : TypedSKSharedLoop.certificate.representative 138 = ⟨5, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row138_3 : CertifiedMove := ⟨⟨138, 3, 3, .stay, 153⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 138 3 (.sep) (.stay) 153
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 138)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep138]
  rfl
⟩

private theorem rep153 : TypedSKSharedLoop.certificate.representative 153 = ⟨336, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row153_3 : CertifiedMove := ⟨⟨153, 3, 3, .right, 162⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 153 3 (.sep) (.right) 162
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 153)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep153]
  rfl
⟩

private theorem rep162 : TypedSKSharedLoop.certificate.representative 162 = ⟨335, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row162_2 : CertifiedMove := ⟨⟨162, 2, 2, .stay, 171⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 162 2 (.bit true) (.stay) 171
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 162)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep162]
  rfl
⟩

private theorem rep171 : TypedSKSharedLoop.certificate.representative 171 = ⟨2141, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row171_2 : CertifiedMove := ⟨⟨171, 2, 2, .stay, 183⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 171 2 (.bit true) (.stay) 183
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 171)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep171]
  rfl
⟩

private theorem rep183 : TypedSKSharedLoop.certificate.representative 183 = ⟨10976, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row183_2 : CertifiedMove := ⟨⟨183, 2, 2, .right, 196⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 183 2 (.bit true) (.right) 196
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 183)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep183]
  rfl
⟩

private theorem rep196 : TypedSKSharedLoop.certificate.representative 196 = ⟨10977, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row196_3 : CertifiedMove := ⟨⟨196, 3, 3, .left, 226⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 196 3 (.sep) (.left) 226
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 196)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep196]
  rfl
⟩

private theorem rep226 : TypedSKSharedLoop.certificate.representative 226 = ⟨10984, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row226_2 : CertifiedMove := ⟨⟨226, 2, 3, .right, 183⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 226 2 (.sep) (.right) 183
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 226)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep226]
  rfl
⟩

def row183_3 : CertifiedMove := ⟨⟨183, 3, 3, .right, 196⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 183 3 (.sep) (.right) 196
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 183)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep183]
  rfl
⟩

def row196_1 : CertifiedMove := ⟨⟨196, 1, 1, .left, 224⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 196 1 (.bit false) (.left) 224
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 196)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep196]
  rfl
⟩

private theorem rep224 : TypedSKSharedLoop.certificate.representative 224 = ⟨10982, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row224_3 : CertifiedMove := ⟨⟨224, 3, 1, .right, 183⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 224 3 (.bit false) (.right) 183
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 224)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep224]
  rfl
⟩

def row183_1 : CertifiedMove := ⟨⟨183, 1, 1, .right, 196⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 183 1 (.bit false) (.right) 196
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 183)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep183]
  rfl
⟩

def row196_2 : CertifiedMove := ⟨⟨196, 2, 2, .left, 225⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 196 2 (.bit true) (.left) 225
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 196)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep196]
  rfl
⟩

private theorem rep225 : TypedSKSharedLoop.certificate.representative 225 = ⟨10983, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row225_1 : CertifiedMove := ⟨⟨225, 1, 2, .right, 183⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 225 1 (.bit true) (.right) 183
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 225)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep225]
  rfl
⟩

def row224_2 : CertifiedMove := ⟨⟨224, 2, 1, .right, 183⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 224 2 (.bit false) (.right) 183
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 224)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep224]
  rfl
⟩

def row224_1 : CertifiedMove := ⟨⟨224, 1, 1, .right, 183⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 224 1 (.bit false) (.right) 183
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 224)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep224]
  rfl
⟩

def row225_2 : CertifiedMove := ⟨⟨225, 2, 2, .right, 183⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 225 2 (.bit true) (.right) 183
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 225)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep225]
  rfl
⟩

def row226_1 : CertifiedMove := ⟨⟨226, 1, 3, .right, 183⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 226 1 (.sep) (.right) 183
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 226)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep226]
  rfl
⟩

def row226_3 : CertifiedMove := ⟨⟨226, 3, 3, .right, 183⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 226 3 (.sep) (.right) 183
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 226)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep226]
  rfl
⟩

def row196_0 : CertifiedMove := ⟨⟨196, 0, 0, .left, 223⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 196 0 (.blank) (.left) 223
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 196)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep196]
  rfl
⟩

private theorem rep223 : TypedSKSharedLoop.certificate.representative 223 = ⟨10979, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row223_3 : CertifiedMove := ⟨⟨223, 3, 0, .stay, 244⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 223 3 (.blank) (.stay) 244
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 223)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep223]
  rfl
⟩

private theorem rep244 : TypedSKSharedLoop.certificate.representative 244 = ⟨10980, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row244_0 : CertifiedMove := ⟨⟨244, 0, 0, .stay, 256⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 244 0 (.blank) (.stay) 256
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 244)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep244]
  rfl
⟩

private theorem rep256 : TypedSKSharedLoop.certificate.representative 256 = ⟨10985, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row256_0 : CertifiedMove := ⟨⟨256, 0, 0, .left, 274⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 256 0 (.blank) (.left) 274
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 256)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep256]
  rfl
⟩

private theorem rep274 : TypedSKSharedLoop.certificate.representative 274 = ⟨10986, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row274_3 : CertifiedMove := ⟨⟨274, 3, 3, .stay, 286⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 274 3 (.sep) (.stay) 286
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 274)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep274]
  rfl
⟩

private theorem rep286 : TypedSKSharedLoop.certificate.representative 286 = ⟨10987, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row286_3 : CertifiedMove := ⟨⟨286, 3, 3, .left, 286⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 286 3 (.sep) (.left) 286
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 286)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep286]
  rfl
⟩

def row286_1 : CertifiedMove := ⟨⟨286, 1, 1, .left, 286⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 286 1 (.bit false) (.left) 286
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 286)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep286]
  rfl
⟩

def row286_2 : CertifiedMove := ⟨⟨286, 2, 2, .left, 286⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 286 2 (.bit true) (.left) 286
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 286)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep286]
  rfl
⟩

def row286_0 : CertifiedMove := ⟨⟨286, 0, 0, .right, 298⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 286 0 (.blank) (.right) 298
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 286)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep286]
  rfl
⟩

private theorem rep298 : TypedSKSharedLoop.certificate.representative 298 = ⟨10988, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row298_3 : CertifiedMove := ⟨⟨298, 3, 3, .stay, 308⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 298 3 (.sep) (.stay) 308
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 298)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep298]
  rfl
⟩

private theorem rep308 : TypedSKSharedLoop.certificate.representative 308 = ⟨23, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row308_3 : CertifiedMove := ⟨⟨308, 3, 3, .stay, 318⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 308 3 (.sep) (.stay) 318
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 308)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep308]
  rfl
⟩

private theorem rep318 : TypedSKSharedLoop.certificate.representative 318 = ⟨3239, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row318_3 : CertifiedMove := ⟨⟨318, 3, 3, .right, 328⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 318 3 (.sep) (.right) 328
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 318)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep318]
  rfl
⟩

private theorem rep328 : TypedSKSharedLoop.certificate.representative 328 = ⟨3238, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row328_3 : CertifiedMove := ⟨⟨328, 3, 3, .right, 338⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 328 3 (.sep) (.right) 338
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 328)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep328]
  rfl
⟩

private theorem rep338 : TypedSKSharedLoop.certificate.representative 338 = ⟨3237, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row338_1 : CertifiedMove := ⟨⟨338, 1, 1, .stay, 348⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 338 1 (.bit false) (.stay) 348
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 338)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep338]
  rfl
⟩

private theorem rep348 : TypedSKSharedLoop.certificate.representative 348 = ⟨3245, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row348_1 : CertifiedMove := ⟨⟨348, 1, 2, .right, 369⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 348 1 (.bit true) (.right) 369
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 348)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep348]
  rfl
⟩

private theorem rep369 : TypedSKSharedLoop.certificate.representative 369 = ⟨3244, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row369_2 : CertifiedMove := ⟨⟨369, 2, 1, .right, 348⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 369 2 (.bit false) (.right) 348
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 369)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep369]
  rfl
⟩

def row369_1 : CertifiedMove := ⟨⟨369, 1, 1, .right, 369⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 369 1 (.bit false) (.right) 369
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 369)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep369]
  rfl
⟩

def row348_2 : CertifiedMove := ⟨⟨348, 2, 2, .right, 348⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 348 2 (.bit true) (.right) 348
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 348)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep348]
  rfl
⟩

def row369_3 : CertifiedMove := ⟨⟨369, 3, 1, .right, 370⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 369 3 (.bit false) (.right) 370
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 369)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep369]
  rfl
⟩

private theorem rep370 : TypedSKSharedLoop.certificate.representative 370 = ⟨3246, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row370_1 : CertifiedMove := ⟨⟨370, 1, 3, .right, 369⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 370 1 (.sep) (.right) 369
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 370)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep370]
  rfl
⟩

def row370_3 : CertifiedMove := ⟨⟨370, 3, 3, .right, 370⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 370 3 (.sep) (.right) 370
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 370)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep370]
  rfl
⟩

def row370_0 : CertifiedMove := ⟨⟨370, 0, 3, .stay, 368⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 370 0 (.sep) (.stay) 368
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 370)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep370]
  rfl
⟩

private theorem rep368 : TypedSKSharedLoop.certificate.representative 368 = ⟨3247, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row368_3 : CertifiedMove := ⟨⟨368, 3, 3, .stay, 380⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 368 3 (.sep) (.stay) 380
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 368)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep368]
  rfl
⟩

private theorem rep380 : TypedSKSharedLoop.certificate.representative 380 = ⟨3248, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row380_3 : CertifiedMove := ⟨⟨380, 3, 3, .left, 380⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 380 3 (.sep) (.left) 380
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 380)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep380]
  rfl
⟩

def row380_1 : CertifiedMove := ⟨⟨380, 1, 1, .left, 380⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 380 1 (.bit false) (.left) 380
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 380)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep380]
  rfl
⟩

def row380_2 : CertifiedMove := ⟨⟨380, 2, 2, .left, 380⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 380 2 (.bit true) (.left) 380
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 380)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep380]
  rfl
⟩

def row380_0 : CertifiedMove := ⟨⟨380, 0, 0, .right, 389⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 380 0 (.blank) (.right) 389
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 380)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep380]
  rfl
⟩

private theorem rep389 : TypedSKSharedLoop.certificate.representative 389 = ⟨3249, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row389_3 : CertifiedMove := ⟨⟨389, 3, 3, .stay, 398⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 389 3 (.sep) (.stay) 398
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 389)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep389]
  rfl
⟩

private theorem rep398 : TypedSKSharedLoop.certificate.representative 398 = ⟨29, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row398_3 : CertifiedMove := ⟨⟨398, 3, 3, .stay, 407⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 398 3 (.sep) (.stay) 407
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 398)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep398]
  rfl
⟩

private theorem rep407 : TypedSKSharedLoop.certificate.representative 407 = ⟨2875, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row407_3 : CertifiedMove := ⟨⟨407, 3, 3, .right, 416⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 407 3 (.sep) (.right) 416
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 407)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep407]
  rfl
⟩

private theorem rep416 : TypedSKSharedLoop.certificate.representative 416 = ⟨2874, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row416_3 : CertifiedMove := ⟨⟨416, 3, 3, .right, 425⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 416 3 (.sep) (.right) 425
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 416)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep416]
  rfl
⟩

private theorem rep425 : TypedSKSharedLoop.certificate.representative 425 = ⟨2873, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row425_2 : CertifiedMove := ⟨⟨425, 2, 2, .stay, 436⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 425 2 (.bit true) (.stay) 436
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 425)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep425]
  rfl
⟩

private theorem rep436 : TypedSKSharedLoop.certificate.representative 436 = ⟨2880, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row436_2 : CertifiedMove := ⟨⟨436, 2, 1, .right, 454⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 436 2 (.bit false) (.right) 454
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 436)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep436]
  rfl
⟩

private theorem rep454 : TypedSKSharedLoop.certificate.representative 454 = ⟨2881, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row454_1 : CertifiedMove := ⟨⟨454, 1, 2, .right, 436⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 454 1 (.bit true) (.right) 436
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 454)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep454]
  rfl
⟩

def row436_1 : CertifiedMove := ⟨⟨436, 1, 1, .right, 436⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 436 1 (.bit false) (.right) 436
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 436)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep436]
  rfl
⟩

def row454_2 : CertifiedMove := ⟨⟨454, 2, 2, .right, 454⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 454 2 (.bit true) (.right) 454
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 454)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep454]
  rfl
⟩

def row436_3 : CertifiedMove := ⟨⟨436, 3, 1, .right, 455⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 436 3 (.bit false) (.right) 455
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 436)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep436]
  rfl
⟩

private theorem rep455 : TypedSKSharedLoop.certificate.representative 455 = ⟨2882, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row455_1 : CertifiedMove := ⟨⟨455, 1, 3, .right, 436⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 455 1 (.sep) (.right) 436
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 455)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep455]
  rfl
⟩

def row455_3 : CertifiedMove := ⟨⟨455, 3, 3, .right, 455⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 455 3 (.sep) (.right) 455
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 455)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep455]
  rfl
⟩

def row455_0 : CertifiedMove := ⟨⟨455, 0, 3, .stay, 453⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 455 0 (.sep) (.stay) 453
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 455)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep455]
  rfl
⟩

private theorem rep453 : TypedSKSharedLoop.certificate.representative 453 = ⟨2883, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row453_3 : CertifiedMove := ⟨⟨453, 3, 3, .stay, 480⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 453 3 (.sep) (.stay) 480
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 453)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep453]
  rfl
⟩

private theorem rep480 : TypedSKSharedLoop.certificate.representative 480 = ⟨2884, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row480_3 : CertifiedMove := ⟨⟨480, 3, 3, .left, 480⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 480 3 (.sep) (.left) 480
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 480)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep480]
  rfl
⟩

def row480_1 : CertifiedMove := ⟨⟨480, 1, 1, .left, 480⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 480 1 (.bit false) (.left) 480
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 480)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep480]
  rfl
⟩

def row480_2 : CertifiedMove := ⟨⟨480, 2, 2, .left, 480⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 480 2 (.bit true) (.left) 480
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 480)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep480]
  rfl
⟩

def row480_0 : CertifiedMove := ⟨⟨480, 0, 0, .right, 491⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 480 0 (.blank) (.right) 491
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 480)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep480]
  rfl
⟩

private theorem rep491 : TypedSKSharedLoop.certificate.representative 491 = ⟨2885, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row491_3 : CertifiedMove := ⟨⟨491, 3, 3, .stay, 502⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 491 3 (.sep) (.stay) 502
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 491)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep491]
  rfl
⟩

private theorem rep502 : TypedSKSharedLoop.certificate.representative 502 = ⟨16, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row502_3 : CertifiedMove := ⟨⟨502, 3, 3, .stay, 513⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 502 3 (.sep) (.stay) 513
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 502)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep502]
  rfl
⟩

private theorem rep513 : TypedSKSharedLoop.certificate.representative 513 = ⟨3563, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row513_3 : CertifiedMove := ⟨⟨513, 3, 3, .right, 526⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 513 3 (.sep) (.right) 526
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 513)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep513]
  rfl
⟩

private theorem rep526 : TypedSKSharedLoop.certificate.representative 526 = ⟨3562, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row526_3 : CertifiedMove := ⟨⟨526, 3, 3, .right, 539⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 526 3 (.sep) (.right) 539
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 526)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep526]
  rfl
⟩

private theorem rep539 : TypedSKSharedLoop.certificate.representative 539 = ⟨3561, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row539_1 : CertifiedMove := ⟨⟨539, 1, 1, .stay, 561⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 539 1 (.bit false) (.stay) 561
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 539)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep539]
  rfl
⟩

private theorem rep561 : TypedSKSharedLoop.certificate.representative 561 = ⟨3569, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row561_1 : CertifiedMove := ⟨⟨561, 1, 2, .right, 580⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 561 1 (.bit true) (.right) 580
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 561)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep561]
  rfl
⟩

private theorem rep580 : TypedSKSharedLoop.certificate.representative 580 = ⟨3568, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row580_2 : CertifiedMove := ⟨⟨580, 2, 1, .right, 561⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 580 2 (.bit false) (.right) 561
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 580)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep580]
  rfl
⟩

def row580_1 : CertifiedMove := ⟨⟨580, 1, 1, .right, 580⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 580 1 (.bit false) (.right) 580
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 580)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep580]
  rfl
⟩

def row561_2 : CertifiedMove := ⟨⟨561, 2, 2, .right, 561⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 561 2 (.bit true) (.right) 561
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 561)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep561]
  rfl
⟩

def row580_3 : CertifiedMove := ⟨⟨580, 3, 1, .right, 581⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 580 3 (.bit false) (.right) 581
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 580)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep580]
  rfl
⟩

private theorem rep581 : TypedSKSharedLoop.certificate.representative 581 = ⟨3570, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row581_1 : CertifiedMove := ⟨⟨581, 1, 3, .right, 580⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 581 1 (.sep) (.right) 580
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 581)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep581]
  rfl
⟩

def row581_3 : CertifiedMove := ⟨⟨581, 3, 3, .right, 581⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 581 3 (.sep) (.right) 581
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 581)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep581]
  rfl
⟩

def row581_0 : CertifiedMove := ⟨⟨581, 0, 3, .stay, 579⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 581 0 (.sep) (.stay) 579
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 581)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep581]
  rfl
⟩

private theorem rep579 : TypedSKSharedLoop.certificate.representative 579 = ⟨3571, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row579_3 : CertifiedMove := ⟨⟨579, 3, 3, .stay, 593⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 579 3 (.sep) (.stay) 593
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 579)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep579]
  rfl
⟩

private theorem rep593 : TypedSKSharedLoop.certificate.representative 593 = ⟨3572, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row593_3 : CertifiedMove := ⟨⟨593, 3, 3, .left, 593⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 593 3 (.sep) (.left) 593
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 593)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep593]
  rfl
⟩

def row593_1 : CertifiedMove := ⟨⟨593, 1, 1, .left, 593⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 593 1 (.bit false) (.left) 593
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 593)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep593]
  rfl
⟩

def row593_2 : CertifiedMove := ⟨⟨593, 2, 2, .left, 593⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 593 2 (.bit true) (.left) 593
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 593)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep593]
  rfl
⟩

def row593_0 : CertifiedMove := ⟨⟨593, 0, 0, .right, 605⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 593 0 (.blank) (.right) 605
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 593)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep593]
  rfl
⟩

private theorem rep605 : TypedSKSharedLoop.certificate.representative 605 = ⟨3573, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row605_3 : CertifiedMove := ⟨⟨605, 3, 3, .stay, 612⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 605 3 (.sep) (.stay) 612
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 605)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep605]
  rfl
⟩

private theorem rep612 : TypedSKSharedLoop.certificate.representative 612 = ⟨41, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row612_3 : CertifiedMove := ⟨⟨612, 3, 3, .stay, 621⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 612 3 (.sep) (.stay) 621
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 612)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep612]
  rfl
⟩

private theorem rep621 : TypedSKSharedLoop.certificate.representative 621 = ⟨554, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row621_3 : CertifiedMove := ⟨⟨621, 3, 3, .right, 628⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 621 3 (.sep) (.right) 628
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 621)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep621]
  rfl
⟩

private theorem rep628 : TypedSKSharedLoop.certificate.representative 628 = ⟨553, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row628_3 : CertifiedMove := ⟨⟨628, 3, 3, .right, 635⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 628 3 (.sep) (.right) 635
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 628)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep628]
  rfl
⟩

private theorem rep635 : TypedSKSharedLoop.certificate.representative 635 = ⟨552, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row635_2 : CertifiedMove := ⟨⟨635, 2, 2, .right, 635⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 635 2 (.bit true) (.right) 635
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 635)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep635]
  rfl
⟩

def row635_1 : CertifiedMove := ⟨⟨635, 1, 1, .right, 635⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 635 1 (.bit false) (.right) 635
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 635)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep635]
  rfl
⟩

def row635_3 : CertifiedMove := ⟨⟨635, 3, 3, .right, 644⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 635 3 (.sep) (.right) 644
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 635)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep635]
  rfl
⟩

private theorem rep644 : TypedSKSharedLoop.certificate.representative 644 = ⟨551, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row644_1 : CertifiedMove := ⟨⟨644, 1, 1, .stay, 651⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 644 1 (.bit false) (.stay) 651
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 644)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep644]
  rfl
⟩

private theorem rep651 : TypedSKSharedLoop.certificate.representative 651 = ⟨2177, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row651_1 : CertifiedMove := ⟨⟨651, 1, 1, .stay, 662⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 651 1 (.bit false) (.stay) 662
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 651)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep651]
  rfl
⟩

private theorem rep662 : TypedSKSharedLoop.certificate.representative 662 = ⟨11223, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row662_1 : CertifiedMove := ⟨⟨662, 1, 1, .right, 670⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 662 1 (.bit false) (.right) 670
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 662)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep662]
  rfl
⟩

private theorem rep670 : TypedSKSharedLoop.certificate.representative 670 = ⟨11224, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row670_1 : CertifiedMove := ⟨⟨670, 1, 1, .left, 679⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 670 1 (.bit false) (.left) 679
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 670)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep670]
  rfl
⟩

private theorem rep679 : TypedSKSharedLoop.certificate.representative 679 = ⟨11229, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row679_1 : CertifiedMove := ⟨⟨679, 1, 1, .right, 662⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 679 1 (.bit false) (.right) 662
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 679)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep679]
  rfl
⟩

def row670_3 : CertifiedMove := ⟨⟨670, 3, 3, .left, 681⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 670 3 (.sep) (.left) 681
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 670)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep670]
  rfl
⟩

private theorem rep681 : TypedSKSharedLoop.certificate.representative 681 = ⟨11231, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row681_1 : CertifiedMove := ⟨⟨681, 1, 3, .right, 662⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 681 1 (.sep) (.right) 662
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 681)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep681]
  rfl
⟩

def row662_3 : CertifiedMove := ⟨⟨662, 3, 3, .right, 670⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 662 3 (.sep) (.right) 670
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 662)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep662]
  rfl
⟩

def row681_3 : CertifiedMove := ⟨⟨681, 3, 3, .right, 662⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 681 3 (.sep) (.right) 662
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 681)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep681]
  rfl
⟩

def row670_0 : CertifiedMove := ⟨⟨670, 0, 0, .left, 678⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 670 0 (.blank) (.left) 678
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 670)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep670]
  rfl
⟩

private theorem rep678 : TypedSKSharedLoop.certificate.representative 678 = ⟨11226, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row678_3 : CertifiedMove := ⟨⟨678, 3, 0, .stay, 696⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 678 3 (.blank) (.stay) 696
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 678)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep678]
  rfl
⟩

private theorem rep696 : TypedSKSharedLoop.certificate.representative 696 = ⟨11227, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row696_0 : CertifiedMove := ⟨⟨696, 0, 0, .stay, 706⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 696 0 (.blank) (.stay) 706
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 696)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep696]
  rfl
⟩

private theorem rep706 : TypedSKSharedLoop.certificate.representative 706 = ⟨11232, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row706_0 : CertifiedMove := ⟨⟨706, 0, 0, .left, 730⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 706 0 (.blank) (.left) 730
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 706)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep706]
  rfl
⟩

private theorem rep730 : TypedSKSharedLoop.certificate.representative 730 = ⟨11233, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row730_3 : CertifiedMove := ⟨⟨730, 3, 3, .stay, 742⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 730 3 (.sep) (.stay) 742
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 730)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep730]
  rfl
⟩

private theorem rep742 : TypedSKSharedLoop.certificate.representative 742 = ⟨11234, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row742_3 : CertifiedMove := ⟨⟨742, 3, 3, .left, 742⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 742 3 (.sep) (.left) 742
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 742)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep742]
  rfl
⟩

def row742_1 : CertifiedMove := ⟨⟨742, 1, 1, .left, 742⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 742 1 (.bit false) (.left) 742
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 742)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep742]
  rfl
⟩

def row742_2 : CertifiedMove := ⟨⟨742, 2, 2, .left, 742⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 742 2 (.bit true) (.left) 742
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 742)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep742]
  rfl
⟩

def row742_0 : CertifiedMove := ⟨⟨742, 0, 0, .right, 760⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 742 0 (.blank) (.right) 760
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 742)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep742]
  rfl
⟩

private theorem rep760 : TypedSKSharedLoop.certificate.representative 760 = ⟨11235, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row760_3 : CertifiedMove := ⟨⟨760, 3, 3, .stay, 771⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 760 3 (.sep) (.stay) 771
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 760)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep760]
  rfl
⟩

private theorem rep771 : TypedSKSharedLoop.certificate.representative 771 = ⟨42, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row771_3 : CertifiedMove := ⟨⟨771, 3, 3, .stay, 784⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 771 3 (.sep) (.stay) 784
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 771)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep771]
  rfl
⟩

private theorem rep784 : TypedSKSharedLoop.certificate.representative 784 = ⟨560, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row784_3 : CertifiedMove := ⟨⟨784, 3, 3, .right, 795⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 784 3 (.sep) (.right) 795
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 784)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep784]
  rfl
⟩

private theorem rep795 : TypedSKSharedLoop.certificate.representative 795 = ⟨559, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row795_3 : CertifiedMove := ⟨⟨795, 3, 3, .right, 808⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 795 3 (.sep) (.right) 808
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 795)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep795]
  rfl
⟩

private theorem rep808 : TypedSKSharedLoop.certificate.representative 808 = ⟨558, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row808_2 : CertifiedMove := ⟨⟨808, 2, 2, .right, 808⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 808 2 (.bit true) (.right) 808
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 808)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep808]
  rfl
⟩

def row808_1 : CertifiedMove := ⟨⟨808, 1, 1, .right, 808⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 808 1 (.bit false) (.right) 808
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 808)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep808]
  rfl
⟩

def row808_3 : CertifiedMove := ⟨⟨808, 3, 3, .right, 821⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 808 3 (.sep) (.right) 821
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 808)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep808]
  rfl
⟩

private theorem rep821 : TypedSKSharedLoop.certificate.representative 821 = ⟨557, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row821_1 : CertifiedMove := ⟨⟨821, 1, 1, .stay, 834⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 821 1 (.bit false) (.stay) 834
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 821)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep821]
  rfl
⟩

private theorem rep834 : TypedSKSharedLoop.certificate.representative 834 = ⟨2178, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row834_1 : CertifiedMove := ⟨⟨834, 1, 1, .stay, 852⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 834 1 (.bit false) (.stay) 852
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 834)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep834]
  rfl
⟩

private theorem rep852 : TypedSKSharedLoop.certificate.representative 852 = ⟨11249, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row852_1 : CertifiedMove := ⟨⟨852, 1, 1, .right, 864⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 852 1 (.bit false) (.right) 864
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 852)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep852]
  rfl
⟩

private theorem rep864 : TypedSKSharedLoop.certificate.representative 864 = ⟨11250, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row864_1 : CertifiedMove := ⟨⟨864, 1, 1, .left, 877⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 864 1 (.bit false) (.left) 877
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 864)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep864]
  rfl
⟩

private theorem rep877 : TypedSKSharedLoop.certificate.representative 877 = ⟨11255, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row877_1 : CertifiedMove := ⟨⟨877, 1, 1, .right, 852⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 877 1 (.bit false) (.right) 852
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 877)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep877]
  rfl
⟩

def row864_3 : CertifiedMove := ⟨⟨864, 3, 3, .left, 879⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 864 3 (.sep) (.left) 879
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 864)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep864]
  rfl
⟩

private theorem rep879 : TypedSKSharedLoop.certificate.representative 879 = ⟨11257, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row879_1 : CertifiedMove := ⟨⟨879, 1, 3, .right, 852⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 879 1 (.sep) (.right) 852
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 879)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep879]
  rfl
⟩

def row852_3 : CertifiedMove := ⟨⟨852, 3, 3, .right, 864⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 852 3 (.sep) (.right) 864
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 852)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep852]
  rfl
⟩

def row879_3 : CertifiedMove := ⟨⟨879, 3, 3, .right, 852⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 879 3 (.sep) (.right) 852
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 879)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep879]
  rfl
⟩

def row864_0 : CertifiedMove := ⟨⟨864, 0, 0, .left, 876⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 864 0 (.blank) (.left) 876
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 864)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep864]
  rfl
⟩

private theorem rep876 : TypedSKSharedLoop.certificate.representative 876 = ⟨11252, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row876_3 : CertifiedMove := ⟨⟨876, 3, 0, .stay, 899⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 876 3 (.blank) (.stay) 899
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 876)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep876]
  rfl
⟩

private theorem rep899 : TypedSKSharedLoop.certificate.representative 899 = ⟨11253, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row899_0 : CertifiedMove := ⟨⟨899, 0, 0, .stay, 913⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 899 0 (.blank) (.stay) 913
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 899)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep899]
  rfl
⟩

private theorem rep913 : TypedSKSharedLoop.certificate.representative 913 = ⟨11258, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row913_0 : CertifiedMove := ⟨⟨913, 0, 0, .left, 939⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 913 0 (.blank) (.left) 939
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 913)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep913]
  rfl
⟩

private theorem rep939 : TypedSKSharedLoop.certificate.representative 939 = ⟨11259, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row939_3 : CertifiedMove := ⟨⟨939, 3, 3, .stay, 953⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 939 3 (.sep) (.stay) 953
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 939)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep939]
  rfl
⟩

private theorem rep953 : TypedSKSharedLoop.certificate.representative 953 = ⟨11260, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row953_3 : CertifiedMove := ⟨⟨953, 3, 3, .left, 953⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 953 3 (.sep) (.left) 953
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 953)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep953]
  rfl
⟩

def row953_1 : CertifiedMove := ⟨⟨953, 1, 1, .left, 953⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 953 1 (.bit false) (.left) 953
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 953)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep953]
  rfl
⟩

def row953_2 : CertifiedMove := ⟨⟨953, 2, 2, .left, 953⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 953 2 (.bit true) (.left) 953
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 953)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep953]
  rfl
⟩

def row953_0 : CertifiedMove := ⟨⟨953, 0, 0, .right, 967⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 953 0 (.blank) (.right) 967
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 953)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep953]
  rfl
⟩

private theorem rep967 : TypedSKSharedLoop.certificate.representative 967 = ⟨11261, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row967_3 : CertifiedMove := ⟨⟨967, 3, 3, .stay, 987⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 967 3 (.sep) (.stay) 987
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 967)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep967]
  rfl
⟩

private theorem rep987 : TypedSKSharedLoop.certificate.representative 987 = ⟨44, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row987_3 : CertifiedMove := ⟨⟨987, 3, 3, .stay, 1001⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 987 3 (.sep) (.stay) 1001
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 987)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep987]
  rfl
⟩

private theorem rep1001 : TypedSKSharedLoop.certificate.representative 1001 = ⟨572, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1001_3 : CertifiedMove := ⟨⟨1001, 3, 3, .right, 1015⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1001 3 (.sep) (.right) 1015
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1001)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1001]
  rfl
⟩

private theorem rep1015 : TypedSKSharedLoop.certificate.representative 1015 = ⟨571, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1015_3 : CertifiedMove := ⟨⟨1015, 3, 3, .right, 1029⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1015 3 (.sep) (.right) 1029
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1015)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1015]
  rfl
⟩

private theorem rep1029 : TypedSKSharedLoop.certificate.representative 1029 = ⟨570, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1029_2 : CertifiedMove := ⟨⟨1029, 2, 2, .right, 1029⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1029 2 (.bit true) (.right) 1029
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1029)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1029]
  rfl
⟩

def row1029_1 : CertifiedMove := ⟨⟨1029, 1, 1, .right, 1029⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1029 1 (.bit false) (.right) 1029
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1029)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1029]
  rfl
⟩

def row1029_3 : CertifiedMove := ⟨⟨1029, 3, 3, .right, 1043⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1029 3 (.sep) (.right) 1043
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1029)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1029]
  rfl
⟩

private theorem rep1043 : TypedSKSharedLoop.certificate.representative 1043 = ⟨569, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1043_1 : CertifiedMove := ⟨⟨1043, 1, 1, .stay, 1055⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1043 1 (.bit false) (.stay) 1055
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1043)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1043]
  rfl
⟩

private theorem rep1055 : TypedSKSharedLoop.certificate.representative 1055 = ⟨2180, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1055_1 : CertifiedMove := ⟨⟨1055, 1, 1, .stay, 1068⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1055 1 (.bit false) (.stay) 1068
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1055)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1055]
  rfl
⟩

private theorem rep1068 : TypedSKSharedLoop.certificate.representative 1068 = ⟨11275, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1068_1 : CertifiedMove := ⟨⟨1068, 1, 1, .right, 1084⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1068 1 (.bit false) (.right) 1084
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1068)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1068]
  rfl
⟩

private theorem rep1084 : TypedSKSharedLoop.certificate.representative 1084 = ⟨11276, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1084_1 : CertifiedMove := ⟨⟨1084, 1, 1, .left, 1102⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1084 1 (.bit false) (.left) 1102
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1084)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1084]
  rfl
⟩

private theorem rep1102 : TypedSKSharedLoop.certificate.representative 1102 = ⟨11281, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1102_1 : CertifiedMove := ⟨⟨1102, 1, 1, .right, 1068⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1102 1 (.bit false) (.right) 1068
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1102)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1102]
  rfl
⟩

def row1084_3 : CertifiedMove := ⟨⟨1084, 3, 3, .left, 1104⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1084 3 (.sep) (.left) 1104
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1084)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1084]
  rfl
⟩

private theorem rep1104 : TypedSKSharedLoop.certificate.representative 1104 = ⟨11283, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1104_1 : CertifiedMove := ⟨⟨1104, 1, 3, .right, 1068⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1104 1 (.sep) (.right) 1068
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1104)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1104]
  rfl
⟩

def row1068_3 : CertifiedMove := ⟨⟨1068, 3, 3, .right, 1084⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1068 3 (.sep) (.right) 1084
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1068)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1068]
  rfl
⟩

def row1104_3 : CertifiedMove := ⟨⟨1104, 3, 3, .right, 1068⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1104 3 (.sep) (.right) 1068
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1104)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1104]
  rfl
⟩

def row1084_0 : CertifiedMove := ⟨⟨1084, 0, 0, .left, 1101⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1084 0 (.blank) (.left) 1101
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1084)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1084]
  rfl
⟩

private theorem rep1101 : TypedSKSharedLoop.certificate.representative 1101 = ⟨11278, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1101_3 : CertifiedMove := ⟨⟨1101, 3, 0, .stay, 1151⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1101 3 (.blank) (.stay) 1151
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1101)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1101]
  rfl
⟩

private theorem rep1151 : TypedSKSharedLoop.certificate.representative 1151 = ⟨11279, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1151_0 : CertifiedMove := ⟨⟨1151, 0, 0, .stay, 1174⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1151 0 (.blank) (.stay) 1174
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1151)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1151]
  rfl
⟩

private theorem rep1174 : TypedSKSharedLoop.certificate.representative 1174 = ⟨11284, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1174_0 : CertifiedMove := ⟨⟨1174, 0, 0, .left, 1189⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1174 0 (.blank) (.left) 1189
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1174)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1174]
  rfl
⟩

private theorem rep1189 : TypedSKSharedLoop.certificate.representative 1189 = ⟨11285, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1189_3 : CertifiedMove := ⟨⟨1189, 3, 3, .stay, 1204⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1189 3 (.sep) (.stay) 1204
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1189)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1189]
  rfl
⟩

private theorem rep1204 : TypedSKSharedLoop.certificate.representative 1204 = ⟨11286, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1204_3 : CertifiedMove := ⟨⟨1204, 3, 3, .left, 1204⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1204 3 (.sep) (.left) 1204
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1204)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1204]
  rfl
⟩

def row1204_1 : CertifiedMove := ⟨⟨1204, 1, 1, .left, 1204⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1204 1 (.bit false) (.left) 1204
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1204)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1204]
  rfl
⟩

def row1204_2 : CertifiedMove := ⟨⟨1204, 2, 2, .left, 1204⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1204 2 (.bit true) (.left) 1204
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1204)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1204]
  rfl
⟩

end Roadmap45.NormalFullContinuation
