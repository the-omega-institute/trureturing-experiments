import ContinuationKernel

set_option autoImplicit false
set_option maxRecDepth 8192

namespace Roadmap45.NormalFullContinuation

open D5.S0.Computability.WordNetwork
open D5.S0.Rewriting
open D5.S0.Computability.BinaryMachine.ControlQuotient
open private compile_cell_move from NormalTail

private theorem rep191 : TypedSKSharedLoop.certificate.representative 191 = ⟨10769, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row191_3 : CertifiedMove := ⟨⟨191, 3, 3, .left, 206⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 191 3 (.sep) (.left) 206
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 191)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep191]
  rfl
⟩

private theorem rep206 : TypedSKSharedLoop.certificate.representative 206 = ⟨10776, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row206_2 : CertifiedMove := ⟨⟨206, 2, 3, .right, 178⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 206 2 (.sep) (.right) 178
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 206)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep206]
  rfl
⟩

private theorem rep178 : TypedSKSharedLoop.certificate.representative 178 = ⟨10768, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row178_3 : CertifiedMove := ⟨⟨178, 3, 3, .right, 191⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 178 3 (.sep) (.right) 191
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 178)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep178]
  rfl
⟩

private theorem rep205 : TypedSKSharedLoop.certificate.representative 205 = ⟨10775, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row205_3 : CertifiedMove := ⟨⟨205, 3, 2, .right, 178⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 205 3 (.bit true) (.right) 178
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 205)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep205]
  rfl
⟩

def row206_1 : CertifiedMove := ⟨⟨206, 1, 3, .right, 178⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 206 1 (.sep) (.right) 178
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 206)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep206]
  rfl
⟩

def row206_3 : CertifiedMove := ⟨⟨206, 3, 3, .right, 178⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 206 3 (.sep) (.right) 178
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 206)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep206]
  rfl
⟩

def row191_0 : CertifiedMove := ⟨⟨191, 0, 0, .left, 203⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 191 0 (.blank) (.left) 203
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 191)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep191]
  rfl
⟩

private theorem rep203 : TypedSKSharedLoop.certificate.representative 203 = ⟨10771, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row203_3 : CertifiedMove := ⟨⟨203, 3, 0, .stay, 239⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 203 3 (.blank) (.stay) 239
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 203)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep203]
  rfl
⟩

private theorem rep239 : TypedSKSharedLoop.certificate.representative 239 = ⟨10772, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row239_0 : CertifiedMove := ⟨⟨239, 0, 0, .stay, 251⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 239 0 (.blank) (.stay) 251
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 239)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep239]
  rfl
⟩

private theorem rep251 : TypedSKSharedLoop.certificate.representative 251 = ⟨10777, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row251_0 : CertifiedMove := ⟨⟨251, 0, 0, .left, 269⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 251 0 (.blank) (.left) 269
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 251)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep251]
  rfl
⟩

private theorem rep269 : TypedSKSharedLoop.certificate.representative 269 = ⟨10778, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row269_3 : CertifiedMove := ⟨⟨269, 3, 3, .stay, 281⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 269 3 (.sep) (.stay) 281
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 269)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep269]
  rfl
⟩

private theorem rep281 : TypedSKSharedLoop.certificate.representative 281 = ⟨10779, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row281_3 : CertifiedMove := ⟨⟨281, 3, 3, .left, 281⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 281 3 (.sep) (.left) 281
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 281)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep281]
  rfl
⟩

def row281_1 : CertifiedMove := ⟨⟨281, 1, 1, .left, 281⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 281 1 (.bit false) (.left) 281
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 281)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep281]
  rfl
⟩

def row281_2 : CertifiedMove := ⟨⟨281, 2, 2, .left, 281⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 281 2 (.bit true) (.left) 281
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 281)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep281]
  rfl
⟩

def row281_0 : CertifiedMove := ⟨⟨281, 0, 0, .right, 293⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 281 0 (.blank) (.right) 293
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 281)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep281]
  rfl
⟩

private theorem rep293 : TypedSKSharedLoop.certificate.representative 293 = ⟨10780, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row293_3 : CertifiedMove := ⟨⟨293, 3, 3, .stay, 303⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 293 3 (.sep) (.stay) 303
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 293)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep293]
  rfl
⟩

private theorem rep303 : TypedSKSharedLoop.certificate.representative 303 = ⟨7, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row303_3 : CertifiedMove := ⟨⟨303, 3, 3, .stay, 313⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 303 3 (.sep) (.stay) 313
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 303)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep303]
  rfl
⟩

private theorem rep313 : TypedSKSharedLoop.certificate.representative 313 = ⟨2659, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row313_3 : CertifiedMove := ⟨⟨313, 3, 3, .right, 323⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 313 3 (.sep) (.right) 323
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 313)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep313]
  rfl
⟩

private theorem rep323 : TypedSKSharedLoop.certificate.representative 323 = ⟨2658, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row323_1 : CertifiedMove := ⟨⟨323, 1, 1, .right, 323⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 323 1 (.bit false) (.right) 323
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 323)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep323]
  rfl
⟩

def row323_2 : CertifiedMove := ⟨⟨323, 2, 2, .right, 323⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 323 2 (.bit true) (.right) 323
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 323)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep323]
  rfl
⟩

def row323_3 : CertifiedMove := ⟨⟨323, 3, 3, .right, 333⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 323 3 (.sep) (.right) 333
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 323)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep323]
  rfl
⟩

private theorem rep333 : TypedSKSharedLoop.certificate.representative 333 = ⟨2657, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row333_2 : CertifiedMove := ⟨⟨333, 2, 2, .stay, 343⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 333 2 (.bit true) (.stay) 343
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 333)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep333]
  rfl
⟩

private theorem rep343 : TypedSKSharedLoop.certificate.representative 343 = ⟨2664, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row343_2 : CertifiedMove := ⟨⟨343, 2, 1, .right, 354⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 343 2 (.bit false) (.right) 354
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 343)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep343]
  rfl
⟩

private theorem rep354 : TypedSKSharedLoop.certificate.representative 354 = ⟨2665, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row354_2 : CertifiedMove := ⟨⟨354, 2, 2, .right, 354⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 354 2 (.bit true) (.right) 354
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 354)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep354]
  rfl
⟩

def row354_1 : CertifiedMove := ⟨⟨354, 1, 2, .right, 343⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 354 1 (.bit true) (.right) 343
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 354)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep354]
  rfl
⟩

def row343_3 : CertifiedMove := ⟨⟨343, 3, 1, .right, 355⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 343 3 (.bit false) (.right) 355
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 343)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep343]
  rfl
⟩

private theorem rep355 : TypedSKSharedLoop.certificate.representative 355 = ⟨2666, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row355_3 : CertifiedMove := ⟨⟨355, 3, 3, .right, 355⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 355 3 (.sep) (.right) 355
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 355)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep355]
  rfl
⟩

def row355_0 : CertifiedMove := ⟨⟨355, 0, 3, .stay, 353⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 355 0 (.sep) (.stay) 353
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 355)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep355]
  rfl
⟩

private theorem rep353 : TypedSKSharedLoop.certificate.representative 353 = ⟨2667, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row353_3 : CertifiedMove := ⟨⟨353, 3, 3, .stay, 375⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 353 3 (.sep) (.stay) 375
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 353)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep353]
  rfl
⟩

private theorem rep375 : TypedSKSharedLoop.certificate.representative 375 = ⟨2668, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row375_3 : CertifiedMove := ⟨⟨375, 3, 3, .left, 375⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 375 3 (.sep) (.left) 375
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 375)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep375]
  rfl
⟩

def row375_1 : CertifiedMove := ⟨⟨375, 1, 1, .left, 375⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 375 1 (.bit false) (.left) 375
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 375)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep375]
  rfl
⟩

def row375_2 : CertifiedMove := ⟨⟨375, 2, 2, .left, 375⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 375 2 (.bit true) (.left) 375
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 375)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep375]
  rfl
⟩

def row375_0 : CertifiedMove := ⟨⟨375, 0, 0, .right, 384⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 375 0 (.blank) (.right) 384
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 375)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep375]
  rfl
⟩

private theorem rep384 : TypedSKSharedLoop.certificate.representative 384 = ⟨2669, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row384_3 : CertifiedMove := ⟨⟨384, 3, 3, .stay, 393⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 384 3 (.sep) (.stay) 393
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 384)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep384]
  rfl
⟩

private theorem rep393 : TypedSKSharedLoop.certificate.representative 393 = ⟨8, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row393_3 : CertifiedMove := ⟨⟨393, 3, 3, .stay, 402⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 393 3 (.sep) (.stay) 402
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 393)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep393]
  rfl
⟩

private theorem rep402 : TypedSKSharedLoop.certificate.representative 402 = ⟨354, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row402_3 : CertifiedMove := ⟨⟨402, 3, 3, .right, 411⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 402 3 (.sep) (.right) 411
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 402)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep402]
  rfl
⟩

private theorem rep411 : TypedSKSharedLoop.certificate.representative 411 = ⟨353, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row411_1 : CertifiedMove := ⟨⟨411, 1, 1, .stay, 420⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 411 1 (.bit false) (.stay) 420
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 411)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep411]
  rfl
⟩

private theorem rep420 : TypedSKSharedLoop.certificate.representative 420 = ⟨2144, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row420_1 : CertifiedMove := ⟨⟨420, 1, 1, .stay, 429⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 420 1 (.bit false) (.stay) 429
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 420)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep420]
  rfl
⟩

private theorem rep429 : TypedSKSharedLoop.certificate.representative 429 = ⟨10911, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row429_1 : CertifiedMove := ⟨⟨429, 1, 1, .right, 440⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 429 1 (.bit false) (.right) 440
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 429)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep429]
  rfl
⟩

private theorem rep440 : TypedSKSharedLoop.certificate.representative 440 = ⟨10912, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row440_1 : CertifiedMove := ⟨⟨440, 1, 1, .left, 462⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 440 1 (.bit false) (.left) 462
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 440)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep440]
  rfl
⟩

private theorem rep462 : TypedSKSharedLoop.certificate.representative 462 = ⟨10917, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row462_1 : CertifiedMove := ⟨⟨462, 1, 1, .right, 429⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 462 1 (.bit false) (.right) 429
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 462)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep462]
  rfl
⟩

def row440_2 : CertifiedMove := ⟨⟨440, 2, 2, .left, 463⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 440 2 (.bit true) (.left) 463
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 440)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep440]
  rfl
⟩

private theorem rep463 : TypedSKSharedLoop.certificate.representative 463 = ⟨10918, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row463_1 : CertifiedMove := ⟨⟨463, 1, 2, .right, 429⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 463 1 (.bit true) (.right) 429
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 463)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep463]
  rfl
⟩

def row429_2 : CertifiedMove := ⟨⟨429, 2, 2, .right, 440⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 429 2 (.bit true) (.right) 440
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 429)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep429]
  rfl
⟩

def row462_2 : CertifiedMove := ⟨⟨462, 2, 1, .right, 429⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 462 2 (.bit false) (.right) 429
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 462)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep462]
  rfl
⟩

def row463_2 : CertifiedMove := ⟨⟨463, 2, 2, .right, 429⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 463 2 (.bit true) (.right) 429
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 463)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep463]
  rfl
⟩

def row440_3 : CertifiedMove := ⟨⟨440, 3, 3, .left, 464⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 440 3 (.sep) (.left) 464
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 440)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep440]
  rfl
⟩

private theorem rep464 : TypedSKSharedLoop.certificate.representative 464 = ⟨10919, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row464_2 : CertifiedMove := ⟨⟨464, 2, 3, .right, 429⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 464 2 (.sep) (.right) 429
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 464)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep464]
  rfl
⟩

def row429_3 : CertifiedMove := ⟨⟨429, 3, 3, .right, 440⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 429 3 (.sep) (.right) 440
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 429)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep429]
  rfl
⟩

def row462_3 : CertifiedMove := ⟨⟨462, 3, 1, .right, 429⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 462 3 (.bit false) (.right) 429
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 462)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep462]
  rfl
⟩

def row464_1 : CertifiedMove := ⟨⟨464, 1, 3, .right, 429⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 464 1 (.sep) (.right) 429
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 464)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep464]
  rfl
⟩

def row464_3 : CertifiedMove := ⟨⟨464, 3, 3, .right, 429⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 464 3 (.sep) (.right) 429
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 464)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep464]
  rfl
⟩

def row440_0 : CertifiedMove := ⟨⟨440, 0, 0, .left, 461⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 440 0 (.blank) (.left) 461
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 440)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep440]
  rfl
⟩

private theorem rep461 : TypedSKSharedLoop.certificate.representative 461 = ⟨10914, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row461_3 : CertifiedMove := ⟨⟨461, 3, 0, .stay, 484⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 461 3 (.blank) (.stay) 484
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 461)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep461]
  rfl
⟩

private theorem rep484 : TypedSKSharedLoop.certificate.representative 484 = ⟨10915, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row484_0 : CertifiedMove := ⟨⟨484, 0, 0, .stay, 495⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 484 0 (.blank) (.stay) 495
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 484)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep484]
  rfl
⟩

private theorem rep495 : TypedSKSharedLoop.certificate.representative 495 = ⟨10920, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row495_0 : CertifiedMove := ⟨⟨495, 0, 0, .left, 506⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 495 0 (.blank) (.left) 506
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 495)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep495]
  rfl
⟩

private theorem rep506 : TypedSKSharedLoop.certificate.representative 506 = ⟨10921, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row506_3 : CertifiedMove := ⟨⟨506, 3, 3, .stay, 519⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 506 3 (.sep) (.stay) 519
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 506)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep506]
  rfl
⟩

private theorem rep519 : TypedSKSharedLoop.certificate.representative 519 = ⟨10922, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row519_3 : CertifiedMove := ⟨⟨519, 3, 3, .left, 519⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 519 3 (.sep) (.left) 519
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 519)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep519]
  rfl
⟩

def row519_1 : CertifiedMove := ⟨⟨519, 1, 1, .left, 519⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 519 1 (.bit false) (.left) 519
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 519)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep519]
  rfl
⟩

def row519_2 : CertifiedMove := ⟨⟨519, 2, 2, .left, 519⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 519 2 (.bit true) (.left) 519
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 519)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep519]
  rfl
⟩

def row519_0 : CertifiedMove := ⟨⟨519, 0, 0, .right, 532⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 519 0 (.blank) (.right) 532
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 519)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep519]
  rfl
⟩

private theorem rep532 : TypedSKSharedLoop.certificate.representative 532 = ⟨10923, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row532_3 : CertifiedMove := ⟨⟨532, 3, 3, .stay, 554⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 532 3 (.sep) (.stay) 554
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 532)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep532]
  rfl
⟩

private theorem rep554 : TypedSKSharedLoop.certificate.representative 554 = ⟨18, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row554_3 : CertifiedMove := ⟨⟨554, 3, 3, .stay, 567⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 554 3 (.sep) (.stay) 567
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 554)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep554]
  rfl
⟩

private theorem rep567 : TypedSKSharedLoop.certificate.representative 567 = ⟨2848, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row567_3 : CertifiedMove := ⟨⟨567, 3, 3, .right, 586⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 567 3 (.sep) (.right) 586
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 567)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep567]
  rfl
⟩

private theorem rep586 : TypedSKSharedLoop.certificate.representative 586 = ⟨2847, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row586_1 : CertifiedMove := ⟨⟨586, 1, 1, .right, 586⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 586 1 (.bit false) (.right) 586
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 586)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep586]
  rfl
⟩

def row586_2 : CertifiedMove := ⟨⟨586, 2, 2, .right, 586⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 586 2 (.bit true) (.right) 586
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 586)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep586]
  rfl
⟩

def row586_3 : CertifiedMove := ⟨⟨586, 3, 3, .right, 598⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 586 3 (.sep) (.right) 598
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 586)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep586]
  rfl
⟩

private theorem rep598 : TypedSKSharedLoop.certificate.representative 598 = ⟨2846, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row598_1 : CertifiedMove := ⟨⟨598, 1, 1, .stay, 357⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 598 1 (.bit false) (.stay) 357
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 598)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep598]
  rfl
⟩

private theorem rep357 : TypedSKSharedLoop.certificate.representative 357 = ⟨2866, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row357_1 : CertifiedMove := ⟨⟨357, 1, 1, .right, 357⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 357 1 (.bit false) (.right) 357
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 357)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep357]
  rfl
⟩

def row357_2 : CertifiedMove := ⟨⟨357, 2, 1, .right, 344⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 357 2 (.bit false) (.right) 344
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 357)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep357]
  rfl
⟩

private theorem rep344 : TypedSKSharedLoop.certificate.representative 344 = ⟨2867, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row344_2 : CertifiedMove := ⟨⟨344, 2, 2, .right, 344⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 344 2 (.bit true) (.right) 344
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 344)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep344]
  rfl
⟩

def row344_1 : CertifiedMove := ⟨⟨344, 1, 2, .right, 357⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 344 1 (.bit true) (.right) 357
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 344)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep344]
  rfl
⟩

def row357_3 : CertifiedMove := ⟨⟨357, 3, 1, .right, 358⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 357 3 (.bit false) (.right) 358
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 357)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep357]
  rfl
⟩

private theorem rep358 : TypedSKSharedLoop.certificate.representative 358 = ⟨2868, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row358_3 : CertifiedMove := ⟨⟨358, 3, 3, .right, 358⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 358 3 (.sep) (.right) 358
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 358)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep358]
  rfl
⟩

def row358_0 : CertifiedMove := ⟨⟨358, 0, 3, .stay, 356⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 358 0 (.sep) (.stay) 356
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 358)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep358]
  rfl
⟩

private theorem rep356 : TypedSKSharedLoop.certificate.representative 356 = ⟨2869, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row356_3 : CertifiedMove := ⟨⟨356, 3, 3, .stay, 376⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 356 3 (.sep) (.stay) 376
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 356)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep356]
  rfl
⟩

private theorem rep376 : TypedSKSharedLoop.certificate.representative 376 = ⟨2870, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row376_3 : CertifiedMove := ⟨⟨376, 3, 3, .left, 376⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 376 3 (.sep) (.left) 376
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 376)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep376]
  rfl
⟩

def row376_1 : CertifiedMove := ⟨⟨376, 1, 1, .left, 376⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 376 1 (.bit false) (.left) 376
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 376)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep376]
  rfl
⟩

def row376_2 : CertifiedMove := ⟨⟨376, 2, 2, .left, 376⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 376 2 (.bit true) (.left) 376
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 376)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep376]
  rfl
⟩

def row376_0 : CertifiedMove := ⟨⟨376, 0, 0, .right, 385⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 376 0 (.blank) (.right) 385
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 376)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep376]
  rfl
⟩

private theorem rep385 : TypedSKSharedLoop.certificate.representative 385 = ⟨2871, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row385_3 : CertifiedMove := ⟨⟨385, 3, 3, .stay, 394⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 385 3 (.sep) (.stay) 394
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 385)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep385]
  rfl
⟩

private theorem rep394 : TypedSKSharedLoop.certificate.representative 394 = ⟨15, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row394_3 : CertifiedMove := ⟨⟨394, 3, 3, .stay, 403⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 394 3 (.sep) (.stay) 403
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 394)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep394]
  rfl
⟩

private theorem rep403 : TypedSKSharedLoop.certificate.representative 403 = ⟨2794, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row403_3 : CertifiedMove := ⟨⟨403, 3, 3, .right, 412⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 403 3 (.sep) (.right) 412
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 403)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep403]
  rfl
⟩

private theorem rep412 : TypedSKSharedLoop.certificate.representative 412 = ⟨2793, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row412_1 : CertifiedMove := ⟨⟨412, 1, 1, .right, 412⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 412 1 (.bit false) (.right) 412
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 412)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep412]
  rfl
⟩

def row412_2 : CertifiedMove := ⟨⟨412, 2, 2, .right, 412⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 412 2 (.bit true) (.right) 412
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 412)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep412]
  rfl
⟩

def row412_3 : CertifiedMove := ⟨⟨412, 3, 3, .right, 421⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 412 3 (.sep) (.right) 421
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 412)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep412]
  rfl
⟩

private theorem rep421 : TypedSKSharedLoop.certificate.representative 421 = ⟨2792, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row421_1 : CertifiedMove := ⟨⟨421, 1, 1, .stay, 431⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 421 1 (.bit false) (.stay) 431
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 421)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep421]
  rfl
⟩

private theorem rep431 : TypedSKSharedLoop.certificate.representative 431 = ⟨2799, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row431_1 : CertifiedMove := ⟨⟨431, 1, 1, .right, 431⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 431 1 (.bit false) (.right) 431
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 431)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep431]
  rfl
⟩

def row431_2 : CertifiedMove := ⟨⟨431, 2, 1, .right, 443⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 431 2 (.bit false) (.right) 443
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 431)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep431]
  rfl
⟩

private theorem rep443 : TypedSKSharedLoop.certificate.representative 443 = ⟨2800, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row443_2 : CertifiedMove := ⟨⟨443, 2, 2, .right, 443⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 443 2 (.bit true) (.right) 443
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 443)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep443]
  rfl
⟩

def row443_1 : CertifiedMove := ⟨⟨443, 1, 2, .right, 431⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 443 1 (.bit true) (.right) 431
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 443)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep443]
  rfl
⟩

def row431_3 : CertifiedMove := ⟨⟨431, 3, 1, .right, 444⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 431 3 (.bit false) (.right) 444
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 431)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep431]
  rfl
⟩

private theorem rep444 : TypedSKSharedLoop.certificate.representative 444 = ⟨2801, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row444_3 : CertifiedMove := ⟨⟨444, 3, 3, .right, 444⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 444 3 (.sep) (.right) 444
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 444)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep444]
  rfl
⟩

def row444_0 : CertifiedMove := ⟨⟨444, 0, 3, .stay, 442⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 444 0 (.sep) (.stay) 442
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 444)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep444]
  rfl
⟩

private theorem rep442 : TypedSKSharedLoop.certificate.representative 442 = ⟨2802, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row442_3 : CertifiedMove := ⟨⟨442, 3, 3, .stay, 469⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 442 3 (.sep) (.stay) 469
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 442)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep442]
  rfl
⟩

private theorem rep469 : TypedSKSharedLoop.certificate.representative 469 = ⟨2803, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row469_3 : CertifiedMove := ⟨⟨469, 3, 3, .left, 469⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 469 3 (.sep) (.left) 469
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 469)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep469]
  rfl
⟩

def row469_1 : CertifiedMove := ⟨⟨469, 1, 1, .left, 469⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 469 1 (.bit false) (.left) 469
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 469)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep469]
  rfl
⟩

def row469_2 : CertifiedMove := ⟨⟨469, 2, 2, .left, 469⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 469 2 (.bit true) (.left) 469
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 469)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep469]
  rfl
⟩

def row469_0 : CertifiedMove := ⟨⟨469, 0, 0, .right, 486⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 469 0 (.blank) (.right) 486
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 469)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep469]
  rfl
⟩

private theorem rep486 : TypedSKSharedLoop.certificate.representative 486 = ⟨2804, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row486_3 : CertifiedMove := ⟨⟨486, 3, 3, .stay, 497⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 486 3 (.sep) (.stay) 497
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 486)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep486]
  rfl
⟩

private theorem rep497 : TypedSKSharedLoop.certificate.representative 497 = ⟨13, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row497_3 : CertifiedMove := ⟨⟨497, 3, 3, .stay, 508⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 497 3 (.sep) (.stay) 508
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 497)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep497]
  rfl
⟩

private theorem rep508 : TypedSKSharedLoop.certificate.representative 508 = ⟨2443, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row508_3 : CertifiedMove := ⟨⟨508, 3, 3, .right, 521⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 508 3 (.sep) (.right) 521
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 508)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep508]
  rfl
⟩

private theorem rep521 : TypedSKSharedLoop.certificate.representative 521 = ⟨2442, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row521_1 : CertifiedMove := ⟨⟨521, 1, 1, .right, 521⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 521 1 (.bit false) (.right) 521
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 521)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep521]
  rfl
⟩

def row521_2 : CertifiedMove := ⟨⟨521, 2, 2, .right, 521⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 521 2 (.bit true) (.right) 521
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 521)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep521]
  rfl
⟩

def row521_3 : CertifiedMove := ⟨⟨521, 3, 3, .right, 534⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 521 3 (.sep) (.right) 534
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 521)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep521]
  rfl
⟩

private theorem rep534 : TypedSKSharedLoop.certificate.representative 534 = ⟨2441, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row534_1 : CertifiedMove := ⟨⟨534, 1, 1, .stay, 556⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 534 1 (.bit false) (.stay) 556
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 534)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep534]
  rfl
⟩

private theorem rep556 : TypedSKSharedLoop.certificate.representative 556 = ⟨2448, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row556_1 : CertifiedMove := ⟨⟨556, 1, 1, .right, 556⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 556 1 (.bit false) (.right) 556
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 556)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep556]
  rfl
⟩

def row556_2 : CertifiedMove := ⟨⟨556, 2, 1, .right, 562⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 556 2 (.bit false) (.right) 562
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 556)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep556]
  rfl
⟩

private theorem rep11 : TypedSKSharedLoop.certificate.representative 11 = ⟨10696, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row11_3 : CertifiedMove := ⟨⟨11, 3, 1, .right, 4⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 11 3 (.bit false) (.right) 4
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 11)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep11]
  rfl
⟩

private theorem rep77 : TypedSKSharedLoop.certificate.representative 77 = ⟨10722, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row77_3 : CertifiedMove := ⟨⟨77, 3, 1, .right, 60⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 77 3 (.bit false) (.right) 60
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 77)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep77]
  rfl
⟩

private theorem rep204 : TypedSKSharedLoop.certificate.representative 204 = ⟨10774, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row204_3 : CertifiedMove := ⟨⟨204, 3, 1, .right, 178⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 204 3 (.bit false) (.right) 178
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 204)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep204]
  rfl
⟩

def row333_1 : CertifiedMove := ⟨⟨333, 1, 1, .stay, 343⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 333 1 (.bit false) (.stay) 343
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 333)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep333]
  rfl
⟩

def row343_1 : CertifiedMove := ⟨⟨343, 1, 1, .right, 343⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 343 1 (.bit false) (.right) 343
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 343)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep343]
  rfl
⟩

private theorem rep160 : TypedSKSharedLoop.certificate.representative 160 = ⟨323, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row160_2 : CertifiedMove := ⟨⟨160, 2, 2, .stay, 169⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 160 2 (.bit true) (.stay) 169
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 160)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep160]
  rfl
⟩

private theorem rep169 : TypedSKSharedLoop.certificate.representative 169 = ⟨2139, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row169_2 : CertifiedMove := ⟨⟨169, 2, 2, .stay, 179⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 169 2 (.bit true) (.stay) 179
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 169)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep169]
  rfl
⟩

private theorem rep179 : TypedSKSharedLoop.certificate.representative 179 = ⟨10924, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row179_2 : CertifiedMove := ⟨⟨179, 2, 2, .right, 192⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 179 2 (.bit true) (.right) 192
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 179)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep179]
  rfl
⟩

private theorem rep192 : TypedSKSharedLoop.certificate.representative 192 = ⟨10925, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row192_1 : CertifiedMove := ⟨⟨192, 1, 1, .left, 208⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 192 1 (.bit false) (.left) 208
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 192)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep192]
  rfl
⟩

private theorem rep208 : TypedSKSharedLoop.certificate.representative 208 = ⟨10930, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row208_2 : CertifiedMove := ⟨⟨208, 2, 1, .right, 179⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 208 2 (.bit false) (.right) 179
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 208)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep208]
  rfl
⟩

def row179_1 : CertifiedMove := ⟨⟨179, 1, 1, .right, 192⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 179 1 (.bit false) (.right) 192
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 179)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep179]
  rfl
⟩

def row208_1 : CertifiedMove := ⟨⟨208, 1, 1, .right, 179⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 208 1 (.bit false) (.right) 179
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 208)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep208]
  rfl
⟩

def row192_2 : CertifiedMove := ⟨⟨192, 2, 2, .left, 209⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 192 2 (.bit true) (.left) 209
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 192)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep192]
  rfl
⟩

private theorem rep209 : TypedSKSharedLoop.certificate.representative 209 = ⟨10931, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row209_1 : CertifiedMove := ⟨⟨209, 1, 2, .right, 179⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 209 1 (.bit true) (.right) 179
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 209)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep209]
  rfl
⟩

def row209_2 : CertifiedMove := ⟨⟨209, 2, 2, .right, 179⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 209 2 (.bit true) (.right) 179
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 209)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep209]
  rfl
⟩

def row192_3 : CertifiedMove := ⟨⟨192, 3, 3, .left, 210⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 192 3 (.sep) (.left) 210
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 192)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep192]
  rfl
⟩

private theorem rep210 : TypedSKSharedLoop.certificate.representative 210 = ⟨10932, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row210_2 : CertifiedMove := ⟨⟨210, 2, 3, .right, 179⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 210 2 (.sep) (.right) 179
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 210)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep210]
  rfl
⟩

def row179_3 : CertifiedMove := ⟨⟨179, 3, 3, .right, 192⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 179 3 (.sep) (.right) 192
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 179)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep179]
  rfl
⟩

def row208_3 : CertifiedMove := ⟨⟨208, 3, 1, .right, 179⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 208 3 (.bit false) (.right) 179
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 208)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep208]
  rfl
⟩

def row210_1 : CertifiedMove := ⟨⟨210, 1, 3, .right, 179⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 210 1 (.sep) (.right) 179
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 210)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep210]
  rfl
⟩

def row210_3 : CertifiedMove := ⟨⟨210, 3, 3, .right, 179⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 210 3 (.sep) (.right) 179
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 210)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep210]
  rfl
⟩

def row192_0 : CertifiedMove := ⟨⟨192, 0, 0, .left, 207⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 192 0 (.blank) (.left) 207
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 192)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep192]
  rfl
⟩

private theorem rep207 : TypedSKSharedLoop.certificate.representative 207 = ⟨10927, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row207_3 : CertifiedMove := ⟨⟨207, 3, 0, .stay, 240⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 207 3 (.blank) (.stay) 240
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 207)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep207]
  rfl
⟩

private theorem rep240 : TypedSKSharedLoop.certificate.representative 240 = ⟨10928, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row240_0 : CertifiedMove := ⟨⟨240, 0, 0, .stay, 252⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 240 0 (.blank) (.stay) 252
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 240)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep240]
  rfl
⟩

private theorem rep252 : TypedSKSharedLoop.certificate.representative 252 = ⟨10933, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row252_0 : CertifiedMove := ⟨⟨252, 0, 0, .left, 270⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 252 0 (.blank) (.left) 270
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 252)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep252]
  rfl
⟩

private theorem rep270 : TypedSKSharedLoop.certificate.representative 270 = ⟨10934, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row270_3 : CertifiedMove := ⟨⟨270, 3, 3, .stay, 282⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 270 3 (.sep) (.stay) 282
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 270)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep270]
  rfl
⟩

private theorem rep282 : TypedSKSharedLoop.certificate.representative 282 = ⟨10935, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row282_3 : CertifiedMove := ⟨⟨282, 3, 3, .left, 282⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 282 3 (.sep) (.left) 282
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 282)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep282]
  rfl
⟩

def row282_1 : CertifiedMove := ⟨⟨282, 1, 1, .left, 282⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 282 1 (.bit false) (.left) 282
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 282)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep282]
  rfl
⟩

def row282_2 : CertifiedMove := ⟨⟨282, 2, 2, .left, 282⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 282 2 (.bit true) (.left) 282
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 282)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep282]
  rfl
⟩

def row282_0 : CertifiedMove := ⟨⟨282, 0, 0, .right, 294⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 282 0 (.blank) (.right) 294
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 282)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep282]
  rfl
⟩

private theorem rep294 : TypedSKSharedLoop.certificate.representative 294 = ⟨10936, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row294_3 : CertifiedMove := ⟨⟨294, 3, 3, .stay, 304⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 294 3 (.sep) (.stay) 304
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 294)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep294]
  rfl
⟩

private theorem rep304 : TypedSKSharedLoop.certificate.representative 304 = ⟨19, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row304_3 : CertifiedMove := ⟨⟨304, 3, 3, .stay, 314⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 304 3 (.sep) (.stay) 314
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 304)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep304]
  rfl
⟩

private theorem rep314 : TypedSKSharedLoop.certificate.representative 314 = ⟨2861, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row314_3 : CertifiedMove := ⟨⟨314, 3, 3, .right, 324⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 314 3 (.sep) (.right) 324
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 314)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep314]
  rfl
⟩

private theorem rep324 : TypedSKSharedLoop.certificate.representative 324 = ⟨2860, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row324_1 : CertifiedMove := ⟨⟨324, 1, 1, .right, 324⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 324 1 (.bit false) (.right) 324
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 324)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep324]
  rfl
⟩

def row324_2 : CertifiedMove := ⟨⟨324, 2, 2, .right, 324⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 324 2 (.bit true) (.right) 324
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 324)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep324]
  rfl
⟩

def row324_3 : CertifiedMove := ⟨⟨324, 3, 3, .right, 334⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 324 3 (.sep) (.right) 334
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 324)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep324]
  rfl
⟩

private theorem rep334 : TypedSKSharedLoop.certificate.representative 334 = ⟨2859, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row334_1 : CertifiedMove := ⟨⟨334, 1, 1, .stay, 344⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 334 1 (.bit false) (.stay) 344
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 334)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep334]
  rfl
⟩

def row421_2 : CertifiedMove := ⟨⟨421, 2, 2, .stay, 431⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 421 2 (.bit true) (.stay) 431
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 421)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep421]
  rfl
⟩

end Roadmap45.NormalFullContinuation
