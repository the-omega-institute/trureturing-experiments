import ContinuationKernel

set_option autoImplicit false
set_option maxRecDepth 8192

namespace Roadmap45.NormalFullContinuation

open D5.S0.Computability.WordNetwork
open D5.S0.Rewriting
open D5.S0.Computability.BinaryMachine.ControlQuotient
open private compile_cell_move from NormalTail

private theorem rep44 : TypedSKSharedLoop.certificate.representative 44 = ⟨311, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row44_2 : CertifiedMove := ⟨⟨44, 2, 2, .stay, 55⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 44 2 (.bit true) (.stay) 55
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 44)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep44]
  rfl
⟩

private theorem rep55 : TypedSKSharedLoop.certificate.representative 55 = ⟨2137, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row55_2 : CertifiedMove := ⟨⟨55, 2, 2, .stay, 61⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 55 2 (.bit true) (.stay) 61
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 55)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep55]
  rfl
⟩

private theorem rep61 : TypedSKSharedLoop.certificate.representative 61 = ⟨10729, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row61_2 : CertifiedMove := ⟨⟨61, 2, 2, .right, 69⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 61 2 (.bit true) (.right) 69
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 61)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep61]
  rfl
⟩

private theorem rep69 : TypedSKSharedLoop.certificate.representative 69 = ⟨10730, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row69_1 : CertifiedMove := ⟨⟨69, 1, 1, .left, 81⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 69 1 (.bit false) (.left) 81
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 69)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep69]
  rfl
⟩

private theorem rep81 : TypedSKSharedLoop.certificate.representative 81 = ⟨10735, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row81_2 : CertifiedMove := ⟨⟨81, 2, 1, .right, 61⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 81 2 (.bit false) (.right) 61
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 81)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep81]
  rfl
⟩

def row61_1 : CertifiedMove := ⟨⟨61, 1, 1, .right, 69⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 61 1 (.bit false) (.right) 69
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 61)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep61]
  rfl
⟩

def row69_2 : CertifiedMove := ⟨⟨69, 2, 2, .left, 82⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 69 2 (.bit true) (.left) 82
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 69)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep69]
  rfl
⟩

private theorem rep82 : TypedSKSharedLoop.certificate.representative 82 = ⟨10736, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row82_1 : CertifiedMove := ⟨⟨82, 1, 2, .right, 61⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 82 1 (.bit true) (.right) 61
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 82)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep82]
  rfl
⟩

def row81_1 : CertifiedMove := ⟨⟨81, 1, 1, .right, 61⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 81 1 (.bit false) (.right) 61
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 81)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep81]
  rfl
⟩

def row69_3 : CertifiedMove := ⟨⟨69, 3, 3, .left, 83⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 69 3 (.sep) (.left) 83
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 69)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep69]
  rfl
⟩

private theorem rep83 : TypedSKSharedLoop.certificate.representative 83 = ⟨10737, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row83_2 : CertifiedMove := ⟨⟨83, 2, 3, .right, 61⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 83 2 (.sep) (.right) 61
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 83)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep83]
  rfl
⟩

def row61_3 : CertifiedMove := ⟨⟨61, 3, 3, .right, 69⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 61 3 (.sep) (.right) 69
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 61)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep61]
  rfl
⟩

def row82_3 : CertifiedMove := ⟨⟨82, 3, 2, .right, 61⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 82 3 (.bit true) (.right) 61
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 82)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep82]
  rfl
⟩

def row82_2 : CertifiedMove := ⟨⟨82, 2, 2, .right, 61⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 82 2 (.bit true) (.right) 61
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 82)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep82]
  rfl
⟩

def row83_1 : CertifiedMove := ⟨⟨83, 1, 3, .right, 61⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 83 1 (.sep) (.right) 61
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 83)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep83]
  rfl
⟩

def row83_3 : CertifiedMove := ⟨⟨83, 3, 3, .right, 61⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 83 3 (.sep) (.right) 61
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 83)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep83]
  rfl
⟩

def row69_0 : CertifiedMove := ⟨⟨69, 0, 0, .left, 80⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 69 0 (.blank) (.left) 80
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 69)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep69]
  rfl
⟩

private theorem rep80 : TypedSKSharedLoop.certificate.representative 80 = ⟨10732, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row80_3 : CertifiedMove := ⟨⟨80, 3, 0, .stay, 97⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 80 3 (.blank) (.stay) 97
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 80)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep80]
  rfl
⟩

private theorem rep97 : TypedSKSharedLoop.certificate.representative 97 = ⟨10733, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row97_0 : CertifiedMove := ⟨⟨97, 0, 0, .stay, 105⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 97 0 (.blank) (.stay) 105
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 97)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep97]
  rfl
⟩

private theorem rep105 : TypedSKSharedLoop.certificate.representative 105 = ⟨10738, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row105_0 : CertifiedMove := ⟨⟨105, 0, 0, .left, 112⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 105 0 (.blank) (.left) 112
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 105)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep105]
  rfl
⟩

private theorem rep112 : TypedSKSharedLoop.certificate.representative 112 = ⟨10739, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row112_3 : CertifiedMove := ⟨⟨112, 3, 3, .stay, 119⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 112 3 (.sep) (.stay) 119
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 112)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep112]
  rfl
⟩

private theorem rep119 : TypedSKSharedLoop.certificate.representative 119 = ⟨10740, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row119_3 : CertifiedMove := ⟨⟨119, 3, 3, .left, 119⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 119 3 (.sep) (.left) 119
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 119)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep119]
  rfl
⟩

def row119_1 : CertifiedMove := ⟨⟨119, 1, 1, .left, 119⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 119 1 (.bit false) (.left) 119
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 119)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep119]
  rfl
⟩

def row119_2 : CertifiedMove := ⟨⟨119, 2, 2, .left, 119⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 119 2 (.bit true) (.left) 119
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 119)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep119]
  rfl
⟩

def row119_0 : CertifiedMove := ⟨⟨119, 0, 0, .right, 128⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 119 0 (.blank) (.right) 128
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 119)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep119]
  rfl
⟩

private theorem rep128 : TypedSKSharedLoop.certificate.representative 128 = ⟨10741, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row128_3 : CertifiedMove := ⟨⟨128, 3, 3, .stay, 137⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 128 3 (.sep) (.stay) 137
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 128)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep128]
  rfl
⟩

private theorem rep137 : TypedSKSharedLoop.certificate.representative 137 = ⟨4, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row137_3 : CertifiedMove := ⟨⟨137, 3, 3, .stay, 152⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 137 3 (.sep) (.stay) 152
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 137)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep137]
  rfl
⟩

private theorem rep152 : TypedSKSharedLoop.certificate.representative 152 = ⟨330, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row152_3 : CertifiedMove := ⟨⟨152, 3, 3, .right, 161⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 152 3 (.sep) (.right) 161
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 152)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep152]
  rfl
⟩

private theorem rep161 : TypedSKSharedLoop.certificate.representative 161 = ⟨329, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row161_1 : CertifiedMove := ⟨⟨161, 1, 1, .stay, 170⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 161 1 (.bit false) (.stay) 170
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 161)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep161]
  rfl
⟩

private theorem rep170 : TypedSKSharedLoop.certificate.representative 170 = ⟨2140, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row170_1 : CertifiedMove := ⟨⟨170, 1, 1, .stay, 180⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 170 1 (.bit false) (.stay) 180
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 170)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep170]
  rfl
⟩

private theorem rep180 : TypedSKSharedLoop.certificate.representative 180 = ⟨10807, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row180_1 : CertifiedMove := ⟨⟨180, 1, 1, .right, 193⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 180 1 (.bit false) (.right) 193
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 180)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep180]
  rfl
⟩

private theorem rep193 : TypedSKSharedLoop.certificate.representative 193 = ⟨10808, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row193_2 : CertifiedMove := ⟨⟨193, 2, 2, .left, 213⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 193 2 (.bit true) (.left) 213
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 193)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep193]
  rfl
⟩

private theorem rep213 : TypedSKSharedLoop.certificate.representative 213 = ⟨10814, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row213_1 : CertifiedMove := ⟨⟨213, 1, 2, .right, 180⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 213 1 (.bit true) (.right) 180
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 213)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep213]
  rfl
⟩

def row180_2 : CertifiedMove := ⟨⟨180, 2, 2, .right, 193⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 180 2 (.bit true) (.right) 193
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 180)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep180]
  rfl
⟩

def row193_1 : CertifiedMove := ⟨⟨193, 1, 1, .left, 212⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 193 1 (.bit false) (.left) 212
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 193)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep193]
  rfl
⟩

private theorem rep212 : TypedSKSharedLoop.certificate.representative 212 = ⟨10813, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row212_2 : CertifiedMove := ⟨⟨212, 2, 1, .right, 180⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 212 2 (.bit false) (.right) 180
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 212)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep212]
  rfl
⟩

def row212_1 : CertifiedMove := ⟨⟨212, 1, 1, .right, 180⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 212 1 (.bit false) (.right) 180
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 212)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep212]
  rfl
⟩

def row193_3 : CertifiedMove := ⟨⟨193, 3, 3, .left, 214⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 193 3 (.sep) (.left) 214
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 193)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep193]
  rfl
⟩

private theorem rep214 : TypedSKSharedLoop.certificate.representative 214 = ⟨10815, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row214_2 : CertifiedMove := ⟨⟨214, 2, 3, .right, 180⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 214 2 (.sep) (.right) 180
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 214)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep214]
  rfl
⟩

def row180_3 : CertifiedMove := ⟨⟨180, 3, 3, .right, 193⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 180 3 (.sep) (.right) 193
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 180)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep180]
  rfl
⟩

def row213_3 : CertifiedMove := ⟨⟨213, 3, 2, .right, 180⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 213 3 (.bit true) (.right) 180
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 213)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep213]
  rfl
⟩

def row213_2 : CertifiedMove := ⟨⟨213, 2, 2, .right, 180⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 213 2 (.bit true) (.right) 180
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 213)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep213]
  rfl
⟩

def row214_1 : CertifiedMove := ⟨⟨214, 1, 3, .right, 180⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 214 1 (.sep) (.right) 180
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 214)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep214]
  rfl
⟩

def row214_3 : CertifiedMove := ⟨⟨214, 3, 3, .right, 180⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 214 3 (.sep) (.right) 180
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 214)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep214]
  rfl
⟩

def row193_0 : CertifiedMove := ⟨⟨193, 0, 0, .left, 211⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 193 0 (.blank) (.left) 211
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 193)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep193]
  rfl
⟩

private theorem rep211 : TypedSKSharedLoop.certificate.representative 211 = ⟨10810, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row211_3 : CertifiedMove := ⟨⟨211, 3, 0, .stay, 241⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 211 3 (.blank) (.stay) 241
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 211)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep211]
  rfl
⟩

private theorem rep241 : TypedSKSharedLoop.certificate.representative 241 = ⟨10811, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row241_0 : CertifiedMove := ⟨⟨241, 0, 0, .stay, 253⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 241 0 (.blank) (.stay) 253
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 241)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep241]
  rfl
⟩

private theorem rep253 : TypedSKSharedLoop.certificate.representative 253 = ⟨10816, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row253_0 : CertifiedMove := ⟨⟨253, 0, 0, .left, 271⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 253 0 (.blank) (.left) 271
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 253)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep253]
  rfl
⟩

private theorem rep271 : TypedSKSharedLoop.certificate.representative 271 = ⟨10817, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row271_3 : CertifiedMove := ⟨⟨271, 3, 3, .stay, 283⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 271 3 (.sep) (.stay) 283
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 271)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep271]
  rfl
⟩

private theorem rep283 : TypedSKSharedLoop.certificate.representative 283 = ⟨10818, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row283_3 : CertifiedMove := ⟨⟨283, 3, 3, .left, 283⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 283 3 (.sep) (.left) 283
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 283)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep283]
  rfl
⟩

def row283_1 : CertifiedMove := ⟨⟨283, 1, 1, .left, 283⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 283 1 (.bit false) (.left) 283
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 283)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep283]
  rfl
⟩

def row283_2 : CertifiedMove := ⟨⟨283, 2, 2, .left, 283⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 283 2 (.bit true) (.left) 283
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 283)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep283]
  rfl
⟩

def row283_0 : CertifiedMove := ⟨⟨283, 0, 0, .right, 295⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 283 0 (.blank) (.right) 295
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 283)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep283]
  rfl
⟩

private theorem rep295 : TypedSKSharedLoop.certificate.representative 295 = ⟨10819, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row295_3 : CertifiedMove := ⟨⟨295, 3, 3, .stay, 305⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 295 3 (.sep) (.stay) 305
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 295)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep295]
  rfl
⟩

private theorem rep305 : TypedSKSharedLoop.certificate.representative 305 = ⟨10, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row305_3 : CertifiedMove := ⟨⟨305, 3, 3, .stay, 315⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 305 3 (.sep) (.stay) 315
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 305)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep305]
  rfl
⟩

private theorem rep315 : TypedSKSharedLoop.certificate.representative 315 = ⟨2740, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row315_3 : CertifiedMove := ⟨⟨315, 3, 3, .right, 325⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 315 3 (.sep) (.right) 325
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 315)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep315]
  rfl
⟩

private theorem rep325 : TypedSKSharedLoop.certificate.representative 325 = ⟨2739, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row325_2 : CertifiedMove := ⟨⟨325, 2, 2, .right, 325⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 325 2 (.bit true) (.right) 325
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 325)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep325]
  rfl
⟩

def row325_1 : CertifiedMove := ⟨⟨325, 1, 1, .right, 325⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 325 1 (.bit false) (.right) 325
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 325)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep325]
  rfl
⟩

def row325_3 : CertifiedMove := ⟨⟨325, 3, 3, .right, 335⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 325 3 (.sep) (.right) 335
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 325)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep325]
  rfl
⟩

private theorem rep335 : TypedSKSharedLoop.certificate.representative 335 = ⟨2738, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row335_2 : CertifiedMove := ⟨⟨335, 2, 2, .stay, 345⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 335 2 (.bit true) (.stay) 345
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 335)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep335]
  rfl
⟩

private theorem rep345 : TypedSKSharedLoop.certificate.representative 345 = ⟨2745, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row345_2 : CertifiedMove := ⟨⟨345, 2, 1, .right, 360⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 345 2 (.bit false) (.right) 360
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 345)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep345]
  rfl
⟩

private theorem rep360 : TypedSKSharedLoop.certificate.representative 360 = ⟨2746, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row360_2 : CertifiedMove := ⟨⟨360, 2, 2, .right, 360⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 360 2 (.bit true) (.right) 360
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 360)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep360]
  rfl
⟩

def row360_1 : CertifiedMove := ⟨⟨360, 1, 2, .right, 345⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 360 1 (.bit true) (.right) 345
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 360)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep360]
  rfl
⟩

def row345_1 : CertifiedMove := ⟨⟨345, 1, 1, .right, 345⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 345 1 (.bit false) (.right) 345
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 345)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep345]
  rfl
⟩

def row345_3 : CertifiedMove := ⟨⟨345, 3, 1, .right, 361⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 345 3 (.bit false) (.right) 361
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 345)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep345]
  rfl
⟩

private theorem rep361 : TypedSKSharedLoop.certificate.representative 361 = ⟨2747, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row361_3 : CertifiedMove := ⟨⟨361, 3, 3, .right, 361⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 361 3 (.sep) (.right) 361
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 361)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep361]
  rfl
⟩

def row361_0 : CertifiedMove := ⟨⟨361, 0, 3, .stay, 359⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 361 0 (.sep) (.stay) 359
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 361)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep361]
  rfl
⟩

private theorem rep359 : TypedSKSharedLoop.certificate.representative 359 = ⟨2748, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row359_3 : CertifiedMove := ⟨⟨359, 3, 3, .stay, 377⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 359 3 (.sep) (.stay) 377
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 359)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep359]
  rfl
⟩

private theorem rep377 : TypedSKSharedLoop.certificate.representative 377 = ⟨2749, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row377_3 : CertifiedMove := ⟨⟨377, 3, 3, .left, 377⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 377 3 (.sep) (.left) 377
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 377)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep377]
  rfl
⟩

def row377_1 : CertifiedMove := ⟨⟨377, 1, 1, .left, 377⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 377 1 (.bit false) (.left) 377
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 377)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep377]
  rfl
⟩

def row377_2 : CertifiedMove := ⟨⟨377, 2, 2, .left, 377⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 377 2 (.bit true) (.left) 377
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 377)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep377]
  rfl
⟩

def row377_0 : CertifiedMove := ⟨⟨377, 0, 0, .right, 386⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 377 0 (.blank) (.right) 386
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 377)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep377]
  rfl
⟩

private theorem rep386 : TypedSKSharedLoop.certificate.representative 386 = ⟨2750, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row386_3 : CertifiedMove := ⟨⟨386, 3, 3, .stay, 395⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 386 3 (.sep) (.stay) 395
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 386)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep386]
  rfl
⟩

private theorem rep395 : TypedSKSharedLoop.certificate.representative 395 = ⟨11, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row395_3 : CertifiedMove := ⟨⟨395, 3, 3, .stay, 404⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 395 3 (.sep) (.stay) 404
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 395)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep395]
  rfl
⟩

private theorem rep404 : TypedSKSharedLoop.certificate.representative 404 = ⟨372, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row404_3 : CertifiedMove := ⟨⟨404, 3, 3, .right, 413⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 404 3 (.sep) (.right) 413
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 404)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep404]
  rfl
⟩

private theorem rep413 : TypedSKSharedLoop.certificate.representative 413 = ⟨371, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row413_2 : CertifiedMove := ⟨⟨413, 2, 2, .stay, 422⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 413 2 (.bit true) (.stay) 422
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 413)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep413]
  rfl
⟩

private theorem rep422 : TypedSKSharedLoop.certificate.representative 422 = ⟨2147, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row422_2 : CertifiedMove := ⟨⟨422, 2, 2, .stay, 433⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 422 2 (.bit true) (.stay) 433
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 422)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep422]
  rfl
⟩

private theorem rep433 : TypedSKSharedLoop.certificate.representative 433 = ⟨10833, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row433_2 : CertifiedMove := ⟨⟨433, 2, 2, .right, 446⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 433 2 (.bit true) (.right) 446
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 433)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep433]
  rfl
⟩

private theorem rep446 : TypedSKSharedLoop.certificate.representative 446 = ⟨10834, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row446_1 : CertifiedMove := ⟨⟨446, 1, 1, .left, 475⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 446 1 (.bit false) (.left) 475
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 446)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep446]
  rfl
⟩

private theorem rep475 : TypedSKSharedLoop.certificate.representative 475 = ⟨10839, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row475_2 : CertifiedMove := ⟨⟨475, 2, 1, .right, 433⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 475 2 (.bit false) (.right) 433
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 475)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep475]
  rfl
⟩

def row433_1 : CertifiedMove := ⟨⟨433, 1, 1, .right, 446⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 433 1 (.bit false) (.right) 446
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 433)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep433]
  rfl
⟩

def row475_1 : CertifiedMove := ⟨⟨475, 1, 1, .right, 433⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 475 1 (.bit false) (.right) 433
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 475)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep475]
  rfl
⟩

def row446_2 : CertifiedMove := ⟨⟨446, 2, 2, .left, 476⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 446 2 (.bit true) (.left) 476
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 446)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep446]
  rfl
⟩

private theorem rep476 : TypedSKSharedLoop.certificate.representative 476 = ⟨10840, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row476_1 : CertifiedMove := ⟨⟨476, 1, 2, .right, 433⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 476 1 (.bit true) (.right) 433
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 476)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep476]
  rfl
⟩

def row446_3 : CertifiedMove := ⟨⟨446, 3, 3, .left, 477⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 446 3 (.sep) (.left) 477
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 446)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep446]
  rfl
⟩

private theorem rep477 : TypedSKSharedLoop.certificate.representative 477 = ⟨10841, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row477_2 : CertifiedMove := ⟨⟨477, 2, 3, .right, 433⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 477 2 (.sep) (.right) 433
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 477)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep477]
  rfl
⟩

def row433_3 : CertifiedMove := ⟨⟨433, 3, 3, .right, 446⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 433 3 (.sep) (.right) 446
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 433)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep433]
  rfl
⟩

def row475_3 : CertifiedMove := ⟨⟨475, 3, 1, .right, 433⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 475 3 (.bit false) (.right) 433
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 475)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep475]
  rfl
⟩

def row476_2 : CertifiedMove := ⟨⟨476, 2, 2, .right, 433⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 476 2 (.bit true) (.right) 433
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 476)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep476]
  rfl
⟩

end Roadmap45.NormalFullContinuation
