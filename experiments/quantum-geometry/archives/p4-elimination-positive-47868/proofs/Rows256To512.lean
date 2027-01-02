import ContinuationKernel

set_option autoImplicit false
set_option maxRecDepth 8192

namespace Roadmap45.NormalFullContinuation

open D5.S0.Computability.WordNetwork
open D5.S0.Rewriting
open D5.S0.Computability.BinaryMachine.ControlQuotient
open private compile_cell_move from NormalTail

private theorem rep72 : TypedSKSharedLoop.certificate.representative 72 = ⟨10756, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row72_2 : CertifiedMove := ⟨⟨72, 2, 2, .left, 91⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 72 2 (.bit true) (.left) 91
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 72)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep72]
  rfl
⟩

private theorem rep91 : TypedSKSharedLoop.certificate.representative 91 = ⟨10762, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row91_1 : CertifiedMove := ⟨⟨91, 1, 2, .right, 64⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 91 1 (.bit true) (.right) 64
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 91)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep91]
  rfl
⟩

def row91_2 : CertifiedMove := ⟨⟨91, 2, 2, .right, 64⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 91 2 (.bit true) (.right) 64
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 91)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep91]
  rfl
⟩

def row72_3 : CertifiedMove := ⟨⟨72, 3, 3, .left, 92⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 72 3 (.sep) (.left) 92
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 72)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep72]
  rfl
⟩

private theorem rep92 : TypedSKSharedLoop.certificate.representative 92 = ⟨10763, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row92_2 : CertifiedMove := ⟨⟨92, 2, 3, .right, 64⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 92 2 (.sep) (.right) 64
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 92)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep92]
  rfl
⟩

private theorem rep64 : TypedSKSharedLoop.certificate.representative 64 = ⟨10755, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row64_3 : CertifiedMove := ⟨⟨64, 3, 3, .right, 72⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 64 3 (.sep) (.right) 72
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 64)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep64]
  rfl
⟩

def row92_3 : CertifiedMove := ⟨⟨92, 3, 3, .right, 64⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 92 3 (.sep) (.right) 64
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 92)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep92]
  rfl
⟩

def row72_0 : CertifiedMove := ⟨⟨72, 0, 0, .left, 89⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 72 0 (.blank) (.left) 89
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 72)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep72]
  rfl
⟩

private theorem rep89 : TypedSKSharedLoop.certificate.representative 89 = ⟨10758, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row89_3 : CertifiedMove := ⟨⟨89, 3, 0, .stay, 100⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 89 3 (.blank) (.stay) 100
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 89)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep89]
  rfl
⟩

private theorem rep100 : TypedSKSharedLoop.certificate.representative 100 = ⟨10759, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row100_0 : CertifiedMove := ⟨⟨100, 0, 0, .stay, 107⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 100 0 (.blank) (.stay) 107
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 100)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep100]
  rfl
⟩

private theorem rep107 : TypedSKSharedLoop.certificate.representative 107 = ⟨10764, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row107_0 : CertifiedMove := ⟨⟨107, 0, 0, .left, 114⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 107 0 (.blank) (.left) 114
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 107)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep107]
  rfl
⟩

private theorem rep114 : TypedSKSharedLoop.certificate.representative 114 = ⟨10765, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row114_3 : CertifiedMove := ⟨⟨114, 3, 3, .stay, 121⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 114 3 (.sep) (.stay) 121
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 114)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep114]
  rfl
⟩

private theorem rep121 : TypedSKSharedLoop.certificate.representative 121 = ⟨10766, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row121_3 : CertifiedMove := ⟨⟨121, 3, 3, .left, 121⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 121 3 (.sep) (.left) 121
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 121)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep121]
  rfl
⟩

def row121_2 : CertifiedMove := ⟨⟨121, 2, 2, .left, 121⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 121 2 (.bit true) (.left) 121
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 121)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep121]
  rfl
⟩

def row121_1 : CertifiedMove := ⟨⟨121, 1, 1, .left, 121⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 121 1 (.bit false) (.left) 121
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 121)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep121]
  rfl
⟩

def row121_0 : CertifiedMove := ⟨⟨121, 0, 0, .right, 130⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 121 0 (.blank) (.right) 130
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 121)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep121]
  rfl
⟩

private theorem rep130 : TypedSKSharedLoop.certificate.representative 130 = ⟨10767, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row130_3 : CertifiedMove := ⟨⟨130, 3, 3, .stay, 139⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 130 3 (.sep) (.stay) 139
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 130)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep130]
  rfl
⟩

private theorem rep139 : TypedSKSharedLoop.certificate.representative 139 = ⟨6, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row139_3 : CertifiedMove := ⟨⟨139, 3, 3, .stay, 154⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 139 3 (.sep) (.stay) 154
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 139)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep139]
  rfl
⟩

private theorem rep154 : TypedSKSharedLoop.certificate.representative 154 = ⟨342, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row154_3 : CertifiedMove := ⟨⟨154, 3, 3, .right, 163⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 154 3 (.sep) (.right) 163
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 154)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep154]
  rfl
⟩

private theorem rep163 : TypedSKSharedLoop.certificate.representative 163 = ⟨341, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row163_1 : CertifiedMove := ⟨⟨163, 1, 1, .stay, 172⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 163 1 (.bit false) (.stay) 172
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 163)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep163]
  rfl
⟩

private theorem rep172 : TypedSKSharedLoop.certificate.representative 172 = ⟨2142, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row172_1 : CertifiedMove := ⟨⟨172, 1, 1, .stay, 184⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 172 1 (.bit false) (.stay) 184
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 172)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep172]
  rfl
⟩

private theorem rep184 : TypedSKSharedLoop.certificate.representative 184 = ⟨10989, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row184_1 : CertifiedMove := ⟨⟨184, 1, 1, .right, 197⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 184 1 (.bit false) (.right) 197
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 184)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep184]
  rfl
⟩

private theorem rep197 : TypedSKSharedLoop.certificate.representative 197 = ⟨10990, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row197_1 : CertifiedMove := ⟨⟨197, 1, 1, .left, 228⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 197 1 (.bit false) (.left) 228
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 197)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep197]
  rfl
⟩

private theorem rep228 : TypedSKSharedLoop.certificate.representative 228 = ⟨10995, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row228_1 : CertifiedMove := ⟨⟨228, 1, 1, .right, 184⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 228 1 (.bit false) (.right) 184
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 228)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep228]
  rfl
⟩

def row197_2 : CertifiedMove := ⟨⟨197, 2, 2, .left, 229⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 197 2 (.bit true) (.left) 229
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 197)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep197]
  rfl
⟩

private theorem rep229 : TypedSKSharedLoop.certificate.representative 229 = ⟨10996, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row229_1 : CertifiedMove := ⟨⟨229, 1, 2, .right, 184⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 229 1 (.bit true) (.right) 184
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 229)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep229]
  rfl
⟩

def row184_2 : CertifiedMove := ⟨⟨184, 2, 2, .right, 197⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 184 2 (.bit true) (.right) 197
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 184)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep184]
  rfl
⟩

def row228_2 : CertifiedMove := ⟨⟨228, 2, 1, .right, 184⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 228 2 (.bit false) (.right) 184
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 228)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep228]
  rfl
⟩

end Roadmap45.NormalFullContinuation
