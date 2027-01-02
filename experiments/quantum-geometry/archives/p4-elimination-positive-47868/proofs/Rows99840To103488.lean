import ContinuationKernel

set_option autoImplicit false
set_option maxRecDepth 8192

namespace Roadmap45.NormalFullContinuation

open D5.S0.Computability.WordNetwork
open D5.S0.Rewriting
open D5.S0.Computability.BinaryMachine.ControlQuotient
open private compile_cell_move from NormalTail

private theorem rep907 : TypedSKSharedLoop.certificate.representative 907 = ⟨2087, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row907_3 : CertifiedMove := ⟨⟨907, 3, 3, .stay, 933⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 907 3 (.sep) (.stay) 933
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 907)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep907]
  rfl
⟩

private theorem rep933 : TypedSKSharedLoop.certificate.representative 933 = ⟨2433, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row933_3 : CertifiedMove := ⟨⟨933, 3, 3, .stay, 949⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 933 3 (.sep) (.stay) 949
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 933)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep933]
  rfl
⟩

private theorem rep949 : TypedSKSharedLoop.certificate.representative 949 = ⟨15243, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row949_3 : CertifiedMove := ⟨⟨949, 3, 3, .left, 949⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 949 3 (.sep) (.left) 949
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 949)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep949]
  rfl
⟩

def row949_2 : CertifiedMove := ⟨⟨949, 2, 2, .left, 949⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 949 2 (.bit true) (.left) 949
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 949)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep949]
  rfl
⟩

def row949_1 : CertifiedMove := ⟨⟨949, 1, 1, .left, 949⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 949 1 (.bit false) (.left) 949
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 949)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep949]
  rfl
⟩

def row949_0 : CertifiedMove := ⟨⟨949, 0, 0, .right, 963⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 949 0 (.blank) (.right) 963
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 949)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep949]
  rfl
⟩

private theorem rep963 : TypedSKSharedLoop.certificate.representative 963 = ⟨15244, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row963_3 : CertifiedMove := ⟨⟨963, 3, 3, .stay, 983⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 963 3 (.sep) (.stay) 983
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 963)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep963]
  rfl
⟩

private theorem rep983 : TypedSKSharedLoop.certificate.representative 983 = ⟨300, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row983_3 : CertifiedMove := ⟨⟨983, 3, 3, .stay, 997⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 983 3 (.sep) (.stay) 997
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 983)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep983]
  rfl
⟩

private theorem rep997 : TypedSKSharedLoop.certificate.representative 997 = ⟨302, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row997_3 : CertifiedMove := ⟨⟨997, 3, 3, .stay, 1011⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 997 3 (.sep) (.stay) 1011
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 997)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep997]
  rfl
⟩

private theorem rep1011 : TypedSKSharedLoop.certificate.representative 1011 = ⟨2121, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1011_3 : CertifiedMove := ⟨⟨1011, 3, 3, .right, 1025⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1011 3 (.sep) (.right) 1025
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1011)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1011]
  rfl
⟩

private theorem rep1025 : TypedSKSharedLoop.certificate.representative 1025 = ⟨2120, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1025_2 : CertifiedMove := ⟨⟨1025, 2, 2, .right, 1025⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1025 2 (.bit true) (.right) 1025
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1025)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1025]
  rfl
⟩

def row1025_1 : CertifiedMove := ⟨⟨1025, 1, 1, .right, 1025⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1025 1 (.bit false) (.right) 1025
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1025)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1025]
  rfl
⟩

def row1025_3 : CertifiedMove := ⟨⟨1025, 3, 3, .right, 1039⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1025 3 (.sep) (.right) 1039
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1025)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1025]
  rfl
⟩

private theorem rep1039 : TypedSKSharedLoop.certificate.representative 1039 = ⟨2119, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1039_3 : CertifiedMove := ⟨⟨1039, 3, 3, .right, 1051⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1039 3 (.sep) (.right) 1051
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1039)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1039]
  rfl
⟩

private theorem rep1051 : TypedSKSharedLoop.certificate.representative 1051 = ⟨2118, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1051_3 : CertifiedMove := ⟨⟨1051, 3, 3, .right, 1063⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1051 3 (.sep) (.right) 1063
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1051)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1051]
  rfl
⟩

private theorem rep1063 : TypedSKSharedLoop.certificate.representative 1063 = ⟨2117, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1063_1 : CertifiedMove := ⟨⟨1063, 1, 1, .stay, 1081⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1063 1 (.bit false) (.stay) 1081
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1063)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1063]
  rfl
⟩

private theorem rep1081 : TypedSKSharedLoop.certificate.representative 1081 = ⟨2438, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1081_1 : CertifiedMove := ⟨⟨1081, 1, 1, .stay, 1097⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1081 1 (.bit false) (.stay) 1097
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1081)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1081]
  rfl
⟩

private theorem rep1097 : TypedSKSharedLoop.certificate.representative 1097 = ⟨14616, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1097_1 : CertifiedMove := ⟨⟨1097, 1, 1, .right, 1147⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1097 1 (.bit false) (.right) 1147
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1097)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1097]
  rfl
⟩

private theorem rep1147 : TypedSKSharedLoop.certificate.representative 1147 = ⟨14617, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1147_3 : CertifiedMove := ⟨⟨1147, 3, 3, .left, 1167⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1147 3 (.sep) (.left) 1167
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1147)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1147]
  rfl
⟩

private theorem rep1167 : TypedSKSharedLoop.certificate.representative 1167 = ⟨14624, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1167_1 : CertifiedMove := ⟨⟨1167, 1, 3, .right, 1097⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1167 1 (.sep) (.right) 1097
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1167)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1167]
  rfl
⟩

def row1097_3 : CertifiedMove := ⟨⟨1097, 3, 3, .right, 1147⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1097 3 (.sep) (.right) 1147
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1097)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1097]
  rfl
⟩

def row1167_3 : CertifiedMove := ⟨⟨1167, 3, 3, .right, 1097⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1167 3 (.sep) (.right) 1097
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1167)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1167]
  rfl
⟩

def row1147_0 : CertifiedMove := ⟨⟨1147, 0, 0, .left, 1164⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1147 0 (.blank) (.left) 1164
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1147)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1147]
  rfl
⟩

private theorem rep1164 : TypedSKSharedLoop.certificate.representative 1164 = ⟨14619, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1164_3 : CertifiedMove := ⟨⟨1164, 3, 0, .stay, 1185⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1164 3 (.blank) (.stay) 1185
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1164)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1164]
  rfl
⟩

private theorem rep1185 : TypedSKSharedLoop.certificate.representative 1185 = ⟨14620, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1185_0 : CertifiedMove := ⟨⟨1185, 0, 0, .stay, 1200⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1185 0 (.blank) (.stay) 1200
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1185)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1185]
  rfl
⟩

private theorem rep1200 : TypedSKSharedLoop.certificate.representative 1200 = ⟨14625, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1200_0 : CertifiedMove := ⟨⟨1200, 0, 0, .left, 1215⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1200 0 (.blank) (.left) 1215
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1200)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1200]
  rfl
⟩

private theorem rep1215 : TypedSKSharedLoop.certificate.representative 1215 = ⟨14626, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1215_3 : CertifiedMove := ⟨⟨1215, 3, 3, .stay, 1229⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1215 3 (.sep) (.stay) 1229
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1215)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1215]
  rfl
⟩

private theorem rep1229 : TypedSKSharedLoop.certificate.representative 1229 = ⟨14627, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1229_3 : CertifiedMove := ⟨⟨1229, 3, 3, .left, 1229⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1229 3 (.sep) (.left) 1229
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1229)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1229]
  rfl
⟩

def row1229_2 : CertifiedMove := ⟨⟨1229, 2, 2, .left, 1229⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1229 2 (.bit true) (.left) 1229
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1229)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1229]
  rfl
⟩

def row1229_1 : CertifiedMove := ⟨⟨1229, 1, 1, .left, 1229⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1229 1 (.bit false) (.left) 1229
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1229)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1229]
  rfl
⟩

end Roadmap45.NormalFullContinuation
