import ContinuationKernel

set_option autoImplicit false
set_option maxRecDepth 8192

namespace Roadmap45.NormalFullContinuation

open D5.S0.Computability.WordNetwork
open D5.S0.Rewriting
open D5.S0.Computability.BinaryMachine.ControlQuotient
open private compile_cell_move from NormalTail

private theorem rep788 : TypedSKSharedLoop.certificate.representative 788 = ⟨2069, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row788_3 : CertifiedMove := ⟨⟨788, 3, 3, .stay, 799⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 788 3 (.sep) (.stay) 799
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 788)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep788]
  rfl
⟩

private theorem rep799 : TypedSKSharedLoop.certificate.representative 799 = ⟨2430, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row799_3 : CertifiedMove := ⟨⟨799, 3, 3, .stay, 814⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 799 3 (.sep) (.stay) 814
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 799)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep799]
  rfl
⟩

private theorem rep814 : TypedSKSharedLoop.certificate.representative 814 = ⟨15237, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row814_3 : CertifiedMove := ⟨⟨814, 3, 3, .left, 814⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 814 3 (.sep) (.left) 814
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 814)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep814]
  rfl
⟩

def row814_0 : CertifiedMove := ⟨⟨814, 0, 0, .right, 827⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 814 0 (.blank) (.right) 827
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 814)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep814]
  rfl
⟩

private theorem rep827 : TypedSKSharedLoop.certificate.representative 827 = ⟨15238, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row827_3 : CertifiedMove := ⟨⟨827, 3, 3, .stay, 846⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 827 3 (.sep) (.stay) 846
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 827)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep827]
  rfl
⟩

private theorem rep846 : TypedSKSharedLoop.certificate.representative 846 = ⟨297, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row846_3 : CertifiedMove := ⟨⟨846, 3, 3, .stay, 858⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 846 3 (.sep) (.stay) 858
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 846)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep846]
  rfl
⟩

private theorem rep858 : TypedSKSharedLoop.certificate.representative 858 = ⟨2090, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row858_3 : CertifiedMove := ⟨⟨858, 3, 3, .right, 870⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 858 3 (.sep) (.right) 870
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 858)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep858]
  rfl
⟩

private theorem rep870 : TypedSKSharedLoop.certificate.representative 870 = ⟨2089, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row870_3 : CertifiedMove := ⟨⟨870, 3, 3, .right, 890⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 870 3 (.sep) (.right) 890
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 870)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep870]
  rfl
⟩

private theorem rep890 : TypedSKSharedLoop.certificate.representative 890 = ⟨2088, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row890_3 : CertifiedMove := ⟨⟨890, 3, 3, .right, 907⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 890 3 (.sep) (.right) 907
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 890)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep890]
  rfl
⟩

private theorem rep907 : TypedSKSharedLoop.certificate.representative 907 = ⟨2087, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row907_2 : CertifiedMove := ⟨⟨907, 2, 2, .stay, 933⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 907 2 (.bit true) (.stay) 933
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 907)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep907]
  rfl
⟩

private theorem rep933 : TypedSKSharedLoop.certificate.representative 933 = ⟨2433, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row933_2 : CertifiedMove := ⟨⟨933, 2, 2, .stay, 948⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 933 2 (.bit true) (.stay) 948
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 933)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep933]
  rfl
⟩

private theorem rep948 : TypedSKSharedLoop.certificate.representative 948 = ⟨14564, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row948_2 : CertifiedMove := ⟨⟨948, 2, 2, .right, 962⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 948 2 (.bit true) (.right) 962
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 948)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep948]
  rfl
⟩

private theorem rep962 : TypedSKSharedLoop.certificate.representative 962 = ⟨14565, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row962_1 : CertifiedMove := ⟨⟨962, 1, 1, .left, 980⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 962 1 (.bit false) (.left) 980
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 962)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep962]
  rfl
⟩

private theorem rep980 : TypedSKSharedLoop.certificate.representative 980 = ⟨14570, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row980_2 : CertifiedMove := ⟨⟨980, 2, 1, .right, 948⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 980 2 (.bit false) (.right) 948
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 980)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep980]
  rfl
⟩

def row948_1 : CertifiedMove := ⟨⟨948, 1, 1, .right, 962⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 948 1 (.bit false) (.right) 962
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 948)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep948]
  rfl
⟩

def row962_2 : CertifiedMove := ⟨⟨962, 2, 2, .left, 981⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 962 2 (.bit true) (.left) 981
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 962)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep962]
  rfl
⟩

private theorem rep981 : TypedSKSharedLoop.certificate.representative 981 = ⟨14571, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row981_1 : CertifiedMove := ⟨⟨981, 1, 2, .right, 948⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 981 1 (.bit true) (.right) 948
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 981)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep981]
  rfl
⟩

def row980_1 : CertifiedMove := ⟨⟨980, 1, 1, .right, 948⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 980 1 (.bit false) (.right) 948
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 980)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep980]
  rfl
⟩

def row981_2 : CertifiedMove := ⟨⟨981, 2, 2, .right, 948⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 981 2 (.bit true) (.right) 948
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 981)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep981]
  rfl
⟩

def row962_3 : CertifiedMove := ⟨⟨962, 3, 3, .left, 982⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 962 3 (.sep) (.left) 982
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 962)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep962]
  rfl
⟩

private theorem rep982 : TypedSKSharedLoop.certificate.representative 982 = ⟨14572, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row982_2 : CertifiedMove := ⟨⟨982, 2, 3, .right, 948⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 982 2 (.sep) (.right) 948
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 982)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep982]
  rfl
⟩

def row948_3 : CertifiedMove := ⟨⟨948, 3, 3, .right, 962⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 948 3 (.sep) (.right) 962
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 948)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep948]
  rfl
⟩

def row980_3 : CertifiedMove := ⟨⟨980, 3, 1, .right, 948⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 980 3 (.bit false) (.right) 948
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 980)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep980]
  rfl
⟩

def row982_1 : CertifiedMove := ⟨⟨982, 1, 3, .right, 948⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 982 1 (.sep) (.right) 948
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 982)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep982]
  rfl
⟩

def row982_3 : CertifiedMove := ⟨⟨982, 3, 3, .right, 948⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 982 3 (.sep) (.right) 948
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 982)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep982]
  rfl
⟩

def row962_0 : CertifiedMove := ⟨⟨962, 0, 0, .left, 979⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 962 0 (.blank) (.left) 979
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 962)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep962]
  rfl
⟩

private theorem rep979 : TypedSKSharedLoop.certificate.representative 979 = ⟨14567, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row979_3 : CertifiedMove := ⟨⟨979, 3, 0, .stay, 996⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 979 3 (.blank) (.stay) 996
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 979)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep979]
  rfl
⟩

private theorem rep996 : TypedSKSharedLoop.certificate.representative 996 = ⟨14568, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row996_0 : CertifiedMove := ⟨⟨996, 0, 0, .stay, 1010⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 996 0 (.blank) (.stay) 1010
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 996)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep996]
  rfl
⟩

private theorem rep1010 : TypedSKSharedLoop.certificate.representative 1010 = ⟨14573, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1010_0 : CertifiedMove := ⟨⟨1010, 0, 0, .left, 1024⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1010 0 (.blank) (.left) 1024
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1010)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1010]
  rfl
⟩

private theorem rep1024 : TypedSKSharedLoop.certificate.representative 1024 = ⟨14574, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1024_3 : CertifiedMove := ⟨⟨1024, 3, 3, .stay, 1038⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1024 3 (.sep) (.stay) 1038
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1024)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1024]
  rfl
⟩

private theorem rep1038 : TypedSKSharedLoop.certificate.representative 1038 = ⟨14575, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1038_3 : CertifiedMove := ⟨⟨1038, 3, 3, .left, 1038⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1038 3 (.sep) (.left) 1038
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1038)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1038]
  rfl
⟩

def row1038_1 : CertifiedMove := ⟨⟨1038, 1, 1, .left, 1038⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1038 1 (.bit false) (.left) 1038
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1038)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1038]
  rfl
⟩

def row1038_2 : CertifiedMove := ⟨⟨1038, 2, 2, .left, 1038⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1038 2 (.bit true) (.left) 1038
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1038)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1038]
  rfl
⟩

def row1038_0 : CertifiedMove := ⟨⟨1038, 0, 0, .right, 1050⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1038 0 (.blank) (.right) 1050
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1038)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1038]
  rfl
⟩

private theorem rep1050 : TypedSKSharedLoop.certificate.representative 1050 = ⟨14576, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1050_3 : CertifiedMove := ⟨⟨1050, 3, 3, .stay, 1062⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1050 3 (.sep) (.stay) 1062
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1050)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1050]
  rfl
⟩

private theorem rep1062 : TypedSKSharedLoop.certificate.representative 1062 = ⟨299, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1062_3 : CertifiedMove := ⟨⟨1062, 3, 3, .stay, 1080⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1062 3 (.sep) (.stay) 1080
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1062)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1062]
  rfl
⟩

private theorem rep1080 : TypedSKSharedLoop.certificate.representative 1080 = ⟨10474, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1080_3 : CertifiedMove := ⟨⟨1080, 3, 3, .right, 1096⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1080 3 (.sep) (.right) 1096
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1080)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1080]
  rfl
⟩

private theorem rep1096 : TypedSKSharedLoop.certificate.representative 1096 = ⟨10473, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1096_3 : CertifiedMove := ⟨⟨1096, 3, 3, .stay, 1146⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1096 3 (.sep) (.stay) 1146
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1096)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1096]
  rfl
⟩

private theorem rep1146 : TypedSKSharedLoop.certificate.representative 1146 = ⟨10481, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1146_3 : CertifiedMove := ⟨⟨1146, 3, 2, .right, 1163⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1146 3 (.bit true) (.right) 1163
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1146)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1146]
  rfl
⟩

private theorem rep1163 : TypedSKSharedLoop.certificate.representative 1163 = ⟨10469, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1163_3 : CertifiedMove := ⟨⟨1163, 3, 3, .right, 1163⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1163 3 (.sep) (.right) 1163
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1163)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1163]
  rfl
⟩

def row1163_1 : CertifiedMove := ⟨⟨1163, 1, 3, .right, 1145⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1163 1 (.sep) (.right) 1145
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1163)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1163]
  rfl
⟩

private theorem rep1145 : TypedSKSharedLoop.certificate.representative 1145 = ⟨10467, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1145_2 : CertifiedMove := ⟨⟨1145, 2, 1, .right, 1146⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1145 2 (.bit false) (.right) 1146
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1145)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1145]
  rfl
⟩

def row1146_1 : CertifiedMove := ⟨⟨1146, 1, 2, .right, 1145⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1146 1 (.bit true) (.right) 1145
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1146)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1146]
  rfl
⟩

def row1145_1 : CertifiedMove := ⟨⟨1145, 1, 1, .right, 1145⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1145 1 (.bit false) (.right) 1145
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1145)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1145]
  rfl
⟩

def row1146_2 : CertifiedMove := ⟨⟨1146, 2, 2, .right, 1146⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1146 2 (.bit true) (.right) 1146
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1146)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1146]
  rfl
⟩

def row1145_3 : CertifiedMove := ⟨⟨1145, 3, 1, .right, 1163⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1145 3 (.bit false) (.right) 1163
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1145)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1145]
  rfl
⟩

def row1163_0 : CertifiedMove := ⟨⟨1163, 0, 3, .stay, 1162⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1163 0 (.sep) (.stay) 1162
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1163)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1163]
  rfl
⟩

private theorem rep1162 : TypedSKSharedLoop.certificate.representative 1162 = ⟨10470, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1162_3 : CertifiedMove := ⟨⟨1162, 3, 3, .stay, 814⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1162 3 (.sep) (.stay) 814
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1162)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1162]
  rfl
⟩

def row814_1 : CertifiedMove := ⟨⟨814, 1, 1, .left, 814⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 814 1 (.bit false) (.left) 814
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 814)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep814]
  rfl
⟩

def row814_2 : CertifiedMove := ⟨⟨814, 2, 2, .left, 814⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 814 2 (.bit true) (.left) 814
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 814)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep814]
  rfl
⟩

def row870_2 : CertifiedMove := ⟨⟨870, 2, 2, .right, 870⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 870 2 (.bit true) (.right) 870
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 870)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep870]
  rfl
⟩

def row907_1 : CertifiedMove := ⟨⟨907, 1, 1, .stay, 933⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 907 1 (.bit false) (.stay) 933
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 907)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep907]
  rfl
⟩

def row933_1 : CertifiedMove := ⟨⟨933, 1, 1, .stay, 947⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 933 1 (.bit false) (.stay) 947
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 933)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep933]
  rfl
⟩

private theorem rep947 : TypedSKSharedLoop.certificate.representative 947 = ⟨14551, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row947_1 : CertifiedMove := ⟨⟨947, 1, 1, .right, 961⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 947 1 (.bit false) (.right) 961
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 947)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep947]
  rfl
⟩

private theorem rep961 : TypedSKSharedLoop.certificate.representative 961 = ⟨14552, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row961_2 : CertifiedMove := ⟨⟨961, 2, 2, .left, 977⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 961 2 (.bit true) (.left) 977
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 961)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep961]
  rfl
⟩

private theorem rep977 : TypedSKSharedLoop.certificate.representative 977 = ⟨14558, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row977_1 : CertifiedMove := ⟨⟨977, 1, 2, .right, 947⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 977 1 (.bit true) (.right) 947
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 977)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep977]
  rfl
⟩

def row947_2 : CertifiedMove := ⟨⟨947, 2, 2, .right, 961⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 947 2 (.bit true) (.right) 961
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 947)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep947]
  rfl
⟩

def row961_1 : CertifiedMove := ⟨⟨961, 1, 1, .left, 976⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 961 1 (.bit false) (.left) 976
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 961)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep961]
  rfl
⟩

private theorem rep976 : TypedSKSharedLoop.certificate.representative 976 = ⟨14557, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row976_2 : CertifiedMove := ⟨⟨976, 2, 1, .right, 947⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 976 2 (.bit false) (.right) 947
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 976)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep976]
  rfl
⟩

def row976_1 : CertifiedMove := ⟨⟨976, 1, 1, .right, 947⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 976 1 (.bit false) (.right) 947
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 976)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep976]
  rfl
⟩

def row977_2 : CertifiedMove := ⟨⟨977, 2, 2, .right, 947⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 977 2 (.bit true) (.right) 947
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 977)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep977]
  rfl
⟩

def row961_3 : CertifiedMove := ⟨⟨961, 3, 3, .left, 978⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 961 3 (.sep) (.left) 978
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 961)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep961]
  rfl
⟩

private theorem rep978 : TypedSKSharedLoop.certificate.representative 978 = ⟨14559, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row978_2 : CertifiedMove := ⟨⟨978, 2, 3, .right, 947⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 978 2 (.sep) (.right) 947
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 978)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep978]
  rfl
⟩

def row947_3 : CertifiedMove := ⟨⟨947, 3, 3, .right, 961⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 947 3 (.sep) (.right) 961
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 947)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep947]
  rfl
⟩

def row976_3 : CertifiedMove := ⟨⟨976, 3, 1, .right, 947⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 976 3 (.bit false) (.right) 947
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 976)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep976]
  rfl
⟩

def row978_1 : CertifiedMove := ⟨⟨978, 1, 3, .right, 947⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 978 1 (.sep) (.right) 947
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 978)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep978]
  rfl
⟩

def row978_3 : CertifiedMove := ⟨⟨978, 3, 3, .right, 947⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 978 3 (.sep) (.right) 947
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 978)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep978]
  rfl
⟩

def row961_0 : CertifiedMove := ⟨⟨961, 0, 0, .left, 975⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 961 0 (.blank) (.left) 975
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 961)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep961]
  rfl
⟩

private theorem rep975 : TypedSKSharedLoop.certificate.representative 975 = ⟨14554, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row975_3 : CertifiedMove := ⟨⟨975, 3, 0, .stay, 995⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 975 3 (.blank) (.stay) 995
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 975)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep975]
  rfl
⟩

private theorem rep995 : TypedSKSharedLoop.certificate.representative 995 = ⟨14555, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row995_0 : CertifiedMove := ⟨⟨995, 0, 0, .stay, 1009⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 995 0 (.blank) (.stay) 1009
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 995)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep995]
  rfl
⟩

private theorem rep1009 : TypedSKSharedLoop.certificate.representative 1009 = ⟨14560, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1009_0 : CertifiedMove := ⟨⟨1009, 0, 0, .left, 1023⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1009 0 (.blank) (.left) 1023
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1009)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1009]
  rfl
⟩

private theorem rep1023 : TypedSKSharedLoop.certificate.representative 1023 = ⟨14561, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1023_3 : CertifiedMove := ⟨⟨1023, 3, 3, .stay, 1037⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1023 3 (.sep) (.stay) 1037
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1023)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1023]
  rfl
⟩

private theorem rep1037 : TypedSKSharedLoop.certificate.representative 1037 = ⟨14562, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1037_3 : CertifiedMove := ⟨⟨1037, 3, 3, .left, 1037⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1037 3 (.sep) (.left) 1037
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1037)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1037]
  rfl
⟩

def row1037_1 : CertifiedMove := ⟨⟨1037, 1, 1, .left, 1037⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1037 1 (.bit false) (.left) 1037
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1037)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1037]
  rfl
⟩

def row1037_2 : CertifiedMove := ⟨⟨1037, 2, 2, .left, 1037⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1037 2 (.bit true) (.left) 1037
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1037)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1037]
  rfl
⟩

def row1037_0 : CertifiedMove := ⟨⟨1037, 0, 0, .right, 1049⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1037 0 (.blank) (.right) 1049
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1037)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1037]
  rfl
⟩

private theorem rep1049 : TypedSKSharedLoop.certificate.representative 1049 = ⟨14563, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1049_3 : CertifiedMove := ⟨⟨1049, 3, 3, .stay, 1061⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1049 3 (.sep) (.stay) 1061
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1049)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1049]
  rfl
⟩

private theorem rep1061 : TypedSKSharedLoop.certificate.representative 1061 = ⟨298, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1061_3 : CertifiedMove := ⟨⟨1061, 3, 3, .stay, 1079⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1061 3 (.sep) (.stay) 1079
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1061)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1061]
  rfl
⟩

private theorem rep1079 : TypedSKSharedLoop.certificate.representative 1079 = ⟨10461, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1079_3 : CertifiedMove := ⟨⟨1079, 3, 3, .right, 1095⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1079 3 (.sep) (.right) 1095
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1079)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1079]
  rfl
⟩

private theorem rep1095 : TypedSKSharedLoop.certificate.representative 1095 = ⟨10460, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1095_2 : CertifiedMove := ⟨⟨1095, 2, 2, .stay, 1145⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1095 2 (.bit true) (.stay) 1145
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1095)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1095]
  rfl
⟩

def row1163_2 : CertifiedMove := ⟨⟨1163, 2, 3, .right, 1146⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1163 2 (.sep) (.right) 1146
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1163)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1163]
  rfl
⟩

def row870_1 : CertifiedMove := ⟨⟨870, 1, 1, .right, 870⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 870 1 (.bit false) (.right) 870
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 870)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep870]
  rfl
⟩

def row1096_1 : CertifiedMove := ⟨⟨1096, 1, 1, .stay, 1146⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1096 1 (.bit false) (.stay) 1146
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1096)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1096]
  rfl
⟩

def row1095_1 : CertifiedMove := ⟨⟨1095, 1, 1, .stay, 1145⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1095 1 (.bit false) (.stay) 1145
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1095)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1095]
  rfl
⟩

end Roadmap45.NormalFullContinuation
