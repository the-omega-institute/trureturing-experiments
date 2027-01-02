import ContinuationKernel

set_option autoImplicit false
set_option maxRecDepth 8192

namespace Roadmap45.NormalFullContinuation

open D5.S0.Computability.WordNetwork
open D5.S0.Rewriting
open D5.S0.Computability.BinaryMachine.ControlQuotient
open private compile_cell_move from NormalTail

private theorem rep1048 : TypedSKSharedLoop.certificate.representative 1048 = ⟨1943, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1048_1 : CertifiedMove := ⟨⟨1048, 1, 1, .stay, 1060⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1048 1 (.bit false) (.stay) 1060
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1048)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1048]
  rfl
⟩

private theorem rep1060 : TypedSKSharedLoop.certificate.representative 1060 = ⟨2409, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1060_1 : CertifiedMove := ⟨⟨1060, 1, 1, .stay, 1077⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1060 1 (.bit false) (.stay) 1077
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1060)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1060]
  rfl
⟩

private theorem rep1077 : TypedSKSharedLoop.certificate.representative 1077 = ⟨14473, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1077_1 : CertifiedMove := ⟨⟨1077, 1, 1, .right, 1093⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1077 1 (.bit false) (.right) 1093
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1077)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1077]
  rfl
⟩

private theorem rep1093 : TypedSKSharedLoop.certificate.representative 1093 = ⟨14474, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1093_3 : CertifiedMove := ⟨⟨1093, 3, 3, .left, 1140⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1093 3 (.sep) (.left) 1140
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1093)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1093]
  rfl
⟩

private theorem rep1140 : TypedSKSharedLoop.certificate.representative 1140 = ⟨14481, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1140_1 : CertifiedMove := ⟨⟨1140, 1, 3, .right, 1077⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1140 1 (.sep) (.right) 1077
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1140)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1140]
  rfl
⟩

def row1077_3 : CertifiedMove := ⟨⟨1077, 3, 3, .right, 1093⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1077 3 (.sep) (.right) 1093
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1077)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1077]
  rfl
⟩

def row1093_1 : CertifiedMove := ⟨⟨1093, 1, 1, .left, 1138⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1093 1 (.bit false) (.left) 1138
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1093)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1093]
  rfl
⟩

private theorem rep1138 : TypedSKSharedLoop.certificate.representative 1138 = ⟨14479, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1138_3 : CertifiedMove := ⟨⟨1138, 3, 1, .right, 1077⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1138 3 (.bit false) (.right) 1077
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1138)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1138]
  rfl
⟩

def row1138_1 : CertifiedMove := ⟨⟨1138, 1, 1, .right, 1077⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1138 1 (.bit false) (.right) 1077
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1138)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1138]
  rfl
⟩

def row1093_2 : CertifiedMove := ⟨⟨1093, 2, 2, .left, 1139⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1093 2 (.bit true) (.left) 1139
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1093)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1093]
  rfl
⟩

private theorem rep1139 : TypedSKSharedLoop.certificate.representative 1139 = ⟨14480, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1139_1 : CertifiedMove := ⟨⟨1139, 1, 2, .right, 1077⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1139 1 (.bit true) (.right) 1077
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1139)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1139]
  rfl
⟩

def row1077_2 : CertifiedMove := ⟨⟨1077, 2, 2, .right, 1093⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1077 2 (.bit true) (.right) 1093
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1077)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1077]
  rfl
⟩

def row1138_2 : CertifiedMove := ⟨⟨1138, 2, 1, .right, 1077⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1138 2 (.bit false) (.right) 1077
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1138)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1138]
  rfl
⟩

def row1139_2 : CertifiedMove := ⟨⟨1139, 2, 2, .right, 1077⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1139 2 (.bit true) (.right) 1077
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1139)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1139]
  rfl
⟩

def row1140_2 : CertifiedMove := ⟨⟨1140, 2, 3, .right, 1077⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1140 2 (.sep) (.right) 1077
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1140)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1140]
  rfl
⟩

def row1140_3 : CertifiedMove := ⟨⟨1140, 3, 3, .right, 1077⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1140 3 (.sep) (.right) 1077
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1140)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1140]
  rfl
⟩

def row1093_0 : CertifiedMove := ⟨⟨1093, 0, 0, .left, 1137⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1093 0 (.blank) (.left) 1137
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1093)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1093]
  rfl
⟩

private theorem rep1137 : TypedSKSharedLoop.certificate.representative 1137 = ⟨14476, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1137_3 : CertifiedMove := ⟨⟨1137, 3, 0, .stay, 1160⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1137 3 (.blank) (.stay) 1160
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1137)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1137]
  rfl
⟩

private theorem rep1160 : TypedSKSharedLoop.certificate.representative 1160 = ⟨14477, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1160_0 : CertifiedMove := ⟨⟨1160, 0, 0, .stay, 1183⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1160 0 (.blank) (.stay) 1183
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1160)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1160]
  rfl
⟩

private theorem rep1183 : TypedSKSharedLoop.certificate.representative 1183 = ⟨14482, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1183_0 : CertifiedMove := ⟨⟨1183, 0, 0, .left, 1198⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1183 0 (.blank) (.left) 1198
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1183)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1183]
  rfl
⟩

private theorem rep1198 : TypedSKSharedLoop.certificate.representative 1198 = ⟨14483, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1198_3 : CertifiedMove := ⟨⟨1198, 3, 3, .stay, 1213⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1198 3 (.sep) (.stay) 1213
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1198)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1198]
  rfl
⟩

private theorem rep1213 : TypedSKSharedLoop.certificate.representative 1213 = ⟨14484, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1213_3 : CertifiedMove := ⟨⟨1213, 3, 3, .left, 1213⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1213 3 (.sep) (.left) 1213
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1213)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1213]
  rfl
⟩

def row1213_1 : CertifiedMove := ⟨⟨1213, 1, 1, .left, 1213⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1213 1 (.bit false) (.left) 1213
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1213)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1213]
  rfl
⟩

def row1213_2 : CertifiedMove := ⟨⟨1213, 2, 2, .left, 1213⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1213 2 (.bit true) (.left) 1213
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1213)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1213]
  rfl
⟩

def row1213_0 : CertifiedMove := ⟨⟨1213, 0, 0, .right, 1227⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1213 0 (.blank) (.right) 1227
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1213)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1213]
  rfl
⟩

private theorem rep1227 : TypedSKSharedLoop.certificate.representative 1227 = ⟨14485, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1227_3 : CertifiedMove := ⟨⟨1227, 3, 3, .stay, 1241⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1227 3 (.sep) (.stay) 1241
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1227)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1227]
  rfl
⟩

private theorem rep1241 : TypedSKSharedLoop.certificate.representative 1241 = ⟨292, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1241_3 : CertifiedMove := ⟨⟨1241, 3, 3, .stay, 1258⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1241 3 (.sep) (.stay) 1258
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1241)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1241]
  rfl
⟩

private theorem rep1258 : TypedSKSharedLoop.certificate.representative 1258 = ⟨10138, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1258_3 : CertifiedMove := ⟨⟨1258, 3, 3, .right, 1273⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1258 3 (.sep) (.right) 1273
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1258)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1258]
  rfl
⟩

private theorem rep1273 : TypedSKSharedLoop.certificate.representative 1273 = ⟨10137, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1273_3 : CertifiedMove := ⟨⟨1273, 3, 3, .right, 1288⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1273 3 (.sep) (.right) 1288
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1273)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1273]
  rfl
⟩

private theorem rep1288 : TypedSKSharedLoop.certificate.representative 1288 = ⟨10136, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1288_1 : CertifiedMove := ⟨⟨1288, 1, 1, .stay, 1308⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1288 1 (.bit false) (.stay) 1308
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1288)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1288]
  rfl
⟩

private theorem rep1402 : TypedSKSharedLoop.certificate.representative 1402 = ⟨10041, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1402_1 : CertifiedMove := ⟨⟨1402, 1, 1, .stay, 1417⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1402 1 (.bit false) (.stay) 1417
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1402)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1402]
  rfl
⟩

private theorem rep686 : TypedSKSharedLoop.certificate.representative 686 = ⟨1907, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row686_3 : CertifiedMove := ⟨⟨686, 3, 3, .stay, 698⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 686 3 (.sep) (.stay) 698
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 686)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep686]
  rfl
⟩

private theorem rep698 : TypedSKSharedLoop.certificate.representative 698 = ⟨2403, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row698_3 : CertifiedMove := ⟨⟨698, 3, 3, .stay, 710⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 698 3 (.sep) (.stay) 710
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 698)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep698]
  rfl
⟩

private theorem rep710 : TypedSKSharedLoop.certificate.representative 710 = ⟨15231, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row710_3 : CertifiedMove := ⟨⟨710, 3, 3, .left, 710⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 710 3 (.sep) (.left) 710
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 710)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep710]
  rfl
⟩

def row710_0 : CertifiedMove := ⟨⟨710, 0, 0, .right, 734⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 710 0 (.blank) (.right) 734
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 710)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep710]
  rfl
⟩

private theorem rep734 : TypedSKSharedLoop.certificate.representative 734 = ⟨15232, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row734_3 : CertifiedMove := ⟨⟨734, 3, 3, .stay, 752⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 734 3 (.sep) (.stay) 752
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 734)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep734]
  rfl
⟩

private theorem rep752 : TypedSKSharedLoop.certificate.representative 752 = ⟨294, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row752_3 : CertifiedMove := ⟨⟨752, 3, 3, .stay, 764⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 752 3 (.sep) (.stay) 764
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 752)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep752]
  rfl
⟩

private theorem rep764 : TypedSKSharedLoop.certificate.representative 764 = ⟨2071, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row764_3 : CertifiedMove := ⟨⟨764, 3, 3, .right, 775⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 764 3 (.sep) (.right) 775
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 764)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep764]
  rfl
⟩

private theorem rep775 : TypedSKSharedLoop.certificate.representative 775 = ⟨2070, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row775_3 : CertifiedMove := ⟨⟨775, 3, 3, .right, 788⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 775 3 (.sep) (.right) 788
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 775)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep775]
  rfl
⟩

private theorem rep788 : TypedSKSharedLoop.certificate.representative 788 = ⟨2069, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row788_2 : CertifiedMove := ⟨⟨788, 2, 2, .stay, 799⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 788 2 (.bit true) (.stay) 799
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 788)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep788]
  rfl
⟩

private theorem rep799 : TypedSKSharedLoop.certificate.representative 799 = ⟨2430, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row799_2 : CertifiedMove := ⟨⟨799, 2, 2, .stay, 813⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 799 2 (.bit true) (.stay) 813
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 799)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep799]
  rfl
⟩

private theorem rep813 : TypedSKSharedLoop.certificate.representative 813 = ⟨14525, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row813_2 : CertifiedMove := ⟨⟨813, 2, 2, .right, 826⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 813 2 (.bit true) (.right) 826
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 813)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep813]
  rfl
⟩

private theorem rep826 : TypedSKSharedLoop.certificate.representative 826 = ⟨14526, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row826_2 : CertifiedMove := ⟨⟨826, 2, 2, .left, 844⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 826 2 (.bit true) (.left) 844
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 826)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep826]
  rfl
⟩

private theorem rep844 : TypedSKSharedLoop.certificate.representative 844 = ⟨14532, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row844_2 : CertifiedMove := ⟨⟨844, 2, 2, .right, 813⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 844 2 (.bit true) (.right) 813
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 844)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep844]
  rfl
⟩

def row826_1 : CertifiedMove := ⟨⟨826, 1, 1, .left, 843⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 826 1 (.bit false) (.left) 843
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 826)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep826]
  rfl
⟩

private theorem rep843 : TypedSKSharedLoop.certificate.representative 843 = ⟨14531, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row843_2 : CertifiedMove := ⟨⟨843, 2, 1, .right, 813⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 843 2 (.bit false) (.right) 813
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 843)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep843]
  rfl
⟩

def row813_1 : CertifiedMove := ⟨⟨813, 1, 1, .right, 826⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 813 1 (.bit false) (.right) 826
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 813)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep813]
  rfl
⟩

def row843_1 : CertifiedMove := ⟨⟨843, 1, 1, .right, 813⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 843 1 (.bit false) (.right) 813
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 843)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep843]
  rfl
⟩

def row844_1 : CertifiedMove := ⟨⟨844, 1, 2, .right, 813⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 844 1 (.bit true) (.right) 813
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 844)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep844]
  rfl
⟩

def row826_3 : CertifiedMove := ⟨⟨826, 3, 3, .left, 845⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 826 3 (.sep) (.left) 845
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 826)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep826]
  rfl
⟩

private theorem rep845 : TypedSKSharedLoop.certificate.representative 845 = ⟨14533, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row845_2 : CertifiedMove := ⟨⟨845, 2, 3, .right, 813⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 845 2 (.sep) (.right) 813
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 845)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep845]
  rfl
⟩

def row813_3 : CertifiedMove := ⟨⟨813, 3, 3, .right, 826⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 813 3 (.sep) (.right) 826
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 813)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep813]
  rfl
⟩

def row845_3 : CertifiedMove := ⟨⟨845, 3, 3, .right, 813⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 845 3 (.sep) (.right) 813
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 845)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep845]
  rfl
⟩

def row843_3 : CertifiedMove := ⟨⟨843, 3, 1, .right, 813⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 843 3 (.bit false) (.right) 813
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 843)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep843]
  rfl
⟩

def row845_1 : CertifiedMove := ⟨⟨845, 1, 3, .right, 813⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 845 1 (.sep) (.right) 813
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 845)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep845]
  rfl
⟩

def row826_0 : CertifiedMove := ⟨⟨826, 0, 0, .left, 842⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 826 0 (.blank) (.left) 842
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 826)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep826]
  rfl
⟩

private theorem rep842 : TypedSKSharedLoop.certificate.representative 842 = ⟨14528, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row842_3 : CertifiedMove := ⟨⟨842, 3, 0, .stay, 857⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 842 3 (.blank) (.stay) 857
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 842)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep842]
  rfl
⟩

private theorem rep857 : TypedSKSharedLoop.certificate.representative 857 = ⟨14529, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row857_0 : CertifiedMove := ⟨⟨857, 0, 0, .stay, 869⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 857 0 (.blank) (.stay) 869
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 857)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep857]
  rfl
⟩

private theorem rep869 : TypedSKSharedLoop.certificate.representative 869 = ⟨14534, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row869_0 : CertifiedMove := ⟨⟨869, 0, 0, .left, 889⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 869 0 (.blank) (.left) 889
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 869)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep869]
  rfl
⟩

private theorem rep889 : TypedSKSharedLoop.certificate.representative 889 = ⟨14535, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row889_3 : CertifiedMove := ⟨⟨889, 3, 3, .stay, 906⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 889 3 (.sep) (.stay) 906
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 889)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep889]
  rfl
⟩

private theorem rep906 : TypedSKSharedLoop.certificate.representative 906 = ⟨14536, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row906_3 : CertifiedMove := ⟨⟨906, 3, 3, .left, 906⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 906 3 (.sep) (.left) 906
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 906)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep906]
  rfl
⟩

def row906_1 : CertifiedMove := ⟨⟨906, 1, 1, .left, 906⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 906 1 (.bit false) (.left) 906
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 906)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep906]
  rfl
⟩

def row906_2 : CertifiedMove := ⟨⟨906, 2, 2, .left, 906⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 906 2 (.bit true) (.left) 906
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 906)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep906]
  rfl
⟩

def row906_0 : CertifiedMove := ⟨⟨906, 0, 0, .right, 932⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 906 0 (.blank) (.right) 932
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 906)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep906]
  rfl
⟩

private theorem rep932 : TypedSKSharedLoop.certificate.representative 932 = ⟨14537, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row932_3 : CertifiedMove := ⟨⟨932, 3, 3, .stay, 946⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 932 3 (.sep) (.stay) 946
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 932)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep932]
  rfl
⟩

private theorem rep946 : TypedSKSharedLoop.certificate.representative 946 = ⟨296, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row946_3 : CertifiedMove := ⟨⟨946, 3, 3, .stay, 960⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 946 3 (.sep) (.stay) 960
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 946)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep946]
  rfl
⟩

private theorem rep960 : TypedSKSharedLoop.certificate.representative 960 = ⟨10395, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row960_3 : CertifiedMove := ⟨⟨960, 3, 3, .right, 974⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 960 3 (.sep) (.right) 974
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 960)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep960]
  rfl
⟩

private theorem rep974 : TypedSKSharedLoop.certificate.representative 974 = ⟨10394, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row974_3 : CertifiedMove := ⟨⟨974, 3, 3, .right, 994⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 974 3 (.sep) (.right) 994
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 974)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep974]
  rfl
⟩

private theorem rep994 : TypedSKSharedLoop.certificate.representative 994 = ⟨10393, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row994_2 : CertifiedMove := ⟨⟨994, 2, 2, .right, 994⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 994 2 (.bit true) (.right) 994
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 994)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep994]
  rfl
⟩

def row994_1 : CertifiedMove := ⟨⟨994, 1, 1, .right, 994⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 994 1 (.bit false) (.right) 994
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 994)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep994]
  rfl
⟩

def row994_3 : CertifiedMove := ⟨⟨994, 3, 3, .right, 1008⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 994 3 (.sep) (.right) 1008
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 994)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep994]
  rfl
⟩

private theorem rep1008 : TypedSKSharedLoop.certificate.representative 1008 = ⟨10392, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1008_3 : CertifiedMove := ⟨⟨1008, 3, 3, .stay, 1022⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1008 3 (.sep) (.stay) 1022
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1008)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1008]
  rfl
⟩

private theorem rep1022 : TypedSKSharedLoop.certificate.representative 1022 = ⟨10400, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1022_3 : CertifiedMove := ⟨⟨1022, 3, 2, .right, 1036⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1022 3 (.bit true) (.right) 1036
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1022)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1022]
  rfl
⟩

private theorem rep1036 : TypedSKSharedLoop.certificate.representative 1036 = ⟨10388, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1036_1 : CertifiedMove := ⟨⟨1036, 1, 3, .right, 1021⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1036 1 (.sep) (.right) 1021
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1036)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1036]
  rfl
⟩

private theorem rep1021 : TypedSKSharedLoop.certificate.representative 1021 = ⟨10386, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1021_3 : CertifiedMove := ⟨⟨1021, 3, 1, .right, 1036⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1021 3 (.bit false) (.right) 1036
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1021)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1021]
  rfl
⟩

def row1036_3 : CertifiedMove := ⟨⟨1036, 3, 3, .right, 1036⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1036 3 (.sep) (.right) 1036
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1036)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1036]
  rfl
⟩

def row1036_0 : CertifiedMove := ⟨⟨1036, 0, 3, .stay, 1035⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1036 0 (.sep) (.stay) 1035
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1036)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1036]
  rfl
⟩

private theorem rep1035 : TypedSKSharedLoop.certificate.representative 1035 = ⟨10389, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1035_3 : CertifiedMove := ⟨⟨1035, 3, 3, .stay, 710⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1035 3 (.sep) (.stay) 710
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1035)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1035]
  rfl
⟩

def row710_1 : CertifiedMove := ⟨⟨710, 1, 1, .left, 710⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 710 1 (.bit false) (.left) 710
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 710)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep710]
  rfl
⟩

def row710_2 : CertifiedMove := ⟨⟨710, 2, 2, .left, 710⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 710 2 (.bit true) (.left) 710
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 710)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep710]
  rfl
⟩

end Roadmap45.NormalFullContinuation
