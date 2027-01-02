import ContinuationKernel

set_option autoImplicit false
set_option maxRecDepth 8192

namespace Roadmap45.NormalFullContinuation

open D5.S0.Computability.WordNetwork
open D5.S0.Rewriting
open D5.S0.Computability.BinaryMachine.ControlQuotient
open private compile_cell_move from NormalTail

private theorem rep844 : TypedSKSharedLoop.certificate.representative 844 = ⟨14532, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row844_3 : CertifiedMove := ⟨⟨844, 3, 2, .right, 813⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 844 3 (.bit true) (.right) 813
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 844)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep844]
  rfl
⟩

private theorem rep1008 : TypedSKSharedLoop.certificate.representative 1008 = ⟨10392, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1008_2 : CertifiedMove := ⟨⟨1008, 2, 2, .stay, 1022⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1008 2 (.bit true) (.stay) 1022
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1008)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1008]
  rfl
⟩

private theorem rep1022 : TypedSKSharedLoop.certificate.representative 1022 = ⟨10400, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1022_2 : CertifiedMove := ⟨⟨1022, 2, 2, .right, 1022⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1022 2 (.bit true) (.right) 1022
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1022)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1022]
  rfl
⟩

private theorem rep788 : TypedSKSharedLoop.certificate.representative 788 = ⟨2069, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row788_1 : CertifiedMove := ⟨⟨788, 1, 1, .stay, 799⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 788 1 (.bit false) (.stay) 799
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 788)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep788]
  rfl
⟩

private theorem rep799 : TypedSKSharedLoop.certificate.representative 799 = ⟨2430, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row799_1 : CertifiedMove := ⟨⟨799, 1, 1, .stay, 812⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 799 1 (.bit false) (.stay) 812
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 799)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep799]
  rfl
⟩

private theorem rep812 : TypedSKSharedLoop.certificate.representative 812 = ⟨14512, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row812_1 : CertifiedMove := ⟨⟨812, 1, 1, .right, 825⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 812 1 (.bit false) (.right) 825
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 812)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep812]
  rfl
⟩

private theorem rep825 : TypedSKSharedLoop.certificate.representative 825 = ⟨14513, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row825_1 : CertifiedMove := ⟨⟨825, 1, 1, .left, 839⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 825 1 (.bit false) (.left) 839
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 825)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep825]
  rfl
⟩

private theorem rep839 : TypedSKSharedLoop.certificate.representative 839 = ⟨14518, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row839_1 : CertifiedMove := ⟨⟨839, 1, 1, .right, 812⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 839 1 (.bit false) (.right) 812
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 839)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep839]
  rfl
⟩

def row825_2 : CertifiedMove := ⟨⟨825, 2, 2, .left, 840⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 825 2 (.bit true) (.left) 840
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 825)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep825]
  rfl
⟩

private theorem rep840 : TypedSKSharedLoop.certificate.representative 840 = ⟨14519, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row840_1 : CertifiedMove := ⟨⟨840, 1, 2, .right, 812⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 840 1 (.bit true) (.right) 812
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 840)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep840]
  rfl
⟩

def row812_2 : CertifiedMove := ⟨⟨812, 2, 2, .right, 825⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 812 2 (.bit true) (.right) 825
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 812)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep812]
  rfl
⟩

def row839_2 : CertifiedMove := ⟨⟨839, 2, 1, .right, 812⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 839 2 (.bit false) (.right) 812
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 839)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep839]
  rfl
⟩

def row840_2 : CertifiedMove := ⟨⟨840, 2, 2, .right, 812⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 840 2 (.bit true) (.right) 812
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 840)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep840]
  rfl
⟩

def row825_3 : CertifiedMove := ⟨⟨825, 3, 3, .left, 841⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 825 3 (.sep) (.left) 841
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 825)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep825]
  rfl
⟩

private theorem rep841 : TypedSKSharedLoop.certificate.representative 841 = ⟨14520, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row841_2 : CertifiedMove := ⟨⟨841, 2, 3, .right, 812⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 841 2 (.sep) (.right) 812
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 841)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep841]
  rfl
⟩

def row812_3 : CertifiedMove := ⟨⟨812, 3, 3, .right, 825⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 812 3 (.sep) (.right) 825
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 812)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep812]
  rfl
⟩

def row840_3 : CertifiedMove := ⟨⟨840, 3, 2, .right, 812⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 840 3 (.bit true) (.right) 812
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 840)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep840]
  rfl
⟩

def row839_3 : CertifiedMove := ⟨⟨839, 3, 1, .right, 812⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 839 3 (.bit false) (.right) 812
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 839)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep839]
  rfl
⟩

def row841_1 : CertifiedMove := ⟨⟨841, 1, 3, .right, 812⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 841 1 (.sep) (.right) 812
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 841)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep841]
  rfl
⟩

def row841_3 : CertifiedMove := ⟨⟨841, 3, 3, .right, 812⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 841 3 (.sep) (.right) 812
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 841)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep841]
  rfl
⟩

def row825_0 : CertifiedMove := ⟨⟨825, 0, 0, .left, 838⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 825 0 (.blank) (.left) 838
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 825)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep825]
  rfl
⟩

private theorem rep838 : TypedSKSharedLoop.certificate.representative 838 = ⟨14515, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row838_3 : CertifiedMove := ⟨⟨838, 3, 0, .stay, 856⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 838 3 (.blank) (.stay) 856
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 838)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep838]
  rfl
⟩

private theorem rep856 : TypedSKSharedLoop.certificate.representative 856 = ⟨14516, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row856_0 : CertifiedMove := ⟨⟨856, 0, 0, .stay, 868⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 856 0 (.blank) (.stay) 868
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 856)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep856]
  rfl
⟩

private theorem rep868 : TypedSKSharedLoop.certificate.representative 868 = ⟨14521, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row868_0 : CertifiedMove := ⟨⟨868, 0, 0, .left, 888⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 868 0 (.blank) (.left) 888
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 868)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep868]
  rfl
⟩

private theorem rep888 : TypedSKSharedLoop.certificate.representative 888 = ⟨14522, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row888_3 : CertifiedMove := ⟨⟨888, 3, 3, .stay, 905⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 888 3 (.sep) (.stay) 905
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 888)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep888]
  rfl
⟩

private theorem rep905 : TypedSKSharedLoop.certificate.representative 905 = ⟨14523, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row905_3 : CertifiedMove := ⟨⟨905, 3, 3, .left, 905⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 905 3 (.sep) (.left) 905
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 905)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep905]
  rfl
⟩

def row905_1 : CertifiedMove := ⟨⟨905, 1, 1, .left, 905⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 905 1 (.bit false) (.left) 905
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 905)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep905]
  rfl
⟩

def row905_2 : CertifiedMove := ⟨⟨905, 2, 2, .left, 905⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 905 2 (.bit true) (.left) 905
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 905)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep905]
  rfl
⟩

def row905_0 : CertifiedMove := ⟨⟨905, 0, 0, .right, 931⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 905 0 (.blank) (.right) 931
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 905)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep905]
  rfl
⟩

private theorem rep931 : TypedSKSharedLoop.certificate.representative 931 = ⟨14524, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row931_3 : CertifiedMove := ⟨⟨931, 3, 3, .stay, 945⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 931 3 (.sep) (.stay) 945
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 931)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep931]
  rfl
⟩

private theorem rep945 : TypedSKSharedLoop.certificate.representative 945 = ⟨295, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row945_3 : CertifiedMove := ⟨⟨945, 3, 3, .stay, 959⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 945 3 (.sep) (.stay) 959
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 945)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep945]
  rfl
⟩

private theorem rep959 : TypedSKSharedLoop.certificate.representative 959 = ⟨10382, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row959_3 : CertifiedMove := ⟨⟨959, 3, 3, .right, 973⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 959 3 (.sep) (.right) 973
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 959)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep959]
  rfl
⟩

private theorem rep973 : TypedSKSharedLoop.certificate.representative 973 = ⟨10381, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row973_3 : CertifiedMove := ⟨⟨973, 3, 3, .right, 993⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 973 3 (.sep) (.right) 993
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 973)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep973]
  rfl
⟩

private theorem rep993 : TypedSKSharedLoop.certificate.representative 993 = ⟨10380, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row993_1 : CertifiedMove := ⟨⟨993, 1, 1, .right, 993⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 993 1 (.bit false) (.right) 993
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 993)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep993]
  rfl
⟩

def row993_2 : CertifiedMove := ⟨⟨993, 2, 2, .right, 993⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 993 2 (.bit true) (.right) 993
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 993)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep993]
  rfl
⟩

def row993_3 : CertifiedMove := ⟨⟨993, 3, 3, .right, 1007⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 993 3 (.sep) (.right) 1007
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 993)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep993]
  rfl
⟩

private theorem rep1007 : TypedSKSharedLoop.certificate.representative 1007 = ⟨10379, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1007_2 : CertifiedMove := ⟨⟨1007, 2, 2, .stay, 1021⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1007 2 (.bit true) (.stay) 1021
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1007)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1007]
  rfl
⟩

private theorem rep1021 : TypedSKSharedLoop.certificate.representative 1021 = ⟨10386, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1021_2 : CertifiedMove := ⟨⟨1021, 2, 1, .right, 1022⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1021 2 (.bit false) (.right) 1022
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1021)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1021]
  rfl
⟩

def row1007_1 : CertifiedMove := ⟨⟨1007, 1, 1, .stay, 1021⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1007 1 (.bit false) (.stay) 1021
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1007)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1007]
  rfl
⟩

def row1021_1 : CertifiedMove := ⟨⟨1021, 1, 1, .right, 1021⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1021 1 (.bit false) (.right) 1021
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1021)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1021]
  rfl
⟩

end Roadmap45.NormalFullContinuation
