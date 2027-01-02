import ContinuationKernel

set_option autoImplicit false
set_option maxRecDepth 8192

namespace Roadmap45.NormalFullContinuation

open D5.S0.Computability.WordNetwork
open D5.S0.Rewriting
open D5.S0.Computability.BinaryMachine.ControlQuotient
open private compile_cell_move from NormalTail

private theorem rep854 : TypedSKSharedLoop.certificate.representative 854 = ⟨1913, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row854_1 : CertifiedMove := ⟨⟨854, 1, 1, .stay, 866⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 854 1 (.bit false) (.stay) 866
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 854)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep854]
  rfl
⟩

private theorem rep866 : TypedSKSharedLoop.certificate.representative 866 = ⟨2404, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row866_1 : CertifiedMove := ⟨⟨866, 1, 1, .stay, 884⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 866 1 (.bit false) (.stay) 884
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 866)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep866]
  rfl
⟩

private theorem rep884 : TypedSKSharedLoop.certificate.representative 884 = ⟨14187, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row884_1 : CertifiedMove := ⟨⟨884, 1, 1, .right, 901⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 884 1 (.bit false) (.right) 901
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 884)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep884]
  rfl
⟩

private theorem rep901 : TypedSKSharedLoop.certificate.representative 901 = ⟨14188, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row901_2 : CertifiedMove := ⟨⟨901, 2, 2, .left, 917⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 901 2 (.bit true) (.left) 917
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 901)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep901]
  rfl
⟩

private theorem rep917 : TypedSKSharedLoop.certificate.representative 917 = ⟨14194, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row917_1 : CertifiedMove := ⟨⟨917, 1, 2, .right, 884⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 917 1 (.bit true) (.right) 884
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 917)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep917]
  rfl
⟩

def row884_2 : CertifiedMove := ⟨⟨884, 2, 2, .right, 901⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 884 2 (.bit true) (.right) 901
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 884)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep884]
  rfl
⟩

def row901_1 : CertifiedMove := ⟨⟨901, 1, 1, .left, 916⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 901 1 (.bit false) (.left) 916
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 901)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep901]
  rfl
⟩

private theorem rep916 : TypedSKSharedLoop.certificate.representative 916 = ⟨14193, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row916_2 : CertifiedMove := ⟨⟨916, 2, 1, .right, 884⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 916 2 (.bit false) (.right) 884
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 916)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep916]
  rfl
⟩

def row916_1 : CertifiedMove := ⟨⟨916, 1, 1, .right, 884⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 916 1 (.bit false) (.right) 884
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 916)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep916]
  rfl
⟩

def row917_2 : CertifiedMove := ⟨⟨917, 2, 2, .right, 884⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 917 2 (.bit true) (.right) 884
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 917)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep917]
  rfl
⟩

def row901_3 : CertifiedMove := ⟨⟨901, 3, 3, .left, 918⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 901 3 (.sep) (.left) 918
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 901)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep901]
  rfl
⟩

private theorem rep918 : TypedSKSharedLoop.certificate.representative 918 = ⟨14195, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row918_1 : CertifiedMove := ⟨⟨918, 1, 3, .right, 884⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 918 1 (.sep) (.right) 884
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 918)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep918]
  rfl
⟩

def row884_3 : CertifiedMove := ⟨⟨884, 3, 3, .right, 901⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 884 3 (.sep) (.right) 901
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 884)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep884]
  rfl
⟩

def row917_3 : CertifiedMove := ⟨⟨917, 3, 2, .right, 884⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 917 3 (.bit true) (.right) 884
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 917)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep917]
  rfl
⟩

def row918_2 : CertifiedMove := ⟨⟨918, 2, 3, .right, 884⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 918 2 (.sep) (.right) 884
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 918)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep918]
  rfl
⟩

def row918_3 : CertifiedMove := ⟨⟨918, 3, 3, .right, 884⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 918 3 (.sep) (.right) 884
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 918)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep918]
  rfl
⟩

def row916_3 : CertifiedMove := ⟨⟨916, 3, 1, .right, 884⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 916 3 (.bit false) (.right) 884
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 916)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep916]
  rfl
⟩

def row901_0 : CertifiedMove := ⟨⟨901, 0, 0, .left, 915⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 901 0 (.blank) (.left) 915
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 901)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep901]
  rfl
⟩

private theorem rep915 : TypedSKSharedLoop.certificate.representative 915 = ⟨14190, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row915_3 : CertifiedMove := ⟨⟨915, 3, 0, .stay, 941⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 915 3 (.blank) (.stay) 941
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 915)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep915]
  rfl
⟩

private theorem rep941 : TypedSKSharedLoop.certificate.representative 941 = ⟨14191, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row941_0 : CertifiedMove := ⟨⟨941, 0, 0, .stay, 955⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 941 0 (.blank) (.stay) 955
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 941)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep941]
  rfl
⟩

private theorem rep955 : TypedSKSharedLoop.certificate.representative 955 = ⟨14196, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row955_0 : CertifiedMove := ⟨⟨955, 0, 0, .left, 969⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 955 0 (.blank) (.left) 969
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 955)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep955]
  rfl
⟩

private theorem rep969 : TypedSKSharedLoop.certificate.representative 969 = ⟨14197, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row969_3 : CertifiedMove := ⟨⟨969, 3, 3, .stay, 989⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 969 3 (.sep) (.stay) 989
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 969)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep969]
  rfl
⟩

private theorem rep989 : TypedSKSharedLoop.certificate.representative 989 = ⟨14198, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row989_3 : CertifiedMove := ⟨⟨989, 3, 3, .left, 989⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 989 3 (.sep) (.left) 989
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 989)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep989]
  rfl
⟩

def row989_1 : CertifiedMove := ⟨⟨989, 1, 1, .left, 989⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 989 1 (.bit false) (.left) 989
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 989)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep989]
  rfl
⟩

def row989_2 : CertifiedMove := ⟨⟨989, 2, 2, .left, 989⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 989 2 (.bit true) (.left) 989
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 989)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep989]
  rfl
⟩

def row989_0 : CertifiedMove := ⟨⟨989, 0, 0, .right, 1003⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 989 0 (.blank) (.right) 1003
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 989)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep989]
  rfl
⟩

private theorem rep1003 : TypedSKSharedLoop.certificate.representative 1003 = ⟨14199, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1003_3 : CertifiedMove := ⟨⟨1003, 3, 3, .stay, 1017⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1003 3 (.sep) (.stay) 1017
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1003)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1003]
  rfl
⟩

private theorem rep1017 : TypedSKSharedLoop.certificate.representative 1017 = ⟨270, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1017_3 : CertifiedMove := ⟨⟨1017, 3, 3, .stay, 1031⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1017 3 (.sep) (.stay) 1031
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1017)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1017]
  rfl
⟩

private theorem rep1031 : TypedSKSharedLoop.certificate.representative 1031 = ⟨1926, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1031_3 : CertifiedMove := ⟨⟨1031, 3, 3, .right, 1045⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1031 3 (.sep) (.right) 1045
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1031)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1031]
  rfl
⟩

private theorem rep1045 : TypedSKSharedLoop.certificate.representative 1045 = ⟨1925, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1045_2 : CertifiedMove := ⟨⟨1045, 2, 2, .stay, 1057⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1045 2 (.bit true) (.stay) 1057
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1045)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1045]
  rfl
⟩

private theorem rep1057 : TypedSKSharedLoop.certificate.representative 1057 = ⟨2406, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1057_2 : CertifiedMove := ⟨⟨1057, 2, 2, .stay, 1072⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1057 2 (.bit true) (.stay) 1072
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1057)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1057]
  rfl
⟩

private theorem rep1072 : TypedSKSharedLoop.certificate.representative 1072 = ⟨14408, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1072_2 : CertifiedMove := ⟨⟨1072, 2, 2, .right, 1088⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1072 2 (.bit true) (.right) 1088
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1072)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1072]
  rfl
⟩

private theorem rep1088 : TypedSKSharedLoop.certificate.representative 1088 = ⟨14409, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1088_1 : CertifiedMove := ⟨⟨1088, 1, 1, .left, 1118⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1088 1 (.bit false) (.left) 1118
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1088)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1088]
  rfl
⟩

private theorem rep1118 : TypedSKSharedLoop.certificate.representative 1118 = ⟨14414, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1118_2 : CertifiedMove := ⟨⟨1118, 2, 1, .right, 1072⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1118 2 (.bit false) (.right) 1072
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1118)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1118]
  rfl
⟩

def row1072_1 : CertifiedMove := ⟨⟨1072, 1, 1, .right, 1088⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1072 1 (.bit false) (.right) 1088
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1072)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1072]
  rfl
⟩

def row1118_1 : CertifiedMove := ⟨⟨1118, 1, 1, .right, 1072⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1118 1 (.bit false) (.right) 1072
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1118)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1118]
  rfl
⟩

def row1088_2 : CertifiedMove := ⟨⟨1088, 2, 2, .left, 1119⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1088 2 (.bit true) (.left) 1119
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1088)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1088]
  rfl
⟩

private theorem rep1119 : TypedSKSharedLoop.certificate.representative 1119 = ⟨14415, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1119_1 : CertifiedMove := ⟨⟨1119, 1, 2, .right, 1072⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1119 1 (.bit true) (.right) 1072
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1119)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1119]
  rfl
⟩

def row1119_2 : CertifiedMove := ⟨⟨1119, 2, 2, .right, 1072⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1119 2 (.bit true) (.right) 1072
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1119)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1119]
  rfl
⟩

def row1088_3 : CertifiedMove := ⟨⟨1088, 3, 3, .left, 1120⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1088 3 (.sep) (.left) 1120
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1088)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1088]
  rfl
⟩

private theorem rep1120 : TypedSKSharedLoop.certificate.representative 1120 = ⟨14416, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1120_1 : CertifiedMove := ⟨⟨1120, 1, 3, .right, 1072⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1120 1 (.sep) (.right) 1072
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1120)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1120]
  rfl
⟩

def row1072_3 : CertifiedMove := ⟨⟨1072, 3, 3, .right, 1088⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1072 3 (.sep) (.right) 1088
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1072)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1072]
  rfl
⟩

def row1119_3 : CertifiedMove := ⟨⟨1119, 3, 2, .right, 1072⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1119 3 (.bit true) (.right) 1072
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1119)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1119]
  rfl
⟩

def row1120_2 : CertifiedMove := ⟨⟨1120, 2, 3, .right, 1072⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1120 2 (.sep) (.right) 1072
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1120)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1120]
  rfl
⟩

def row1120_3 : CertifiedMove := ⟨⟨1120, 3, 3, .right, 1072⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1120 3 (.sep) (.right) 1072
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1120)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1120]
  rfl
⟩

def row1118_3 : CertifiedMove := ⟨⟨1118, 3, 1, .right, 1072⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1118 3 (.bit false) (.right) 1072
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1118)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1118]
  rfl
⟩

def row1088_0 : CertifiedMove := ⟨⟨1088, 0, 0, .left, 1117⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1088 0 (.blank) (.left) 1117
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1088)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1088]
  rfl
⟩

private theorem rep1117 : TypedSKSharedLoop.certificate.representative 1117 = ⟨14411, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1117_3 : CertifiedMove := ⟨⟨1117, 3, 0, .stay, 1155⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1117 3 (.blank) (.stay) 1155
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1117)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1117]
  rfl
⟩

private theorem rep1155 : TypedSKSharedLoop.certificate.representative 1155 = ⟨14412, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1155_0 : CertifiedMove := ⟨⟨1155, 0, 0, .stay, 1178⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1155 0 (.blank) (.stay) 1178
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1155)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1155]
  rfl
⟩

private theorem rep1178 : TypedSKSharedLoop.certificate.representative 1178 = ⟨14417, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1178_0 : CertifiedMove := ⟨⟨1178, 0, 0, .left, 1193⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1178 0 (.blank) (.left) 1193
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1178)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1178]
  rfl
⟩

private theorem rep1193 : TypedSKSharedLoop.certificate.representative 1193 = ⟨14418, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1193_3 : CertifiedMove := ⟨⟨1193, 3, 3, .stay, 1208⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1193 3 (.sep) (.stay) 1208
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1193)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1193]
  rfl
⟩

private theorem rep1208 : TypedSKSharedLoop.certificate.representative 1208 = ⟨14419, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1208_3 : CertifiedMove := ⟨⟨1208, 3, 3, .left, 1208⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1208 3 (.sep) (.left) 1208
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1208)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1208]
  rfl
⟩

def row1208_1 : CertifiedMove := ⟨⟨1208, 1, 1, .left, 1208⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1208 1 (.bit false) (.left) 1208
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1208)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1208]
  rfl
⟩

def row1208_2 : CertifiedMove := ⟨⟨1208, 2, 2, .left, 1208⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1208 2 (.bit true) (.left) 1208
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1208)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1208]
  rfl
⟩

def row1208_0 : CertifiedMove := ⟨⟨1208, 0, 0, .right, 1222⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1208 0 (.blank) (.right) 1222
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1208)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1208]
  rfl
⟩

private theorem rep1222 : TypedSKSharedLoop.certificate.representative 1222 = ⟨14420, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1222_3 : CertifiedMove := ⟨⟨1222, 3, 3, .stay, 1236⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1222 3 (.sep) (.stay) 1236
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1222)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1222]
  rfl
⟩

private theorem rep1236 : TypedSKSharedLoop.certificate.representative 1236 = ⟨287, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1236_3 : CertifiedMove := ⟨⟨1236, 3, 3, .stay, 1253⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1236 3 (.sep) (.stay) 1253
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1236)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1236]
  rfl
⟩

private theorem rep1253 : TypedSKSharedLoop.certificate.representative 1253 = ⟨10070, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1253_3 : CertifiedMove := ⟨⟨1253, 3, 3, .right, 1268⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1253 3 (.sep) (.right) 1268
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1253)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1253]
  rfl
⟩

private theorem rep1268 : TypedSKSharedLoop.certificate.representative 1268 = ⟨10069, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1268_1 : CertifiedMove := ⟨⟨1268, 1, 1, .right, 1268⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1268 1 (.bit false) (.right) 1268
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1268)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1268]
  rfl
⟩

def row1268_2 : CertifiedMove := ⟨⟨1268, 2, 2, .right, 1268⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1268 2 (.bit true) (.right) 1268
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1268)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1268]
  rfl
⟩

def row1268_3 : CertifiedMove := ⟨⟨1268, 3, 3, .right, 1283⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1268 3 (.sep) (.right) 1283
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1268)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1268]
  rfl
⟩

private theorem rep1283 : TypedSKSharedLoop.certificate.representative 1283 = ⟨10068, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1283_2 : CertifiedMove := ⟨⟨1283, 2, 2, .stay, 1303⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1283 2 (.bit true) (.stay) 1303
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1283)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1283]
  rfl
⟩

private theorem rep1303 : TypedSKSharedLoop.certificate.representative 1303 = ⟨10076, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1303_2 : CertifiedMove := ⟨⟨1303, 2, 2, .right, 1303⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1303 2 (.bit true) (.right) 1303
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1303)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1303]
  rfl
⟩

def row1303_1 : CertifiedMove := ⟨⟨1303, 1, 2, .right, 1320⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1303 1 (.bit true) (.right) 1320
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1303)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1303]
  rfl
⟩

private theorem rep1320 : TypedSKSharedLoop.certificate.representative 1320 = ⟨10075, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1320_2 : CertifiedMove := ⟨⟨1320, 2, 1, .right, 1303⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1320 2 (.bit false) (.right) 1303
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1320)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1320]
  rfl
⟩

def row1320_1 : CertifiedMove := ⟨⟨1320, 1, 1, .right, 1320⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1320 1 (.bit false) (.right) 1320
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1320)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1320]
  rfl
⟩

def row1303_3 : CertifiedMove := ⟨⟨1303, 3, 2, .right, 1321⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1303 3 (.bit true) (.right) 1321
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1303)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1303]
  rfl
⟩

private theorem rep1321 : TypedSKSharedLoop.certificate.representative 1321 = ⟨10077, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1321_3 : CertifiedMove := ⟨⟨1321, 3, 3, .right, 1321⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1321 3 (.sep) (.right) 1321
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1321)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1321]
  rfl
⟩

def row1321_1 : CertifiedMove := ⟨⟨1321, 1, 3, .right, 1320⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1321 1 (.sep) (.right) 1320
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1321)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1321]
  rfl
⟩

def row1320_3 : CertifiedMove := ⟨⟨1320, 3, 1, .right, 1321⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1320 3 (.bit false) (.right) 1321
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1320)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1320]
  rfl
⟩

def row1321_0 : CertifiedMove := ⟨⟨1321, 0, 3, .stay, 1319⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1321 0 (.sep) (.stay) 1319
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1321)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1321]
  rfl
⟩

private theorem rep1319 : TypedSKSharedLoop.certificate.representative 1319 = ⟨10078, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1319_3 : CertifiedMove := ⟨⟨1319, 3, 3, .stay, 1339⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1319 3 (.sep) (.stay) 1339
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1319)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1319]
  rfl
⟩

private theorem rep1339 : TypedSKSharedLoop.certificate.representative 1339 = ⟨10079, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1339_3 : CertifiedMove := ⟨⟨1339, 3, 3, .left, 1339⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1339 3 (.sep) (.left) 1339
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1339)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1339]
  rfl
⟩

def row1339_1 : CertifiedMove := ⟨⟨1339, 1, 1, .left, 1339⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1339 1 (.bit false) (.left) 1339
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1339)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1339]
  rfl
⟩

def row1339_2 : CertifiedMove := ⟨⟨1339, 2, 2, .left, 1339⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1339 2 (.bit true) (.left) 1339
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1339)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1339]
  rfl
⟩

def row1339_0 : CertifiedMove := ⟨⟨1339, 0, 0, .right, 1351⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1339 0 (.blank) (.right) 1351
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1339)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1339]
  rfl
⟩

private theorem rep1351 : TypedSKSharedLoop.certificate.representative 1351 = ⟨10080, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1351_3 : CertifiedMove := ⟨⟨1351, 3, 3, .stay, 1365⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1351 3 (.sep) (.stay) 1365
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1351)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1351]
  rfl
⟩

private theorem rep1365 : TypedSKSharedLoop.certificate.representative 1365 = ⟨282, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1365_3 : CertifiedMove := ⟨⟨1365, 3, 3, .stay, 1376⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1365 3 (.sep) (.stay) 1376
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1365)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1365]
  rfl
⟩

private theorem rep1376 : TypedSKSharedLoop.certificate.representative 1376 = ⟨10003, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1376_3 : CertifiedMove := ⟨⟨1376, 3, 3, .right, 1387⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1376 3 (.sep) (.right) 1387
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1376)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1376]
  rfl
⟩

private theorem rep1387 : TypedSKSharedLoop.certificate.representative 1387 = ⟨10002, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1387_1 : CertifiedMove := ⟨⟨1387, 1, 1, .right, 1387⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1387 1 (.bit false) (.right) 1387
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1387)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1387]
  rfl
⟩

def row1387_2 : CertifiedMove := ⟨⟨1387, 2, 2, .right, 1387⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1387 2 (.bit true) (.right) 1387
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1387)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1387]
  rfl
⟩

def row1387_3 : CertifiedMove := ⟨⟨1387, 3, 3, .right, 1398⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1387 3 (.sep) (.right) 1398
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1387)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1387]
  rfl
⟩

private theorem rep1398 : TypedSKSharedLoop.certificate.representative 1398 = ⟨10001, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1398_2 : CertifiedMove := ⟨⟨1398, 2, 2, .stay, 1412⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1398 2 (.bit true) (.stay) 1412
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1398)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1398]
  rfl
⟩

private theorem rep1415 : TypedSKSharedLoop.certificate.representative 1415 = ⟨10022, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1415_2 : CertifiedMove := ⟨⟨1415, 2, 2, .right, 1415⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1415 2 (.bit true) (.right) 1415
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1415)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1415]
  rfl
⟩

private theorem rep622 : TypedSKSharedLoop.certificate.representative 622 = ⟨9650, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row622_1 : CertifiedMove := ⟨⟨622, 1, 1, .stay, 629⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 622 1 (.bit false) (.stay) 629
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 622)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep622]
  rfl
⟩

def row1045_1 : CertifiedMove := ⟨⟨1045, 1, 1, .stay, 1057⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1045 1 (.bit false) (.stay) 1057
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1045)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1045]
  rfl
⟩

def row1057_1 : CertifiedMove := ⟨⟨1057, 1, 1, .stay, 1071⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1057 1 (.bit false) (.stay) 1071
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1057)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1057]
  rfl
⟩

private theorem rep1071 : TypedSKSharedLoop.certificate.representative 1071 = ⟨14239, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1071_1 : CertifiedMove := ⟨⟨1071, 1, 1, .right, 1087⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1071 1 (.bit false) (.right) 1087
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1071)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1071]
  rfl
⟩

private theorem rep1087 : TypedSKSharedLoop.certificate.representative 1087 = ⟨14240, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1087_1 : CertifiedMove := ⟨⟨1087, 1, 1, .left, 1114⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1087 1 (.bit false) (.left) 1114
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1087)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1087]
  rfl
⟩

private theorem rep1114 : TypedSKSharedLoop.certificate.representative 1114 = ⟨14245, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1114_1 : CertifiedMove := ⟨⟨1114, 1, 1, .right, 1071⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1114 1 (.bit false) (.right) 1071
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1114)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1114]
  rfl
⟩

def row1087_2 : CertifiedMove := ⟨⟨1087, 2, 2, .left, 1115⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1087 2 (.bit true) (.left) 1115
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1087)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1087]
  rfl
⟩

private theorem rep1115 : TypedSKSharedLoop.certificate.representative 1115 = ⟨14246, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1115_1 : CertifiedMove := ⟨⟨1115, 1, 2, .right, 1071⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1115 1 (.bit true) (.right) 1071
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1115)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1115]
  rfl
⟩

def row1071_2 : CertifiedMove := ⟨⟨1071, 2, 2, .right, 1087⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1071 2 (.bit true) (.right) 1087
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1071)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1071]
  rfl
⟩

def row1115_2 : CertifiedMove := ⟨⟨1115, 2, 2, .right, 1071⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1115 2 (.bit true) (.right) 1071
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1115)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1115]
  rfl
⟩

def row1114_2 : CertifiedMove := ⟨⟨1114, 2, 1, .right, 1071⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1114 2 (.bit false) (.right) 1071
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1114)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1114]
  rfl
⟩

def row1087_3 : CertifiedMove := ⟨⟨1087, 3, 3, .left, 1116⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1087 3 (.sep) (.left) 1116
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1087)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1087]
  rfl
⟩

private theorem rep1116 : TypedSKSharedLoop.certificate.representative 1116 = ⟨14247, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1116_1 : CertifiedMove := ⟨⟨1116, 1, 3, .right, 1071⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1116 1 (.sep) (.right) 1071
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1116)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1116]
  rfl
⟩

def row1071_3 : CertifiedMove := ⟨⟨1071, 3, 3, .right, 1087⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1071 3 (.sep) (.right) 1087
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1071)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1071]
  rfl
⟩

def row1114_3 : CertifiedMove := ⟨⟨1114, 3, 1, .right, 1071⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1114 3 (.bit false) (.right) 1071
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1114)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1114]
  rfl
⟩

def row1116_2 : CertifiedMove := ⟨⟨1116, 2, 3, .right, 1071⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1116 2 (.sep) (.right) 1071
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1116)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1116]
  rfl
⟩

def row1116_3 : CertifiedMove := ⟨⟨1116, 3, 3, .right, 1071⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1116 3 (.sep) (.right) 1071
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1116)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1116]
  rfl
⟩

def row1087_0 : CertifiedMove := ⟨⟨1087, 0, 0, .left, 1113⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1087 0 (.blank) (.left) 1113
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1087)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1087]
  rfl
⟩

private theorem rep1113 : TypedSKSharedLoop.certificate.representative 1113 = ⟨14242, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1113_3 : CertifiedMove := ⟨⟨1113, 3, 0, .stay, 1154⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1113 3 (.blank) (.stay) 1154
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1113)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1113]
  rfl
⟩

private theorem rep1154 : TypedSKSharedLoop.certificate.representative 1154 = ⟨14243, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1154_0 : CertifiedMove := ⟨⟨1154, 0, 0, .stay, 1177⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1154 0 (.blank) (.stay) 1177
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1154)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1154]
  rfl
⟩

private theorem rep1177 : TypedSKSharedLoop.certificate.representative 1177 = ⟨14248, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1177_0 : CertifiedMove := ⟨⟨1177, 0, 0, .left, 1192⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1177 0 (.blank) (.left) 1192
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1177)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1177]
  rfl
⟩

private theorem rep1192 : TypedSKSharedLoop.certificate.representative 1192 = ⟨14249, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1192_3 : CertifiedMove := ⟨⟨1192, 3, 3, .stay, 1207⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1192 3 (.sep) (.stay) 1207
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1192)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1192]
  rfl
⟩

private theorem rep1207 : TypedSKSharedLoop.certificate.representative 1207 = ⟨14250, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1207_3 : CertifiedMove := ⟨⟨1207, 3, 3, .left, 1207⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1207 3 (.sep) (.left) 1207
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1207)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1207]
  rfl
⟩

def row1207_1 : CertifiedMove := ⟨⟨1207, 1, 1, .left, 1207⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1207 1 (.bit false) (.left) 1207
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1207)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1207]
  rfl
⟩

def row1207_2 : CertifiedMove := ⟨⟨1207, 2, 2, .left, 1207⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1207 2 (.bit true) (.left) 1207
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1207)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1207]
  rfl
⟩

def row1207_0 : CertifiedMove := ⟨⟨1207, 0, 0, .right, 1221⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1207 0 (.blank) (.right) 1221
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1207)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1207]
  rfl
⟩

private theorem rep1221 : TypedSKSharedLoop.certificate.representative 1221 = ⟨14251, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1221_3 : CertifiedMove := ⟨⟨1221, 3, 3, .stay, 1235⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1221 3 (.sep) (.stay) 1235
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1221)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1221]
  rfl
⟩

private theorem rep1235 : TypedSKSharedLoop.certificate.representative 1235 = ⟨274, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1235_3 : CertifiedMove := ⟨⟨1235, 3, 3, .stay, 1252⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1235 3 (.sep) (.stay) 1252
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1235)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1235]
  rfl
⟩

private theorem rep1252 : TypedSKSharedLoop.certificate.representative 1252 = ⟨9868, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1252_3 : CertifiedMove := ⟨⟨1252, 3, 3, .right, 1267⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1252 3 (.sep) (.right) 1267
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1252)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1252]
  rfl
⟩

private theorem rep1267 : TypedSKSharedLoop.certificate.representative 1267 = ⟨9867, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1267_1 : CertifiedMove := ⟨⟨1267, 1, 1, .right, 1267⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1267 1 (.bit false) (.right) 1267
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1267)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1267]
  rfl
⟩

def row1267_2 : CertifiedMove := ⟨⟨1267, 2, 2, .right, 1267⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1267 2 (.bit true) (.right) 1267
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1267)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1267]
  rfl
⟩

def row1267_3 : CertifiedMove := ⟨⟨1267, 3, 3, .right, 1282⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1267 3 (.sep) (.right) 1282
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1267)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1267]
  rfl
⟩

private theorem rep1282 : TypedSKSharedLoop.certificate.representative 1282 = ⟨9866, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1282_1 : CertifiedMove := ⟨⟨1282, 1, 1, .stay, 1302⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1282 1 (.bit false) (.stay) 1302
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1282)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1282]
  rfl
⟩

private theorem rep1302 : TypedSKSharedLoop.certificate.representative 1302 = ⟨9873, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1302_1 : CertifiedMove := ⟨⟨1302, 1, 1, .right, 1302⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1302 1 (.bit false) (.right) 1302
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1302)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1302]
  rfl
⟩

def row1302_2 : CertifiedMove := ⟨⟨1302, 2, 1, .right, 1317⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1302 2 (.bit false) (.right) 1317
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1302)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1302]
  rfl
⟩

private theorem rep1317 : TypedSKSharedLoop.certificate.representative 1317 = ⟨9874, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1317_2 : CertifiedMove := ⟨⟨1317, 2, 2, .right, 1317⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1317 2 (.bit true) (.right) 1317
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1317)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1317]
  rfl
⟩

def row1317_1 : CertifiedMove := ⟨⟨1317, 1, 2, .right, 1302⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1317 1 (.bit true) (.right) 1302
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1317)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1317]
  rfl
⟩

def row1317_3 : CertifiedMove := ⟨⟨1317, 3, 2, .right, 1318⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1317 3 (.bit true) (.right) 1318
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1317)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1317]
  rfl
⟩

private theorem rep1318 : TypedSKSharedLoop.certificate.representative 1318 = ⟨9875, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1318_3 : CertifiedMove := ⟨⟨1318, 3, 3, .right, 1318⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1318 3 (.sep) (.right) 1318
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1318)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1318]
  rfl
⟩

def row1318_1 : CertifiedMove := ⟨⟨1318, 1, 3, .right, 1302⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1318 1 (.sep) (.right) 1302
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1318)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1318]
  rfl
⟩

def row1302_3 : CertifiedMove := ⟨⟨1302, 3, 1, .right, 1318⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1302 3 (.bit false) (.right) 1318
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1302)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1302]
  rfl
⟩

def row1318_0 : CertifiedMove := ⟨⟨1318, 0, 3, .stay, 1316⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1318 0 (.sep) (.stay) 1316
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1318)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1318]
  rfl
⟩

private theorem rep1316 : TypedSKSharedLoop.certificate.representative 1316 = ⟨9876, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1316_3 : CertifiedMove := ⟨⟨1316, 3, 3, .stay, 1338⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1316 3 (.sep) (.stay) 1338
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1316)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1316]
  rfl
⟩

private theorem rep1338 : TypedSKSharedLoop.certificate.representative 1338 = ⟨9877, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1338_3 : CertifiedMove := ⟨⟨1338, 3, 3, .left, 1338⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1338 3 (.sep) (.left) 1338
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1338)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1338]
  rfl
⟩

def row1338_1 : CertifiedMove := ⟨⟨1338, 1, 1, .left, 1338⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1338 1 (.bit false) (.left) 1338
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1338)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1338]
  rfl
⟩

def row1338_2 : CertifiedMove := ⟨⟨1338, 2, 2, .left, 1338⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1338 2 (.bit true) (.left) 1338
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1338)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1338]
  rfl
⟩

def row1338_0 : CertifiedMove := ⟨⟨1338, 0, 0, .right, 1350⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1338 0 (.blank) (.right) 1350
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1338)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1338]
  rfl
⟩

private theorem rep1350 : TypedSKSharedLoop.certificate.representative 1350 = ⟨9878, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1350_3 : CertifiedMove := ⟨⟨1350, 3, 3, .stay, 1364⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1350 3 (.sep) (.stay) 1364
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1350)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1350]
  rfl
⟩

private theorem rep1364 : TypedSKSharedLoop.certificate.representative 1364 = ⟨275, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1364_3 : CertifiedMove := ⟨⟨1364, 3, 3, .stay, 1375⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1364 3 (.sep) (.stay) 1375
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1364)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1364]
  rfl
⟩

private theorem rep1375 : TypedSKSharedLoop.certificate.representative 1375 = ⟨1956, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1375_3 : CertifiedMove := ⟨⟨1375, 3, 3, .right, 1386⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1375 3 (.sep) (.right) 1386
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1375)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1375]
  rfl
⟩

private theorem rep1386 : TypedSKSharedLoop.certificate.representative 1386 = ⟨1955, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1386_1 : CertifiedMove := ⟨⟨1386, 1, 1, .stay, 1397⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1386 1 (.bit false) (.stay) 1397
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1386)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1386]
  rfl
⟩

private theorem rep1397 : TypedSKSharedLoop.certificate.representative 1397 = ⟨2411, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1397_1 : CertifiedMove := ⟨⟨1397, 1, 1, .stay, 1410⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1397 1 (.bit false) (.stay) 1410
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1397)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1397]
  rfl
⟩

private theorem rep1410 : TypedSKSharedLoop.certificate.representative 1410 = ⟨14395, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1410_1 : CertifiedMove := ⟨⟨1410, 1, 1, .right, 1423⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1410 1 (.bit false) (.right) 1423
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1410)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1410]
  rfl
⟩

private theorem rep1423 : TypedSKSharedLoop.certificate.representative 1423 = ⟨14396, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1423_1 : CertifiedMove := ⟨⟨1423, 1, 1, .left, 1437⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1423 1 (.bit false) (.left) 1437
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1423)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1423]
  rfl
⟩

private theorem rep1437 : TypedSKSharedLoop.certificate.representative 1437 = ⟨14401, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1437_1 : CertifiedMove := ⟨⟨1437, 1, 1, .right, 1410⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1437 1 (.bit false) (.right) 1410
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1437)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1437]
  rfl
⟩

def row1423_2 : CertifiedMove := ⟨⟨1423, 2, 2, .left, 1438⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1423 2 (.bit true) (.left) 1438
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1423)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1423]
  rfl
⟩

private theorem rep1438 : TypedSKSharedLoop.certificate.representative 1438 = ⟨14402, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1438_1 : CertifiedMove := ⟨⟨1438, 1, 2, .right, 1410⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1438 1 (.bit true) (.right) 1410
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1438)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1438]
  rfl
⟩

def row1410_2 : CertifiedMove := ⟨⟨1410, 2, 2, .right, 1423⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1410 2 (.bit true) (.right) 1423
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1410)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1410]
  rfl
⟩

def row1438_2 : CertifiedMove := ⟨⟨1438, 2, 2, .right, 1410⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1438 2 (.bit true) (.right) 1410
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1438)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1438]
  rfl
⟩

def row1437_2 : CertifiedMove := ⟨⟨1437, 2, 1, .right, 1410⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1437 2 (.bit false) (.right) 1410
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1437)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1437]
  rfl
⟩

def row1423_3 : CertifiedMove := ⟨⟨1423, 3, 3, .left, 1439⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1423 3 (.sep) (.left) 1439
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1423)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1423]
  rfl
⟩

private theorem rep1439 : TypedSKSharedLoop.certificate.representative 1439 = ⟨14403, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1439_1 : CertifiedMove := ⟨⟨1439, 1, 3, .right, 1410⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1439 1 (.sep) (.right) 1410
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1439)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1439]
  rfl
⟩

def row1410_3 : CertifiedMove := ⟨⟨1410, 3, 3, .right, 1423⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1410 3 (.sep) (.right) 1423
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1410)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1410]
  rfl
⟩

def row1437_3 : CertifiedMove := ⟨⟨1437, 3, 1, .right, 1410⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1437 3 (.bit false) (.right) 1410
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1437)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1437]
  rfl
⟩

def row1439_2 : CertifiedMove := ⟨⟨1439, 2, 3, .right, 1410⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1439 2 (.sep) (.right) 1410
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1439)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1439]
  rfl
⟩

def row1439_3 : CertifiedMove := ⟨⟨1439, 3, 3, .right, 1410⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1439 3 (.sep) (.right) 1410
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1439)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1439]
  rfl
⟩

def row1423_0 : CertifiedMove := ⟨⟨1423, 0, 0, .left, 1436⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1423 0 (.blank) (.left) 1436
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1423)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1423]
  rfl
⟩

private theorem rep1436 : TypedSKSharedLoop.certificate.representative 1436 = ⟨14398, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1436_3 : CertifiedMove := ⟨⟨1436, 3, 0, .stay, 1459⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1436 3 (.blank) (.stay) 1459
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1436)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1436]
  rfl
⟩

private theorem rep1459 : TypedSKSharedLoop.certificate.representative 1459 = ⟨14399, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1459_0 : CertifiedMove := ⟨⟨1459, 0, 0, .stay, 1476⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1459 0 (.blank) (.stay) 1476
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1459)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1459]
  rfl
⟩

private theorem rep1476 : TypedSKSharedLoop.certificate.representative 1476 = ⟨14404, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1476_0 : CertifiedMove := ⟨⟨1476, 0, 0, .left, 1487⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1476 0 (.blank) (.left) 1487
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1476)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1476]
  rfl
⟩

private theorem rep1487 : TypedSKSharedLoop.certificate.representative 1487 = ⟨14405, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1487_3 : CertifiedMove := ⟨⟨1487, 3, 3, .stay, 1497⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1487 3 (.sep) (.stay) 1497
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1487)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1487]
  rfl
⟩

private theorem rep1497 : TypedSKSharedLoop.certificate.representative 1497 = ⟨14406, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1497_3 : CertifiedMove := ⟨⟨1497, 3, 3, .left, 1497⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1497 3 (.sep) (.left) 1497
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1497)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1497]
  rfl
⟩

def row1497_1 : CertifiedMove := ⟨⟨1497, 1, 1, .left, 1497⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1497 1 (.bit false) (.left) 1497
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1497)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1497]
  rfl
⟩

def row1497_2 : CertifiedMove := ⟨⟨1497, 2, 2, .left, 1497⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1497 2 (.bit true) (.left) 1497
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1497)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1497]
  rfl
⟩

def row1497_0 : CertifiedMove := ⟨⟨1497, 0, 0, .right, 1506⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1497 0 (.blank) (.right) 1506
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1497)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1497]
  rfl
⟩

private theorem rep1506 : TypedSKSharedLoop.certificate.representative 1506 = ⟨14407, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1506_3 : CertifiedMove := ⟨⟨1506, 3, 3, .stay, 1515⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1506 3 (.sep) (.stay) 1515
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1506)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1506]
  rfl
⟩

private theorem rep1515 : TypedSKSharedLoop.certificate.representative 1515 = ⟨286, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1515_3 : CertifiedMove := ⟨⟨1515, 3, 3, .stay, 1526⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1515 3 (.sep) (.stay) 1526
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1515)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1515]
  rfl
⟩

private theorem rep1526 : TypedSKSharedLoop.certificate.representative 1526 = ⟨10057, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1526_3 : CertifiedMove := ⟨⟨1526, 3, 3, .right, 1534⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1526 3 (.sep) (.right) 1534
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1526)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1526]
  rfl
⟩

private theorem rep1534 : TypedSKSharedLoop.certificate.representative 1534 = ⟨10056, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1534_1 : CertifiedMove := ⟨⟨1534, 1, 1, .right, 1534⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1534 1 (.bit false) (.right) 1534
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1534)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1534]
  rfl
⟩

def row1534_2 : CertifiedMove := ⟨⟨1534, 2, 2, .right, 1534⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1534 2 (.bit true) (.right) 1534
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1534)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1534]
  rfl
⟩

def row1534_3 : CertifiedMove := ⟨⟨1534, 3, 3, .right, 1542⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1534 3 (.sep) (.right) 1542
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1534)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1534]
  rfl
⟩

private theorem rep1542 : TypedSKSharedLoop.certificate.representative 1542 = ⟨10055, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1542_1 : CertifiedMove := ⟨⟨1542, 1, 1, .stay, 1320⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1542 1 (.bit false) (.stay) 1320
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1542)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1542]
  rfl
⟩

def row1398_1 : CertifiedMove := ⟨⟨1398, 1, 1, .stay, 1412⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1398 1 (.bit false) (.stay) 1412
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1398)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1398]
  rfl
⟩

end Roadmap45.NormalFullContinuation
