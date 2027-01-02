import ContinuationKernel

set_option autoImplicit false
set_option maxRecDepth 8192

namespace Roadmap45.NormalFullContinuation

open D5.S0.Computability.WordNetwork
open D5.S0.Rewriting
open D5.S0.Computability.BinaryMachine.ControlQuotient
open private compile_cell_move from NormalTail

private theorem rep797 : TypedSKSharedLoop.certificate.representative 797 = ⟨14172, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row797_0 : CertifiedMove := ⟨⟨797, 0, 0, .right, 810⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 797 0 (.blank) (.right) 810
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 797)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep797]
  rfl
⟩

private theorem rep810 : TypedSKSharedLoop.certificate.representative 810 = ⟨14173, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row810_3 : CertifiedMove := ⟨⟨810, 3, 3, .stay, 823⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 810 3 (.sep) (.stay) 823
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 810)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep810]
  rfl
⟩

private theorem rep823 : TypedSKSharedLoop.certificate.representative 823 = ⟨268, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row823_3 : CertifiedMove := ⟨⟨823, 3, 3, .stay, 836⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 823 3 (.sep) (.stay) 836
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 823)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep823]
  rfl
⟩

private theorem rep836 : TypedSKSharedLoop.certificate.representative 836 = ⟨1914, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row836_3 : CertifiedMove := ⟨⟨836, 3, 3, .right, 854⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 836 3 (.sep) (.right) 854
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 836)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep836]
  rfl
⟩

private theorem rep854 : TypedSKSharedLoop.certificate.representative 854 = ⟨1913, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row854_2 : CertifiedMove := ⟨⟨854, 2, 2, .stay, 866⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 854 2 (.bit true) (.stay) 866
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 854)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep854]
  rfl
⟩

private theorem rep866 : TypedSKSharedLoop.certificate.representative 866 = ⟨2404, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row866_2 : CertifiedMove := ⟨⟨866, 2, 2, .stay, 885⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 866 2 (.bit true) (.stay) 885
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 866)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep866]
  rfl
⟩

private theorem rep885 : TypedSKSharedLoop.certificate.representative 885 = ⟨14200, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row885_2 : CertifiedMove := ⟨⟨885, 2, 2, .right, 902⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 885 2 (.bit true) (.right) 902
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 885)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep885]
  rfl
⟩

private theorem rep902 : TypedSKSharedLoop.certificate.representative 902 = ⟨14201, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row902_1 : CertifiedMove := ⟨⟨902, 1, 1, .left, 920⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 902 1 (.bit false) (.left) 920
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 902)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep902]
  rfl
⟩

private theorem rep920 : TypedSKSharedLoop.certificate.representative 920 = ⟨14206, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row920_2 : CertifiedMove := ⟨⟨920, 2, 1, .right, 885⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 920 2 (.bit false) (.right) 885
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 920)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep920]
  rfl
⟩

def row885_1 : CertifiedMove := ⟨⟨885, 1, 1, .right, 902⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 885 1 (.bit false) (.right) 902
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 885)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep885]
  rfl
⟩

def row920_1 : CertifiedMove := ⟨⟨920, 1, 1, .right, 885⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 920 1 (.bit false) (.right) 885
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 920)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep920]
  rfl
⟩

def row902_2 : CertifiedMove := ⟨⟨902, 2, 2, .left, 921⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 902 2 (.bit true) (.left) 921
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 902)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep902]
  rfl
⟩

private theorem rep921 : TypedSKSharedLoop.certificate.representative 921 = ⟨14207, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row921_1 : CertifiedMove := ⟨⟨921, 1, 2, .right, 885⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 921 1 (.bit true) (.right) 885
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 921)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep921]
  rfl
⟩

def row921_2 : CertifiedMove := ⟨⟨921, 2, 2, .right, 885⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 921 2 (.bit true) (.right) 885
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 921)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep921]
  rfl
⟩

def row902_3 : CertifiedMove := ⟨⟨902, 3, 3, .left, 922⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 902 3 (.sep) (.left) 922
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 902)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep902]
  rfl
⟩

private theorem rep922 : TypedSKSharedLoop.certificate.representative 922 = ⟨14208, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row922_1 : CertifiedMove := ⟨⟨922, 1, 3, .right, 885⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 922 1 (.sep) (.right) 885
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 922)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep922]
  rfl
⟩

def row885_3 : CertifiedMove := ⟨⟨885, 3, 3, .right, 902⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 885 3 (.sep) (.right) 902
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 885)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep885]
  rfl
⟩

def row921_3 : CertifiedMove := ⟨⟨921, 3, 2, .right, 885⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 921 3 (.bit true) (.right) 885
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 921)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep921]
  rfl
⟩

def row922_2 : CertifiedMove := ⟨⟨922, 2, 3, .right, 885⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 922 2 (.sep) (.right) 885
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 922)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep922]
  rfl
⟩

def row922_3 : CertifiedMove := ⟨⟨922, 3, 3, .right, 885⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 922 3 (.sep) (.right) 885
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 922)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep922]
  rfl
⟩

def row920_3 : CertifiedMove := ⟨⟨920, 3, 1, .right, 885⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 920 3 (.bit false) (.right) 885
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 920)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep920]
  rfl
⟩

def row902_0 : CertifiedMove := ⟨⟨902, 0, 0, .left, 919⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 902 0 (.blank) (.left) 919
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 902)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep902]
  rfl
⟩

private theorem rep919 : TypedSKSharedLoop.certificate.representative 919 = ⟨14203, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row919_3 : CertifiedMove := ⟨⟨919, 3, 0, .stay, 942⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 919 3 (.blank) (.stay) 942
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 919)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep919]
  rfl
⟩

private theorem rep942 : TypedSKSharedLoop.certificate.representative 942 = ⟨14204, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row942_0 : CertifiedMove := ⟨⟨942, 0, 0, .stay, 956⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 942 0 (.blank) (.stay) 956
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 942)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep942]
  rfl
⟩

private theorem rep956 : TypedSKSharedLoop.certificate.representative 956 = ⟨14209, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row956_0 : CertifiedMove := ⟨⟨956, 0, 0, .left, 970⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 956 0 (.blank) (.left) 970
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 956)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep956]
  rfl
⟩

private theorem rep970 : TypedSKSharedLoop.certificate.representative 970 = ⟨14210, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row970_3 : CertifiedMove := ⟨⟨970, 3, 3, .stay, 990⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 970 3 (.sep) (.stay) 990
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 970)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep970]
  rfl
⟩

private theorem rep990 : TypedSKSharedLoop.certificate.representative 990 = ⟨14211, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row990_3 : CertifiedMove := ⟨⟨990, 3, 3, .left, 990⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 990 3 (.sep) (.left) 990
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 990)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep990]
  rfl
⟩

def row990_1 : CertifiedMove := ⟨⟨990, 1, 1, .left, 990⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 990 1 (.bit false) (.left) 990
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 990)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep990]
  rfl
⟩

def row990_2 : CertifiedMove := ⟨⟨990, 2, 2, .left, 990⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 990 2 (.bit true) (.left) 990
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 990)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep990]
  rfl
⟩

def row990_0 : CertifiedMove := ⟨⟨990, 0, 0, .right, 1004⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 990 0 (.blank) (.right) 1004
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 990)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep990]
  rfl
⟩

private theorem rep1004 : TypedSKSharedLoop.certificate.representative 1004 = ⟨14212, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1004_3 : CertifiedMove := ⟨⟨1004, 3, 3, .stay, 1018⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1004 3 (.sep) (.stay) 1018
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1004)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1004]
  rfl
⟩

private theorem rep1018 : TypedSKSharedLoop.certificate.representative 1018 = ⟨271, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1018_3 : CertifiedMove := ⟨⟨1018, 3, 3, .stay, 1032⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1018 3 (.sep) (.stay) 1032
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1018)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1018]
  rfl
⟩

private theorem rep1032 : TypedSKSharedLoop.certificate.representative 1032 = ⟨1932, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1032_3 : CertifiedMove := ⟨⟨1032, 3, 3, .right, 1046⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1032 3 (.sep) (.right) 1046
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1032)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1032]
  rfl
⟩

private theorem rep1046 : TypedSKSharedLoop.certificate.representative 1046 = ⟨1931, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1046_1 : CertifiedMove := ⟨⟨1046, 1, 1, .stay, 1058⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1046 1 (.bit false) (.stay) 1058
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1046)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1046]
  rfl
⟩

private theorem rep1058 : TypedSKSharedLoop.certificate.representative 1058 = ⟨2407, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1058_1 : CertifiedMove := ⟨⟨1058, 1, 1, .stay, 1073⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1058 1 (.bit false) (.stay) 1073
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1058)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1058]
  rfl
⟩

private theorem rep1073 : TypedSKSharedLoop.certificate.representative 1073 = ⟨14278, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1073_1 : CertifiedMove := ⟨⟨1073, 1, 1, .right, 1089⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1073 1 (.bit false) (.right) 1089
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1073)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1073]
  rfl
⟩

private theorem rep1089 : TypedSKSharedLoop.certificate.representative 1089 = ⟨14279, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1089_1 : CertifiedMove := ⟨⟨1089, 1, 1, .left, 1122⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1089 1 (.bit false) (.left) 1122
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1089)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1089]
  rfl
⟩

private theorem rep1122 : TypedSKSharedLoop.certificate.representative 1122 = ⟨14284, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1122_1 : CertifiedMove := ⟨⟨1122, 1, 1, .right, 1073⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1122 1 (.bit false) (.right) 1073
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1122)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1122]
  rfl
⟩

def row1089_2 : CertifiedMove := ⟨⟨1089, 2, 2, .left, 1123⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1089 2 (.bit true) (.left) 1123
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1089)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1089]
  rfl
⟩

private theorem rep1123 : TypedSKSharedLoop.certificate.representative 1123 = ⟨14285, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1123_1 : CertifiedMove := ⟨⟨1123, 1, 2, .right, 1073⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1123 1 (.bit true) (.right) 1073
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1123)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1123]
  rfl
⟩

def row1073_2 : CertifiedMove := ⟨⟨1073, 2, 2, .right, 1089⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1073 2 (.bit true) (.right) 1089
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1073)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1073]
  rfl
⟩

def row1122_2 : CertifiedMove := ⟨⟨1122, 2, 1, .right, 1073⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1122 2 (.bit false) (.right) 1073
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1122)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1122]
  rfl
⟩

def row1123_2 : CertifiedMove := ⟨⟨1123, 2, 2, .right, 1073⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1123 2 (.bit true) (.right) 1073
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1123)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1123]
  rfl
⟩

def row1089_3 : CertifiedMove := ⟨⟨1089, 3, 3, .left, 1124⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1089 3 (.sep) (.left) 1124
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1089)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1089]
  rfl
⟩

private theorem rep1124 : TypedSKSharedLoop.certificate.representative 1124 = ⟨14286, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1124_1 : CertifiedMove := ⟨⟨1124, 1, 3, .right, 1073⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1124 1 (.sep) (.right) 1073
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1124)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1124]
  rfl
⟩

def row1073_3 : CertifiedMove := ⟨⟨1073, 3, 3, .right, 1089⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1073 3 (.sep) (.right) 1089
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1073)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1073]
  rfl
⟩

def row1123_3 : CertifiedMove := ⟨⟨1123, 3, 2, .right, 1073⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1123 3 (.bit true) (.right) 1073
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1123)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1123]
  rfl
⟩

def row1124_2 : CertifiedMove := ⟨⟨1124, 2, 3, .right, 1073⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1124 2 (.sep) (.right) 1073
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1124)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1124]
  rfl
⟩

def row1124_3 : CertifiedMove := ⟨⟨1124, 3, 3, .right, 1073⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1124 3 (.sep) (.right) 1073
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1124)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1124]
  rfl
⟩

def row1122_3 : CertifiedMove := ⟨⟨1122, 3, 1, .right, 1073⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1122 3 (.bit false) (.right) 1073
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1122)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1122]
  rfl
⟩

def row1089_0 : CertifiedMove := ⟨⟨1089, 0, 0, .left, 1121⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1089 0 (.blank) (.left) 1121
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1089)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1089]
  rfl
⟩

private theorem rep1121 : TypedSKSharedLoop.certificate.representative 1121 = ⟨14281, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1121_3 : CertifiedMove := ⟨⟨1121, 3, 0, .stay, 1156⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1121 3 (.blank) (.stay) 1156
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1121)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1121]
  rfl
⟩

private theorem rep1156 : TypedSKSharedLoop.certificate.representative 1156 = ⟨14282, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1156_0 : CertifiedMove := ⟨⟨1156, 0, 0, .stay, 1179⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1156 0 (.blank) (.stay) 1179
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1156)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1156]
  rfl
⟩

private theorem rep1179 : TypedSKSharedLoop.certificate.representative 1179 = ⟨14287, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1179_0 : CertifiedMove := ⟨⟨1179, 0, 0, .left, 1194⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1179 0 (.blank) (.left) 1194
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1179)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1179]
  rfl
⟩

private theorem rep1194 : TypedSKSharedLoop.certificate.representative 1194 = ⟨14288, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1194_3 : CertifiedMove := ⟨⟨1194, 3, 3, .stay, 1209⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1194 3 (.sep) (.stay) 1209
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1194)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1194]
  rfl
⟩

private theorem rep1209 : TypedSKSharedLoop.certificate.representative 1209 = ⟨14289, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1209_3 : CertifiedMove := ⟨⟨1209, 3, 3, .left, 1209⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1209 3 (.sep) (.left) 1209
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1209)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1209]
  rfl
⟩

def row1209_1 : CertifiedMove := ⟨⟨1209, 1, 1, .left, 1209⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1209 1 (.bit false) (.left) 1209
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1209)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1209]
  rfl
⟩

def row1209_2 : CertifiedMove := ⟨⟨1209, 2, 2, .left, 1209⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1209 2 (.bit true) (.left) 1209
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1209)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1209]
  rfl
⟩

def row1209_0 : CertifiedMove := ⟨⟨1209, 0, 0, .right, 1223⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1209 0 (.blank) (.right) 1223
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1209)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1209]
  rfl
⟩

private theorem rep1223 : TypedSKSharedLoop.certificate.representative 1223 = ⟨14290, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1223_3 : CertifiedMove := ⟨⟨1223, 3, 3, .stay, 1237⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1223 3 (.sep) (.stay) 1237
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1223)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1223]
  rfl
⟩

private theorem rep1237 : TypedSKSharedLoop.certificate.representative 1237 = ⟨277, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1237_3 : CertifiedMove := ⟨⟨1237, 3, 3, .stay, 1254⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1237 3 (.sep) (.stay) 1254
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1237)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1237]
  rfl
⟩

private theorem rep1254 : TypedSKSharedLoop.certificate.representative 1254 = ⟨9949, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1254_3 : CertifiedMove := ⟨⟨1254, 3, 3, .right, 1269⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1254 3 (.sep) (.right) 1269
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1254)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1254]
  rfl
⟩

private theorem rep1269 : TypedSKSharedLoop.certificate.representative 1269 = ⟨9948, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1269_1 : CertifiedMove := ⟨⟨1269, 1, 1, .right, 1269⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1269 1 (.bit false) (.right) 1269
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1269)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1269]
  rfl
⟩

def row1269_2 : CertifiedMove := ⟨⟨1269, 2, 2, .right, 1269⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1269 2 (.bit true) (.right) 1269
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1269)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1269]
  rfl
⟩

def row1269_3 : CertifiedMove := ⟨⟨1269, 3, 3, .right, 1284⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1269 3 (.sep) (.right) 1284
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1269)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1269]
  rfl
⟩

private theorem rep1284 : TypedSKSharedLoop.certificate.representative 1284 = ⟨9947, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1284_2 : CertifiedMove := ⟨⟨1284, 2, 2, .stay, 1304⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1284 2 (.bit true) (.stay) 1304
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1284)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1284]
  rfl
⟩

private theorem rep1304 : TypedSKSharedLoop.certificate.representative 1304 = ⟨9954, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1304_2 : CertifiedMove := ⟨⟨1304, 2, 1, .right, 1323⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1304 2 (.bit false) (.right) 1323
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1304)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1304]
  rfl
⟩

private theorem rep1323 : TypedSKSharedLoop.certificate.representative 1323 = ⟨9955, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1323_1 : CertifiedMove := ⟨⟨1323, 1, 2, .right, 1304⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1323 1 (.bit true) (.right) 1304
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1323)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1323]
  rfl
⟩

def row1323_3 : CertifiedMove := ⟨⟨1323, 3, 2, .right, 1324⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1323 3 (.bit true) (.right) 1324
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1323)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1323]
  rfl
⟩

private theorem rep1324 : TypedSKSharedLoop.certificate.representative 1324 = ⟨9956, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1324_3 : CertifiedMove := ⟨⟨1324, 3, 3, .right, 1324⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1324 3 (.sep) (.right) 1324
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1324)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1324]
  rfl
⟩

def row1324_1 : CertifiedMove := ⟨⟨1324, 1, 3, .right, 1304⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1324 1 (.sep) (.right) 1304
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1324)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1324]
  rfl
⟩

def row1304_3 : CertifiedMove := ⟨⟨1304, 3, 1, .right, 1324⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1304 3 (.bit false) (.right) 1324
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1304)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1304]
  rfl
⟩

def row1324_0 : CertifiedMove := ⟨⟨1324, 0, 3, .stay, 1322⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1324 0 (.sep) (.stay) 1322
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1324)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1324]
  rfl
⟩

private theorem rep1322 : TypedSKSharedLoop.certificate.representative 1322 = ⟨9957, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1322_3 : CertifiedMove := ⟨⟨1322, 3, 3, .stay, 1340⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1322 3 (.sep) (.stay) 1340
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1322)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1322]
  rfl
⟩

private theorem rep1340 : TypedSKSharedLoop.certificate.representative 1340 = ⟨9958, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1340_3 : CertifiedMove := ⟨⟨1340, 3, 3, .left, 1340⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1340 3 (.sep) (.left) 1340
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1340)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1340]
  rfl
⟩

def row1340_1 : CertifiedMove := ⟨⟨1340, 1, 1, .left, 1340⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1340 1 (.bit false) (.left) 1340
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1340)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1340]
  rfl
⟩

def row1340_2 : CertifiedMove := ⟨⟨1340, 2, 2, .left, 1340⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1340 2 (.bit true) (.left) 1340
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1340)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1340]
  rfl
⟩

def row1340_0 : CertifiedMove := ⟨⟨1340, 0, 0, .right, 1352⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1340 0 (.blank) (.right) 1352
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1340)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1340]
  rfl
⟩

private theorem rep1352 : TypedSKSharedLoop.certificate.representative 1352 = ⟨9959, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1352_3 : CertifiedMove := ⟨⟨1352, 3, 3, .stay, 1366⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1352 3 (.sep) (.stay) 1366
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1352)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1352]
  rfl
⟩

private theorem rep1366 : TypedSKSharedLoop.certificate.representative 1366 = ⟨278, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1366_3 : CertifiedMove := ⟨⟨1366, 3, 3, .stay, 1377⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1366 3 (.sep) (.stay) 1377
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1366)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1366]
  rfl
⟩

private theorem rep1377 : TypedSKSharedLoop.certificate.representative 1377 = ⟨1974, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1377_3 : CertifiedMove := ⟨⟨1377, 3, 3, .right, 1388⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1377 3 (.sep) (.right) 1388
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1377)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1377]
  rfl
⟩

private theorem rep1388 : TypedSKSharedLoop.certificate.representative 1388 = ⟨1973, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1388_1 : CertifiedMove := ⟨⟨1388, 1, 1, .stay, 1399⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1388 1 (.bit false) (.stay) 1399
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1388)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1388]
  rfl
⟩

private theorem rep1399 : TypedSKSharedLoop.certificate.representative 1399 = ⟨2414, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1399_1 : CertifiedMove := ⟨⟨1399, 1, 1, .stay, 1413⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1399 1 (.bit false) (.stay) 1413
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1399)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1399]
  rfl
⟩

private theorem rep1413 : TypedSKSharedLoop.certificate.representative 1413 = ⟨14421, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1413_1 : CertifiedMove := ⟨⟨1413, 1, 1, .right, 1427⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1413 1 (.bit false) (.right) 1427
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1413)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1413]
  rfl
⟩

private theorem rep1427 : TypedSKSharedLoop.certificate.representative 1427 = ⟨14422, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1427_1 : CertifiedMove := ⟨⟨1427, 1, 1, .left, 1446⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1427 1 (.bit false) (.left) 1446
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1427)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1427]
  rfl
⟩

private theorem rep1446 : TypedSKSharedLoop.certificate.representative 1446 = ⟨14427, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1446_1 : CertifiedMove := ⟨⟨1446, 1, 1, .right, 1413⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1446 1 (.bit false) (.right) 1413
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1446)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1446]
  rfl
⟩

def row1427_2 : CertifiedMove := ⟨⟨1427, 2, 2, .left, 1447⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1427 2 (.bit true) (.left) 1447
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1427)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1427]
  rfl
⟩

private theorem rep1447 : TypedSKSharedLoop.certificate.representative 1447 = ⟨14428, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1447_1 : CertifiedMove := ⟨⟨1447, 1, 2, .right, 1413⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1447 1 (.bit true) (.right) 1413
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1447)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1447]
  rfl
⟩

def row1413_2 : CertifiedMove := ⟨⟨1413, 2, 2, .right, 1427⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1413 2 (.bit true) (.right) 1427
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1413)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1413]
  rfl
⟩

def row1446_2 : CertifiedMove := ⟨⟨1446, 2, 1, .right, 1413⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1446 2 (.bit false) (.right) 1413
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1446)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1446]
  rfl
⟩

def row1447_2 : CertifiedMove := ⟨⟨1447, 2, 2, .right, 1413⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1447 2 (.bit true) (.right) 1413
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1447)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1447]
  rfl
⟩

def row1427_3 : CertifiedMove := ⟨⟨1427, 3, 3, .left, 1448⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1427 3 (.sep) (.left) 1448
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1427)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1427]
  rfl
⟩

private theorem rep1448 : TypedSKSharedLoop.certificate.representative 1448 = ⟨14429, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1448_1 : CertifiedMove := ⟨⟨1448, 1, 3, .right, 1413⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1448 1 (.sep) (.right) 1413
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1448)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1448]
  rfl
⟩

def row1413_3 : CertifiedMove := ⟨⟨1413, 3, 3, .right, 1427⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1413 3 (.sep) (.right) 1427
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1413)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1413]
  rfl
⟩

def row1446_3 : CertifiedMove := ⟨⟨1446, 3, 1, .right, 1413⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1446 3 (.bit false) (.right) 1413
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1446)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1446]
  rfl
⟩

def row1448_2 : CertifiedMove := ⟨⟨1448, 2, 3, .right, 1413⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1448 2 (.sep) (.right) 1413
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1448)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1448]
  rfl
⟩

def row1448_3 : CertifiedMove := ⟨⟨1448, 3, 3, .right, 1413⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1448 3 (.sep) (.right) 1413
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1448)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1448]
  rfl
⟩

def row1427_0 : CertifiedMove := ⟨⟨1427, 0, 0, .left, 1445⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1427 0 (.blank) (.left) 1445
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1427)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1427]
  rfl
⟩

private theorem rep1445 : TypedSKSharedLoop.certificate.representative 1445 = ⟨14424, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1445_3 : CertifiedMove := ⟨⟨1445, 3, 0, .stay, 1462⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1445 3 (.blank) (.stay) 1462
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1445)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1445]
  rfl
⟩

private theorem rep1462 : TypedSKSharedLoop.certificate.representative 1462 = ⟨14425, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1462_0 : CertifiedMove := ⟨⟨1462, 0, 0, .stay, 1479⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1462 0 (.blank) (.stay) 1479
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1462)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1462]
  rfl
⟩

private theorem rep1479 : TypedSKSharedLoop.certificate.representative 1479 = ⟨14430, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1479_0 : CertifiedMove := ⟨⟨1479, 0, 0, .left, 1489⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1479 0 (.blank) (.left) 1489
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1479)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1479]
  rfl
⟩

private theorem rep1489 : TypedSKSharedLoop.certificate.representative 1489 = ⟨14431, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1489_3 : CertifiedMove := ⟨⟨1489, 3, 3, .stay, 1499⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1489 3 (.sep) (.stay) 1499
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1489)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1489]
  rfl
⟩

private theorem rep1499 : TypedSKSharedLoop.certificate.representative 1499 = ⟨14432, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1499_3 : CertifiedMove := ⟨⟨1499, 3, 3, .left, 1499⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1499 3 (.sep) (.left) 1499
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1499)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1499]
  rfl
⟩

def row1499_1 : CertifiedMove := ⟨⟨1499, 1, 1, .left, 1499⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1499 1 (.bit false) (.left) 1499
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1499)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1499]
  rfl
⟩

def row1499_2 : CertifiedMove := ⟨⟨1499, 2, 2, .left, 1499⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1499 2 (.bit true) (.left) 1499
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1499)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1499]
  rfl
⟩

def row1499_0 : CertifiedMove := ⟨⟨1499, 0, 0, .right, 1508⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1499 0 (.blank) (.right) 1508
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1499)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1499]
  rfl
⟩

private theorem rep1508 : TypedSKSharedLoop.certificate.representative 1508 = ⟨14433, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1508_3 : CertifiedMove := ⟨⟨1508, 3, 3, .stay, 1517⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1508 3 (.sep) (.stay) 1517
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1508)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1508]
  rfl
⟩

private theorem rep1517 : TypedSKSharedLoop.certificate.representative 1517 = ⟨288, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1517_3 : CertifiedMove := ⟨⟨1517, 3, 3, .stay, 1528⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1517 3 (.sep) (.stay) 1528
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1517)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1517]
  rfl
⟩

private theorem rep1528 : TypedSKSharedLoop.certificate.representative 1528 = ⟨10084, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1528_3 : CertifiedMove := ⟨⟨1528, 3, 3, .right, 1536⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1528 3 (.sep) (.right) 1536
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1528)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1528]
  rfl
⟩

private theorem rep1536 : TypedSKSharedLoop.certificate.representative 1536 = ⟨10083, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1536_1 : CertifiedMove := ⟨⟨1536, 1, 1, .right, 1536⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1536 1 (.bit false) (.right) 1536
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1536)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1536]
  rfl
⟩

def row1536_2 : CertifiedMove := ⟨⟨1536, 2, 2, .right, 1536⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1536 2 (.bit true) (.right) 1536
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1536)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1536]
  rfl
⟩

def row1536_3 : CertifiedMove := ⟨⟨1536, 3, 3, .right, 1544⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1536 3 (.sep) (.right) 1544
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1536)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1536]
  rfl
⟩

private theorem rep1544 : TypedSKSharedLoop.certificate.representative 1544 = ⟨10082, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1544_1 : CertifiedMove := ⟨⟨1544, 1, 1, .stay, 1326⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1544 1 (.bit false) (.stay) 1326
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1544)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1544]
  rfl
⟩

private theorem rep1326 : TypedSKSharedLoop.certificate.representative 1326 = ⟨10102, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1326_1 : CertifiedMove := ⟨⟨1326, 1, 1, .right, 1326⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1326 1 (.bit false) (.right) 1326
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1326)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1326]
  rfl
⟩

def row1326_2 : CertifiedMove := ⟨⟨1326, 2, 1, .right, 1305⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1326 2 (.bit false) (.right) 1305
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1326)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1326]
  rfl
⟩

private theorem rep1305 : TypedSKSharedLoop.certificate.representative 1305 = ⟨10103, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1305_1 : CertifiedMove := ⟨⟨1305, 1, 2, .right, 1326⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1305 1 (.bit true) (.right) 1326
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1305)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1305]
  rfl
⟩

def row1305_3 : CertifiedMove := ⟨⟨1305, 3, 2, .right, 1327⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1305 3 (.bit true) (.right) 1327
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1305)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1305]
  rfl
⟩

private theorem rep1327 : TypedSKSharedLoop.certificate.representative 1327 = ⟨10104, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1327_3 : CertifiedMove := ⟨⟨1327, 3, 3, .right, 1327⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1327 3 (.sep) (.right) 1327
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1327)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1327]
  rfl
⟩

def row1327_1 : CertifiedMove := ⟨⟨1327, 1, 3, .right, 1326⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1327 1 (.sep) (.right) 1326
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1327)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1327]
  rfl
⟩

def row1326_3 : CertifiedMove := ⟨⟨1326, 3, 1, .right, 1327⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1326 3 (.bit false) (.right) 1327
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1326)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1326]
  rfl
⟩

def row1327_0 : CertifiedMove := ⟨⟨1327, 0, 3, .stay, 1325⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1327 0 (.sep) (.stay) 1325
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1327)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1327]
  rfl
⟩

private theorem rep1325 : TypedSKSharedLoop.certificate.representative 1325 = ⟨10105, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1325_3 : CertifiedMove := ⟨⟨1325, 3, 3, .stay, 1341⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1325 3 (.sep) (.stay) 1341
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1325)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1325]
  rfl
⟩

private theorem rep1341 : TypedSKSharedLoop.certificate.representative 1341 = ⟨10106, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1341_3 : CertifiedMove := ⟨⟨1341, 3, 3, .left, 1341⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1341 3 (.sep) (.left) 1341
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1341)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1341]
  rfl
⟩

def row1341_1 : CertifiedMove := ⟨⟨1341, 1, 1, .left, 1341⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1341 1 (.bit false) (.left) 1341
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1341)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1341]
  rfl
⟩

def row1341_2 : CertifiedMove := ⟨⟨1341, 2, 2, .left, 1341⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1341 2 (.bit true) (.left) 1341
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1341)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1341]
  rfl
⟩

def row1341_0 : CertifiedMove := ⟨⟨1341, 0, 0, .right, 1353⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1341 0 (.blank) (.right) 1353
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1341)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1341]
  rfl
⟩

private theorem rep1353 : TypedSKSharedLoop.certificate.representative 1353 = ⟨10107, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1353_3 : CertifiedMove := ⟨⟨1353, 3, 3, .stay, 1367⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1353 3 (.sep) (.stay) 1367
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1353)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1353]
  rfl
⟩

private theorem rep1367 : TypedSKSharedLoop.certificate.representative 1367 = ⟨283, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1367_3 : CertifiedMove := ⟨⟨1367, 3, 3, .stay, 1378⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1367 3 (.sep) (.stay) 1378
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1367)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1367]
  rfl
⟩

private theorem rep1378 : TypedSKSharedLoop.certificate.representative 1378 = ⟨10016, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1378_3 : CertifiedMove := ⟨⟨1378, 3, 3, .right, 1389⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1378 3 (.sep) (.right) 1389
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1378)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1378]
  rfl
⟩

private theorem rep1389 : TypedSKSharedLoop.certificate.representative 1389 = ⟨10015, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1389_1 : CertifiedMove := ⟨⟨1389, 1, 1, .right, 1389⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1389 1 (.bit false) (.right) 1389
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1389)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1389]
  rfl
⟩

def row1389_2 : CertifiedMove := ⟨⟨1389, 2, 2, .right, 1389⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1389 2 (.bit true) (.right) 1389
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1389)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1389]
  rfl
⟩

def row1389_3 : CertifiedMove := ⟨⟨1389, 3, 3, .right, 1400⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1389 3 (.sep) (.right) 1400
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1389)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1389]
  rfl
⟩

private theorem rep1400 : TypedSKSharedLoop.certificate.representative 1400 = ⟨10014, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1400_1 : CertifiedMove := ⟨⟨1400, 1, 1, .stay, 1415⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1400 1 (.bit false) (.stay) 1415
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1400)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1400]
  rfl
⟩

private theorem rep1415 : TypedSKSharedLoop.certificate.representative 1415 = ⟨10022, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1415_1 : CertifiedMove := ⟨⟨1415, 1, 2, .right, 1412⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1415 1 (.bit true) (.right) 1412
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1415)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1415]
  rfl
⟩

private theorem rep1412 : TypedSKSharedLoop.certificate.representative 1412 = ⟨10008, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1412_1 : CertifiedMove := ⟨⟨1412, 1, 1, .right, 1412⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1412 1 (.bit false) (.right) 1412
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1412)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1412]
  rfl
⟩

def row1412_2 : CertifiedMove := ⟨⟨1412, 2, 1, .right, 1415⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1412 2 (.bit false) (.right) 1415
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1412)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1412]
  rfl
⟩

def row1415_3 : CertifiedMove := ⟨⟨1415, 3, 2, .right, 1426⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1415 3 (.bit true) (.right) 1426
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1415)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1415]
  rfl
⟩

private theorem rep1426 : TypedSKSharedLoop.certificate.representative 1426 = ⟨10010, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1426_3 : CertifiedMove := ⟨⟨1426, 3, 3, .right, 1426⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1426 3 (.sep) (.right) 1426
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1426)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1426]
  rfl
⟩

def row1426_1 : CertifiedMove := ⟨⟨1426, 1, 3, .right, 1412⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1426 1 (.sep) (.right) 1412
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1426)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1426]
  rfl
⟩

def row1412_3 : CertifiedMove := ⟨⟨1412, 3, 1, .right, 1426⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1412 3 (.bit false) (.right) 1426
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1412)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1412]
  rfl
⟩

def row1426_0 : CertifiedMove := ⟨⟨1426, 0, 3, .stay, 1425⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1426 0 (.sep) (.stay) 1425
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1426)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1426]
  rfl
⟩

private theorem rep1425 : TypedSKSharedLoop.certificate.representative 1425 = ⟨10011, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1425_3 : CertifiedMove := ⟨⟨1425, 3, 3, .stay, 1444⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1425 3 (.sep) (.stay) 1444
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1425)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1425]
  rfl
⟩

private theorem rep1444 : TypedSKSharedLoop.certificate.representative 1444 = ⟨10012, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1444_3 : CertifiedMove := ⟨⟨1444, 3, 3, .left, 1444⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1444 3 (.sep) (.left) 1444
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1444)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1444]
  rfl
⟩

def row1444_1 : CertifiedMove := ⟨⟨1444, 1, 1, .left, 1444⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1444 1 (.bit false) (.left) 1444
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1444)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1444]
  rfl
⟩

def row1444_2 : CertifiedMove := ⟨⟨1444, 2, 2, .left, 1444⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1444 2 (.bit true) (.left) 1444
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1444)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1444]
  rfl
⟩

def row1444_0 : CertifiedMove := ⟨⟨1444, 0, 0, .right, 1461⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1444 0 (.blank) (.right) 1461
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1444)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1444]
  rfl
⟩

private theorem rep1461 : TypedSKSharedLoop.certificate.representative 1461 = ⟨10013, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1461_3 : CertifiedMove := ⟨⟨1461, 3, 3, .stay, 1478⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1461 3 (.sep) (.stay) 1478
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1461)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1461]
  rfl
⟩

private theorem rep1478 : TypedSKSharedLoop.certificate.representative 1478 = ⟨280, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1478_3 : CertifiedMove := ⟨⟨1478, 3, 3, .stay, 606⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1478 3 (.sep) (.stay) 606
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1478)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1478]
  rfl
⟩

private theorem rep613 : TypedSKSharedLoop.certificate.representative 613 = ⟨9651, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row613_1 : CertifiedMove := ⟨⟨613, 1, 1, .right, 613⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 613 1 (.bit false) (.right) 613
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 613)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep613]
  rfl
⟩

def row613_2 : CertifiedMove := ⟨⟨613, 2, 2, .right, 613⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 613 2 (.bit true) (.right) 613
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 613)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep613]
  rfl
⟩

private theorem rep622 : TypedSKSharedLoop.certificate.representative 622 = ⟨9650, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row622_2 : CertifiedMove := ⟨⟨622, 2, 2, .stay, 629⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 622 2 (.bit true) (.stay) 629
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 622)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep622]
  rfl
⟩

private theorem rep629 : TypedSKSharedLoop.certificate.representative 629 = ⟨9657, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row629_1 : CertifiedMove := ⟨⟨629, 1, 1, .right, 629⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 629 1 (.bit false) (.right) 629
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 629)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep629]
  rfl
⟩

def row1284_1 : CertifiedMove := ⟨⟨1284, 1, 1, .stay, 1304⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1284 1 (.bit false) (.stay) 1304
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1284)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1284]
  rfl
⟩

def row1304_1 : CertifiedMove := ⟨⟨1304, 1, 1, .right, 1304⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1304 1 (.bit false) (.right) 1304
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1304)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1304]
  rfl
⟩

def row1388_2 : CertifiedMove := ⟨⟨1388, 2, 2, .stay, 1399⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1388 2 (.bit true) (.stay) 1399
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1388)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1388]
  rfl
⟩

def row1399_2 : CertifiedMove := ⟨⟨1399, 2, 2, .stay, 1414⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1399 2 (.bit true) (.stay) 1414
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1399)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1399]
  rfl
⟩

private theorem rep1414 : TypedSKSharedLoop.certificate.representative 1414 = ⟨14304, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1414_2 : CertifiedMove := ⟨⟨1414, 2, 2, .right, 1428⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1414 2 (.bit true) (.right) 1428
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1414)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1414]
  rfl
⟩

private theorem rep1428 : TypedSKSharedLoop.certificate.representative 1428 = ⟨14305, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1428_1 : CertifiedMove := ⟨⟨1428, 1, 1, .left, 1450⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1428 1 (.bit false) (.left) 1450
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1428)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1428]
  rfl
⟩

private theorem rep1450 : TypedSKSharedLoop.certificate.representative 1450 = ⟨14310, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1450_2 : CertifiedMove := ⟨⟨1450, 2, 1, .right, 1414⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1450 2 (.bit false) (.right) 1414
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1450)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1450]
  rfl
⟩

def row1414_1 : CertifiedMove := ⟨⟨1414, 1, 1, .right, 1428⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1414 1 (.bit false) (.right) 1428
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1414)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1414]
  rfl
⟩

def row1428_2 : CertifiedMove := ⟨⟨1428, 2, 2, .left, 1451⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1428 2 (.bit true) (.left) 1451
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1428)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1428]
  rfl
⟩

private theorem rep1451 : TypedSKSharedLoop.certificate.representative 1451 = ⟨14311, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1451_1 : CertifiedMove := ⟨⟨1451, 1, 2, .right, 1414⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1451 1 (.bit true) (.right) 1414
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1451)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1451]
  rfl
⟩

def row1451_2 : CertifiedMove := ⟨⟨1451, 2, 2, .right, 1414⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1451 2 (.bit true) (.right) 1414
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1451)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1451]
  rfl
⟩

def row1450_1 : CertifiedMove := ⟨⟨1450, 1, 1, .right, 1414⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1450 1 (.bit false) (.right) 1414
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1450)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1450]
  rfl
⟩

def row1428_3 : CertifiedMove := ⟨⟨1428, 3, 3, .left, 1452⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1428 3 (.sep) (.left) 1452
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1428)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1428]
  rfl
⟩

private theorem rep1452 : TypedSKSharedLoop.certificate.representative 1452 = ⟨14312, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1452_1 : CertifiedMove := ⟨⟨1452, 1, 3, .right, 1414⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1452 1 (.sep) (.right) 1414
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1452)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1452]
  rfl
⟩

def row1414_3 : CertifiedMove := ⟨⟨1414, 3, 3, .right, 1428⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1414 3 (.sep) (.right) 1428
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1414)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1414]
  rfl
⟩

def row1450_3 : CertifiedMove := ⟨⟨1450, 3, 1, .right, 1414⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1450 3 (.bit false) (.right) 1414
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1450)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1450]
  rfl
⟩

def row1452_2 : CertifiedMove := ⟨⟨1452, 2, 3, .right, 1414⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1452 2 (.sep) (.right) 1414
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1452)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1452]
  rfl
⟩

def row1452_3 : CertifiedMove := ⟨⟨1452, 3, 3, .right, 1414⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1452 3 (.sep) (.right) 1414
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1452)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1452]
  rfl
⟩

def row1428_0 : CertifiedMove := ⟨⟨1428, 0, 0, .left, 1449⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1428 0 (.blank) (.left) 1449
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1428)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1428]
  rfl
⟩

private theorem rep1449 : TypedSKSharedLoop.certificate.representative 1449 = ⟨14307, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1449_3 : CertifiedMove := ⟨⟨1449, 3, 0, .stay, 1463⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1449 3 (.blank) (.stay) 1463
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1449)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1449]
  rfl
⟩

private theorem rep1463 : TypedSKSharedLoop.certificate.representative 1463 = ⟨14308, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1463_0 : CertifiedMove := ⟨⟨1463, 0, 0, .stay, 1480⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1463 0 (.blank) (.stay) 1480
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1463)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1463]
  rfl
⟩

private theorem rep1480 : TypedSKSharedLoop.certificate.representative 1480 = ⟨14313, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1480_0 : CertifiedMove := ⟨⟨1480, 0, 0, .left, 1490⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1480 0 (.blank) (.left) 1490
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1480)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1480]
  rfl
⟩

private theorem rep1490 : TypedSKSharedLoop.certificate.representative 1490 = ⟨14314, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1490_3 : CertifiedMove := ⟨⟨1490, 3, 3, .stay, 1500⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1490 3 (.sep) (.stay) 1500
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1490)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1490]
  rfl
⟩

private theorem rep1500 : TypedSKSharedLoop.certificate.representative 1500 = ⟨14315, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1500_3 : CertifiedMove := ⟨⟨1500, 3, 3, .left, 1500⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1500 3 (.sep) (.left) 1500
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1500)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1500]
  rfl
⟩

def row1500_1 : CertifiedMove := ⟨⟨1500, 1, 1, .left, 1500⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1500 1 (.bit false) (.left) 1500
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1500)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1500]
  rfl
⟩

def row1500_2 : CertifiedMove := ⟨⟨1500, 2, 2, .left, 1500⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1500 2 (.bit true) (.left) 1500
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1500)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1500]
  rfl
⟩

def row1500_0 : CertifiedMove := ⟨⟨1500, 0, 0, .right, 1509⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1500 0 (.blank) (.right) 1509
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1500)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1500]
  rfl
⟩

private theorem rep1509 : TypedSKSharedLoop.certificate.representative 1509 = ⟨14316, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1509_3 : CertifiedMove := ⟨⟨1509, 3, 3, .stay, 1518⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1509 3 (.sep) (.stay) 1518
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1509)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1509]
  rfl
⟩

private theorem rep1518 : TypedSKSharedLoop.certificate.representative 1518 = ⟨279, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1518_3 : CertifiedMove := ⟨⟨1518, 3, 3, .stay, 1529⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1518 3 (.sep) (.stay) 1529
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1518)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1518]
  rfl
⟩

private theorem rep1529 : TypedSKSharedLoop.certificate.representative 1529 = ⟨9962, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1529_3 : CertifiedMove := ⟨⟨1529, 3, 3, .right, 1537⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1529 3 (.sep) (.right) 1537
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1529)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1529]
  rfl
⟩

private theorem rep1537 : TypedSKSharedLoop.certificate.representative 1537 = ⟨9961, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1537_1 : CertifiedMove := ⟨⟨1537, 1, 1, .right, 1537⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1537 1 (.bit false) (.right) 1537
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1537)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1537]
  rfl
⟩

def row1537_2 : CertifiedMove := ⟨⟨1537, 2, 2, .right, 1537⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1537 2 (.bit true) (.right) 1537
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1537)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1537]
  rfl
⟩

def row1537_3 : CertifiedMove := ⟨⟨1537, 3, 3, .right, 1545⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1537 3 (.sep) (.right) 1545
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1537)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1537]
  rfl
⟩

private theorem rep1545 : TypedSKSharedLoop.certificate.representative 1545 = ⟨9960, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1545_1 : CertifiedMove := ⟨⟨1545, 1, 1, .stay, 1323⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1545 1 (.bit false) (.stay) 1323
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1545)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1545]
  rfl
⟩

def row1447_3 : CertifiedMove := ⟨⟨1447, 3, 2, .right, 1413⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1447 3 (.bit true) (.right) 1413
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1447)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1447]
  rfl
⟩

def row1544_2 : CertifiedMove := ⟨⟨1544, 2, 2, .stay, 1326⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1544 2 (.bit true) (.stay) 1326
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1544)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1544]
  rfl
⟩

private theorem rep751 : TypedSKSharedLoop.certificate.representative 751 = ⟨14182, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row751_2 : CertifiedMove := ⟨⟨751, 2, 3, .right, 709⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 751 2 (.sep) (.right) 709
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 751)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep751]
  rfl
⟩

private theorem rep855 : TypedSKSharedLoop.certificate.representative 855 = ⟨1919, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row855_2 : CertifiedMove := ⟨⟨855, 2, 2, .stay, 867⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 855 2 (.bit true) (.stay) 867
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 855)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep855]
  rfl
⟩

private theorem rep867 : TypedSKSharedLoop.certificate.representative 867 = ⟨2405, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row867_2 : CertifiedMove := ⟨⟨867, 2, 2, .stay, 887⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 867 2 (.bit true) (.stay) 887
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 867)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep867]
  rfl
⟩

private theorem rep887 : TypedSKSharedLoop.certificate.representative 887 = ⟨14226, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row887_2 : CertifiedMove := ⟨⟨887, 2, 2, .right, 904⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 887 2 (.bit true) (.right) 904
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 887)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep887]
  rfl
⟩

private theorem rep904 : TypedSKSharedLoop.certificate.representative 904 = ⟨14227, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row904_2 : CertifiedMove := ⟨⟨904, 2, 2, .left, 929⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 904 2 (.bit true) (.left) 929
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 904)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep904]
  rfl
⟩

private theorem rep929 : TypedSKSharedLoop.certificate.representative 929 = ⟨14233, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row929_2 : CertifiedMove := ⟨⟨929, 2, 2, .right, 887⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 929 2 (.bit true) (.right) 887
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 929)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep929]
  rfl
⟩

def row904_1 : CertifiedMove := ⟨⟨904, 1, 1, .left, 928⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 904 1 (.bit false) (.left) 928
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 904)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep904]
  rfl
⟩

private theorem rep928 : TypedSKSharedLoop.certificate.representative 928 = ⟨14232, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row928_2 : CertifiedMove := ⟨⟨928, 2, 1, .right, 887⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 928 2 (.bit false) (.right) 887
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 928)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep928]
  rfl
⟩

def row887_1 : CertifiedMove := ⟨⟨887, 1, 1, .right, 904⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 887 1 (.bit false) (.right) 904
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 887)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep887]
  rfl
⟩

def row928_1 : CertifiedMove := ⟨⟨928, 1, 1, .right, 887⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 928 1 (.bit false) (.right) 887
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 928)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep928]
  rfl
⟩

def row929_1 : CertifiedMove := ⟨⟨929, 1, 2, .right, 887⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 929 1 (.bit true) (.right) 887
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 929)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep929]
  rfl
⟩

def row904_3 : CertifiedMove := ⟨⟨904, 3, 3, .left, 930⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 904 3 (.sep) (.left) 930
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 904)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep904]
  rfl
⟩

private theorem rep930 : TypedSKSharedLoop.certificate.representative 930 = ⟨14234, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row930_1 : CertifiedMove := ⟨⟨930, 1, 3, .right, 887⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 930 1 (.sep) (.right) 887
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 930)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep930]
  rfl
⟩

def row887_3 : CertifiedMove := ⟨⟨887, 3, 3, .right, 904⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 887 3 (.sep) (.right) 904
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 887)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep887]
  rfl
⟩

def row928_3 : CertifiedMove := ⟨⟨928, 3, 1, .right, 887⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 928 3 (.bit false) (.right) 887
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 928)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep928]
  rfl
⟩

def row930_2 : CertifiedMove := ⟨⟨930, 2, 3, .right, 887⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 930 2 (.sep) (.right) 887
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 930)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep930]
  rfl
⟩

def row930_3 : CertifiedMove := ⟨⟨930, 3, 3, .right, 887⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 930 3 (.sep) (.right) 887
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 930)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep930]
  rfl
⟩

def row904_0 : CertifiedMove := ⟨⟨904, 0, 0, .left, 927⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 904 0 (.blank) (.left) 927
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 904)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep904]
  rfl
⟩

private theorem rep927 : TypedSKSharedLoop.certificate.representative 927 = ⟨14229, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row927_3 : CertifiedMove := ⟨⟨927, 3, 0, .stay, 944⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 927 3 (.blank) (.stay) 944
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 927)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep927]
  rfl
⟩

private theorem rep944 : TypedSKSharedLoop.certificate.representative 944 = ⟨14230, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row944_0 : CertifiedMove := ⟨⟨944, 0, 0, .stay, 958⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 944 0 (.blank) (.stay) 958
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 944)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep944]
  rfl
⟩

private theorem rep958 : TypedSKSharedLoop.certificate.representative 958 = ⟨14235, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row958_0 : CertifiedMove := ⟨⟨958, 0, 0, .left, 972⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 958 0 (.blank) (.left) 972
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 958)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep958]
  rfl
⟩

private theorem rep972 : TypedSKSharedLoop.certificate.representative 972 = ⟨14236, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row972_3 : CertifiedMove := ⟨⟨972, 3, 3, .stay, 992⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 972 3 (.sep) (.stay) 992
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 972)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep972]
  rfl
⟩

private theorem rep992 : TypedSKSharedLoop.certificate.representative 992 = ⟨14237, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row992_3 : CertifiedMove := ⟨⟨992, 3, 3, .left, 992⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 992 3 (.sep) (.left) 992
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 992)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep992]
  rfl
⟩

def row992_1 : CertifiedMove := ⟨⟨992, 1, 1, .left, 992⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 992 1 (.bit false) (.left) 992
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 992)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep992]
  rfl
⟩

def row992_2 : CertifiedMove := ⟨⟨992, 2, 2, .left, 992⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 992 2 (.bit true) (.left) 992
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 992)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep992]
  rfl
⟩

def row992_0 : CertifiedMove := ⟨⟨992, 0, 0, .right, 1006⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 992 0 (.blank) (.right) 1006
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 992)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep992]
  rfl
⟩

private theorem rep1006 : TypedSKSharedLoop.certificate.representative 1006 = ⟨14238, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1006_3 : CertifiedMove := ⟨⟨1006, 3, 3, .stay, 1020⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1006 3 (.sep) (.stay) 1020
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1006)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1006]
  rfl
⟩

private theorem rep1020 : TypedSKSharedLoop.certificate.representative 1020 = ⟨273, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1020_3 : CertifiedMove := ⟨⟨1020, 3, 3, .stay, 1034⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1020 3 (.sep) (.stay) 1034
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1020)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1020]
  rfl
⟩

private theorem rep1034 : TypedSKSharedLoop.certificate.representative 1034 = ⟨1944, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1034_3 : CertifiedMove := ⟨⟨1034, 3, 3, .right, 1048⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1034 3 (.sep) (.right) 1048
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1034)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1034]
  rfl
⟩

private theorem rep1048 : TypedSKSharedLoop.certificate.representative 1048 = ⟨1943, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1048_2 : CertifiedMove := ⟨⟨1048, 2, 2, .stay, 1060⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1048 2 (.bit true) (.stay) 1060
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1048)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1048]
  rfl
⟩

private theorem rep1060 : TypedSKSharedLoop.certificate.representative 1060 = ⟨2409, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1060_2 : CertifiedMove := ⟨⟨1060, 2, 2, .stay, 1078⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1060 2 (.bit true) (.stay) 1078
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1060)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1060]
  rfl
⟩

private theorem rep1078 : TypedSKSharedLoop.certificate.representative 1078 = ⟨14486, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1078_2 : CertifiedMove := ⟨⟨1078, 2, 2, .right, 1094⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1078 2 (.bit true) (.right) 1094
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1078)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1078]
  rfl
⟩

private theorem rep1094 : TypedSKSharedLoop.certificate.representative 1094 = ⟨14487, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1094_1 : CertifiedMove := ⟨⟨1094, 1, 1, .left, 1142⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1094 1 (.bit false) (.left) 1142
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1094)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1094]
  rfl
⟩

private theorem rep1142 : TypedSKSharedLoop.certificate.representative 1142 = ⟨14492, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1142_2 : CertifiedMove := ⟨⟨1142, 2, 1, .right, 1078⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1142 2 (.bit false) (.right) 1078
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1142)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1142]
  rfl
⟩

def row1078_1 : CertifiedMove := ⟨⟨1078, 1, 1, .right, 1094⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1078 1 (.bit false) (.right) 1094
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1078)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1078]
  rfl
⟩

def row1142_1 : CertifiedMove := ⟨⟨1142, 1, 1, .right, 1078⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1142 1 (.bit false) (.right) 1078
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1142)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1142]
  rfl
⟩

def row1094_2 : CertifiedMove := ⟨⟨1094, 2, 2, .left, 1143⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1094 2 (.bit true) (.left) 1143
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1094)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1094]
  rfl
⟩

private theorem rep1143 : TypedSKSharedLoop.certificate.representative 1143 = ⟨14493, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1143_1 : CertifiedMove := ⟨⟨1143, 1, 2, .right, 1078⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1143 1 (.bit true) (.right) 1078
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1143)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1143]
  rfl
⟩

def row1143_2 : CertifiedMove := ⟨⟨1143, 2, 2, .right, 1078⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1143 2 (.bit true) (.right) 1078
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1143)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1143]
  rfl
⟩

def row1094_3 : CertifiedMove := ⟨⟨1094, 3, 3, .left, 1144⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1094 3 (.sep) (.left) 1144
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1094)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1094]
  rfl
⟩

private theorem rep1144 : TypedSKSharedLoop.certificate.representative 1144 = ⟨14494, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1144_1 : CertifiedMove := ⟨⟨1144, 1, 3, .right, 1078⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1144 1 (.sep) (.right) 1078
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1144)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1144]
  rfl
⟩

def row1078_3 : CertifiedMove := ⟨⟨1078, 3, 3, .right, 1094⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1078 3 (.sep) (.right) 1094
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1078)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1078]
  rfl
⟩

def row1142_3 : CertifiedMove := ⟨⟨1142, 3, 1, .right, 1078⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1142 3 (.bit false) (.right) 1078
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1142)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1142]
  rfl
⟩

def row1144_2 : CertifiedMove := ⟨⟨1144, 2, 3, .right, 1078⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1144 2 (.sep) (.right) 1078
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1144)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1144]
  rfl
⟩

def row1144_3 : CertifiedMove := ⟨⟨1144, 3, 3, .right, 1078⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1144 3 (.sep) (.right) 1078
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1144)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1144]
  rfl
⟩

def row1094_0 : CertifiedMove := ⟨⟨1094, 0, 0, .left, 1141⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1094 0 (.blank) (.left) 1141
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1094)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1094]
  rfl
⟩

private theorem rep1141 : TypedSKSharedLoop.certificate.representative 1141 = ⟨14489, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1141_3 : CertifiedMove := ⟨⟨1141, 3, 0, .stay, 1161⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1141 3 (.blank) (.stay) 1161
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1141)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1141]
  rfl
⟩

private theorem rep1161 : TypedSKSharedLoop.certificate.representative 1161 = ⟨14490, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1161_0 : CertifiedMove := ⟨⟨1161, 0, 0, .stay, 1184⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1161 0 (.blank) (.stay) 1184
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1161)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1161]
  rfl
⟩

private theorem rep1184 : TypedSKSharedLoop.certificate.representative 1184 = ⟨14495, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1184_0 : CertifiedMove := ⟨⟨1184, 0, 0, .left, 1199⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1184 0 (.blank) (.left) 1199
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1184)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1184]
  rfl
⟩

private theorem rep1199 : TypedSKSharedLoop.certificate.representative 1199 = ⟨14496, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1199_3 : CertifiedMove := ⟨⟨1199, 3, 3, .stay, 1214⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1199 3 (.sep) (.stay) 1214
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1199)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1199]
  rfl
⟩

private theorem rep1214 : TypedSKSharedLoop.certificate.representative 1214 = ⟨14497, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1214_3 : CertifiedMove := ⟨⟨1214, 3, 3, .left, 1214⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1214 3 (.sep) (.left) 1214
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1214)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1214]
  rfl
⟩

def row1214_1 : CertifiedMove := ⟨⟨1214, 1, 1, .left, 1214⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1214 1 (.bit false) (.left) 1214
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1214)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1214]
  rfl
⟩

def row1214_2 : CertifiedMove := ⟨⟨1214, 2, 2, .left, 1214⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1214 2 (.bit true) (.left) 1214
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1214)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1214]
  rfl
⟩

def row1214_0 : CertifiedMove := ⟨⟨1214, 0, 0, .right, 1228⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1214 0 (.blank) (.right) 1228
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1214)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1214]
  rfl
⟩

private theorem rep1228 : TypedSKSharedLoop.certificate.representative 1228 = ⟨14498, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1228_3 : CertifiedMove := ⟨⟨1228, 3, 3, .stay, 1242⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1228 3 (.sep) (.stay) 1242
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1228)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1228]
  rfl
⟩

private theorem rep1242 : TypedSKSharedLoop.certificate.representative 1242 = ⟨293, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1242_3 : CertifiedMove := ⟨⟨1242, 3, 3, .stay, 1259⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1242 3 (.sep) (.stay) 1259
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1242)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1242]
  rfl
⟩

private theorem rep1259 : TypedSKSharedLoop.certificate.representative 1259 = ⟨10151, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1259_3 : CertifiedMove := ⟨⟨1259, 3, 3, .right, 1274⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1259 3 (.sep) (.right) 1274
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1259)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1259]
  rfl
⟩

private theorem rep1274 : TypedSKSharedLoop.certificate.representative 1274 = ⟨10150, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1274_1 : CertifiedMove := ⟨⟨1274, 1, 1, .right, 1274⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1274 1 (.bit false) (.right) 1274
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1274)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1274]
  rfl
⟩

def row1274_2 : CertifiedMove := ⟨⟨1274, 2, 2, .right, 1274⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1274 2 (.bit true) (.right) 1274
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1274)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1274]
  rfl
⟩

def row1274_3 : CertifiedMove := ⟨⟨1274, 3, 3, .right, 1289⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1274 3 (.sep) (.right) 1289
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1274)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1274]
  rfl
⟩

private theorem rep1289 : TypedSKSharedLoop.certificate.representative 1289 = ⟨10149, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1289_1 : CertifiedMove := ⟨⟨1289, 1, 1, .stay, 1309⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1289 1 (.bit false) (.stay) 1309
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1289)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1289]
  rfl
⟩

private theorem rep1309 : TypedSKSharedLoop.certificate.representative 1309 = ⟨10157, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1309_1 : CertifiedMove := ⟨⟨1309, 1, 2, .right, 1308⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1309 1 (.bit true) (.right) 1308
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1309)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1309]
  rfl
⟩

private theorem rep1308 : TypedSKSharedLoop.certificate.representative 1308 = ⟨10143, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1308_2 : CertifiedMove := ⟨⟨1308, 2, 1, .right, 1309⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1308 2 (.bit false) (.right) 1309
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1308)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1308]
  rfl
⟩

def row1308_1 : CertifiedMove := ⟨⟨1308, 1, 1, .right, 1308⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1308 1 (.bit false) (.right) 1308
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1308)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1308]
  rfl
⟩

def row1309_3 : CertifiedMove := ⟨⟨1309, 3, 2, .right, 1331⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1309 3 (.bit true) (.right) 1331
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1309)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1309]
  rfl
⟩

private theorem rep1331 : TypedSKSharedLoop.certificate.representative 1331 = ⟨10145, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1331_3 : CertifiedMove := ⟨⟨1331, 3, 3, .right, 1331⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1331 3 (.sep) (.right) 1331
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1331)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1331]
  rfl
⟩

def row1331_1 : CertifiedMove := ⟨⟨1331, 1, 3, .right, 1308⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1331 1 (.sep) (.right) 1308
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1331)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1331]
  rfl
⟩

def row1308_3 : CertifiedMove := ⟨⟨1308, 3, 1, .right, 1331⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1308 3 (.bit false) (.right) 1331
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1308)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1308]
  rfl
⟩

def row1331_0 : CertifiedMove := ⟨⟨1331, 0, 3, .stay, 1330⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1331 0 (.sep) (.stay) 1330
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1331)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1331]
  rfl
⟩

private theorem rep1330 : TypedSKSharedLoop.certificate.representative 1330 = ⟨10146, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1330_3 : CertifiedMove := ⟨⟨1330, 3, 3, .stay, 1343⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1330 3 (.sep) (.stay) 1343
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1330)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1330]
  rfl
⟩

private theorem rep1343 : TypedSKSharedLoop.certificate.representative 1343 = ⟨10147, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1343_3 : CertifiedMove := ⟨⟨1343, 3, 3, .left, 1343⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1343 3 (.sep) (.left) 1343
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1343)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1343]
  rfl
⟩

def row1343_1 : CertifiedMove := ⟨⟨1343, 1, 1, .left, 1343⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1343 1 (.bit false) (.left) 1343
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1343)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1343]
  rfl
⟩

def row1343_2 : CertifiedMove := ⟨⟨1343, 2, 2, .left, 1343⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1343 2 (.bit true) (.left) 1343
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1343)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1343]
  rfl
⟩

def row1343_0 : CertifiedMove := ⟨⟨1343, 0, 0, .right, 1355⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1343 0 (.blank) (.right) 1355
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1343)
    (symbolOfCode 0)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1343]
  rfl
⟩

private theorem rep1355 : TypedSKSharedLoop.certificate.representative 1355 = ⟨10148, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1355_3 : CertifiedMove := ⟨⟨1355, 3, 3, .stay, 1369⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1355 3 (.sep) (.stay) 1369
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1355)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1355]
  rfl
⟩

private theorem rep1369 : TypedSKSharedLoop.certificate.representative 1369 = ⟨285, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1369_3 : CertifiedMove := ⟨⟨1369, 3, 3, .stay, 1380⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1369 3 (.sep) (.stay) 1380
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1369)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1369]
  rfl
⟩

private theorem rep1380 : TypedSKSharedLoop.certificate.representative 1380 = ⟨10043, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1380_3 : CertifiedMove := ⟨⟨1380, 3, 3, .right, 1391⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1380 3 (.sep) (.right) 1391
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1380)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1380]
  rfl
⟩

private theorem rep1391 : TypedSKSharedLoop.certificate.representative 1391 = ⟨10042, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1391_1 : CertifiedMove := ⟨⟨1391, 1, 1, .right, 1391⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1391 1 (.bit false) (.right) 1391
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1391)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1391]
  rfl
⟩

def row1391_2 : CertifiedMove := ⟨⟨1391, 2, 2, .right, 1391⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1391 2 (.bit true) (.right) 1391
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1391)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1391]
  rfl
⟩

def row1391_3 : CertifiedMove := ⟨⟨1391, 3, 3, .right, 1402⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1391 3 (.sep) (.right) 1402
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1391)
    (symbolOfCode 3)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1391]
  rfl
⟩

private theorem rep1402 : TypedSKSharedLoop.certificate.representative 1402 = ⟨10041, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1402_2 : CertifiedMove := ⟨⟨1402, 2, 2, .stay, 1417⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1402 2 (.bit true) (.stay) 1417
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1402)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1402]
  rfl
⟩

private theorem rep1417 : TypedSKSharedLoop.certificate.representative 1417 = ⟨10049, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1417_2 : CertifiedMove := ⟨⟨1417, 2, 2, .right, 1417⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1417 2 (.bit true) (.right) 1417
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1417)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1417]
  rfl
⟩

def row1417_1 : CertifiedMove := ⟨⟨1417, 1, 2, .right, 1416⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1417 1 (.bit true) (.right) 1416
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1417)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1417]
  rfl
⟩

private theorem rep1416 : TypedSKSharedLoop.certificate.representative 1416 = ⟨10035, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1416_1 : CertifiedMove := ⟨⟨1416, 1, 1, .right, 1416⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1416 1 (.bit false) (.right) 1416
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1416)
    (symbolOfCode 1)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1416]
  rfl
⟩

private theorem rep1510 : TypedSKSharedLoop.certificate.representative 1510 = ⟨9663, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row1510_2 : CertifiedMove := ⟨⟨1510, 2, 2, .stay, 637⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 1510 2 (.bit true) (.stay) 637
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 1510)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep1510]
  rfl
⟩

private theorem rep637 : TypedSKSharedLoop.certificate.representative 637 = ⟨9658, by decide +kernel⟩ := by
  apply Fin.ext
  decide +kernel

def row637_2 : CertifiedMove := ⟨⟨637, 2, 2, .right, 637⟩, by
  apply compile_cell_move TypedSKSharedLoop.compact (by decide) 637 2 (.bit true) (.right) 637
  change (TypedSKSharedLoop.original.code (TypedSKSharedLoop.certificate.representative 637)
    (symbolOfCode 2)).mapState TypedSKSharedLoop.certificate.image = _
  rw [rep637]
  rfl
⟩

end Roadmap45.NormalFullContinuation
