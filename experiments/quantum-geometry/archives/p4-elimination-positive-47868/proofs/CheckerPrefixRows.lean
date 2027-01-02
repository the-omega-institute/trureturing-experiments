import CheckerPrefixKernel
set_option autoImplicit false
namespace Roadmap45.CheckerPrefix
inductive Row where
  | r0_2
  | r1_0
  | r2_2
  | r2_1
  | r2_0
  | r3_3
  | r4_0
  | r5_0
  | r6_0
  | r7_0
  | r8_0
  | r9_0
  | r10_0
  | r11_3
  | r12_3
  | r12_2
  | r12_1
  | r12_0
  | r13_3
  | r14_3
  | r15_3
  | r16_2
  | r16_1
  | r16_3
  | r17_3
  | r18_3
  | r19_3
  | r21_3
  | r21_2
  | r21_1
  | r21_0
  | r23_3
  | r28_3
  | r30_3
  | r32_3
  | r33_2
  | r34_2
  | r36_2
  | r39_2
  | r47_2
  | r39_1
  | r46_2
  | r36_1
  | r46_1

def Row.move : Row → Move
  | .r0_2 => ⟨0, 2, 2, .left, 1⟩
  | .r1_0 => ⟨1, 0, 3, .right, 2⟩
  | .r2_2 => ⟨2, 2, 2, .right, 2⟩
  | .r2_1 => ⟨2, 1, 1, .right, 2⟩
  | .r2_0 => ⟨2, 0, 3, .stay, 3⟩
  | .r3_3 => ⟨3, 3, 3, .right, 4⟩
  | .r4_0 => ⟨4, 0, 3, .right, 5⟩
  | .r5_0 => ⟨5, 0, 3, .right, 6⟩
  | .r6_0 => ⟨6, 0, 3, .right, 7⟩
  | .r7_0 => ⟨7, 0, 3, .right, 8⟩
  | .r8_0 => ⟨8, 0, 3, .right, 9⟩
  | .r9_0 => ⟨9, 0, 3, .right, 10⟩
  | .r10_0 => ⟨10, 0, 3, .stay, 11⟩
  | .r11_3 => ⟨11, 3, 3, .stay, 12⟩
  | .r12_3 => ⟨12, 3, 3, .left, 12⟩
  | .r12_2 => ⟨12, 2, 2, .left, 12⟩
  | .r12_1 => ⟨12, 1, 1, .left, 12⟩
  | .r12_0 => ⟨12, 0, 0, .right, 13⟩
  | .r13_3 => ⟨13, 3, 3, .stay, 14⟩
  | .r14_3 => ⟨14, 3, 3, .stay, 15⟩
  | .r15_3 => ⟨15, 3, 3, .right, 16⟩
  | .r16_2 => ⟨16, 2, 2, .right, 16⟩
  | .r16_1 => ⟨16, 1, 1, .right, 16⟩
  | .r16_3 => ⟨16, 3, 3, .right, 17⟩
  | .r17_3 => ⟨17, 3, 3, .right, 18⟩
  | .r18_3 => ⟨18, 3, 3, .stay, 19⟩
  | .r19_3 => ⟨19, 3, 3, .stay, 21⟩
  | .r21_3 => ⟨21, 3, 3, .left, 21⟩
  | .r21_2 => ⟨21, 2, 2, .left, 21⟩
  | .r21_1 => ⟨21, 1, 1, .left, 21⟩
  | .r21_0 => ⟨21, 0, 0, .right, 23⟩
  | .r23_3 => ⟨23, 3, 3, .stay, 28⟩
  | .r28_3 => ⟨28, 3, 3, .stay, 30⟩
  | .r30_3 => ⟨30, 3, 3, .stay, 32⟩
  | .r32_3 => ⟨32, 3, 3, .right, 33⟩
  | .r33_2 => ⟨33, 2, 2, .stay, 34⟩
  | .r34_2 => ⟨34, 2, 2, .stay, 36⟩
  | .r36_2 => ⟨36, 2, 2, .right, 39⟩
  | .r39_2 => ⟨39, 2, 2, .left, 47⟩
  | .r47_2 => ⟨47, 2, 2, .right, 36⟩
  | .r39_1 => ⟨39, 1, 1, .left, 46⟩
  | .r46_2 => ⟨46, 2, 1, .right, 36⟩
  | .r36_1 => ⟨36, 1, 1, .right, 39⟩
  | .r46_1 => ⟨46, 1, 1, .right, 36⟩

theorem Row.valid (r : Row) : r.move.Valid := by
  cases r
  case r0_2 => exact rom (Row.move .r0_2) (by decide +kernel)
  case r1_0 => exact rom (Row.move .r1_0) (by decide +kernel)
  case r2_2 => exact rom (Row.move .r2_2) (by decide +kernel)
  case r2_1 => exact rom (Row.move .r2_1) (by decide +kernel)
  case r2_0 => exact rom (Row.move .r2_0) (by decide +kernel)
  case r3_3 => exact rom (Row.move .r3_3) (by decide +kernel)
  case r4_0 => exact rom (Row.move .r4_0) (by decide +kernel)
  case r5_0 => exact rom (Row.move .r5_0) (by decide +kernel)
  case r6_0 => exact rom (Row.move .r6_0) (by decide +kernel)
  case r7_0 => exact rom (Row.move .r7_0) (by decide +kernel)
  case r8_0 => exact rom (Row.move .r8_0) (by decide +kernel)
  case r9_0 => exact rom (Row.move .r9_0) (by decide +kernel)
  case r10_0 => exact rom (Row.move .r10_0) (by decide +kernel)
  case r11_3 => exact rom (Row.move .r11_3) (by decide +kernel)
  case r12_3 => exact rom (Row.move .r12_3) (by decide +kernel)
  case r12_2 => exact rom (Row.move .r12_2) (by decide +kernel)
  case r12_1 => exact rom (Row.move .r12_1) (by decide +kernel)
  case r12_0 => exact rom (Row.move .r12_0) (by decide +kernel)
  case r13_3 => exact rom (Row.move .r13_3) (by decide +kernel)
  case r14_3 => exact rom (Row.move .r14_3) (by decide +kernel)
  case r15_3 => exact rom (Row.move .r15_3) (by decide +kernel)
  case r16_2 => exact rom (Row.move .r16_2) (by decide +kernel)
  case r16_1 => exact rom (Row.move .r16_1) (by decide +kernel)
  case r16_3 => exact rom (Row.move .r16_3) (by decide +kernel)
  case r17_3 => exact rom (Row.move .r17_3) (by decide +kernel)
  case r18_3 => exact rom (Row.move .r18_3) (by decide +kernel)
  case r19_3 => exact rom (Row.move .r19_3) (by decide +kernel)
  case r21_3 => exact rom (Row.move .r21_3) (by decide +kernel)
  case r21_2 => exact rom (Row.move .r21_2) (by decide +kernel)
  case r21_1 => exact rom (Row.move .r21_1) (by decide +kernel)
  case r21_0 => exact rom (Row.move .r21_0) (by decide +kernel)
  case r23_3 => exact rom (Row.move .r23_3) (by decide +kernel)
  case r28_3 => exact rom (Row.move .r28_3) (by decide +kernel)
  case r30_3 => exact rom (Row.move .r30_3) (by decide +kernel)
  case r32_3 => exact rom (Row.move .r32_3) (by decide +kernel)
  case r33_2 => exact rom (Row.move .r33_2) (by decide +kernel)
  case r34_2 => exact rom (Row.move .r34_2) (by decide +kernel)
  case r36_2 => exact rom (Row.move .r36_2) (by decide +kernel)
  case r39_2 => exact rom (Row.move .r39_2) (by decide +kernel)
  case r47_2 => exact rom (Row.move .r47_2) (by decide +kernel)
  case r39_1 => exact rom (Row.move .r39_1) (by decide +kernel)
  case r46_2 => exact rom (Row.move .r46_2) (by decide +kernel)
  case r36_1 => exact rom (Row.move .r36_1) (by decide +kernel)
  case r46_1 => exact rom (Row.move .r46_1) (by decide +kernel)

#print axioms Row.valid
end Roadmap45.CheckerPrefix
