import D5.S0.Rewriting.TypedSKProofEvidence

set_option autoImplicit false

open D5.S0.Rewriting
open TypedSK (Ty Term infer)
open TypedSKCodec (encodeInput)
open TypedSK.Normalization (advance step?)

private def a : Ty := .atom 0
private def b : Ty := .atom 1
private def fTy : Ty := .arr a (.arr a b)
private def endo : Ty := .arr a a
private def outTy : Ty := .arr a b

private def captured : Term :=
  .app (.app (.s fTy endo outTy) (.s a a b))
    (.app (.k endo fTy) (TypedSK.identity a))

private def recordedBits :=
  "1100000000000010001001000000000010000000100011000000000000010100101000000000010000000000010001001011000000000000001000010000000000000000101110100000000011101101101".toList.map (· == '1')

private theorem captured_frame : encodeInput [] captured = recordedBits := by decide +kernel
private theorem captured_type : infer [] captured = some (.arr fTy outTy) := rfl

private def f : Term := .var 1
private def x : Term := .var 0
private def applied : Term := .app (.app captured f) x
private def copied : Term := .app (.app f x) x

private theorem uses_parameter_twice :
    infer [a, fTy] applied = some b ∧
    advance 5 applied = some copied ∧ step? copied = none := ⟨rfl, rfl, rfl⟩

#print axioms captured_frame
#print axioms captured_type
#print axioms uses_parameter_twice
