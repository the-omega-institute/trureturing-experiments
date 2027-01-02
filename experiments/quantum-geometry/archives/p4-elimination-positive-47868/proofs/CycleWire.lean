import CycleWindow

set_option autoImplicit false
namespace D5.S0.Rewriting.P4CycleWire

open Nat.Partrec (Code)
open P4Radix.ImportWord (convert)
open private Scalar Scalar.code Scalar.value Scalar.correct fst snd comp pair
  from D5.S0.Rewriting.TypedSKRunCode

private def limbs : Nat → Nat → Scalar
  | 0, pos => comp (convert 4) (comp snd (comp snd (P4CycleWindow.atOffset pos)))
  | d+1, pos => pair (limbs d pos) (limbs d (pos + 16*2^d))

private def length : Scalar := comp fst (comp snd (P4CycleWindow.atOffset 0))

/-- From (raw, actual prepared model observation), run the streaming writer
for all eight windows and construct the original P3 wire inside one Code. -/
def code : Code :=
  .comp (P4WideFrame.frame 7) (Scalar.code (pair fst (pair (comp length snd) (comp (limbs 3 0) snd))))

end D5.S0.Rewriting.P4CycleWire
