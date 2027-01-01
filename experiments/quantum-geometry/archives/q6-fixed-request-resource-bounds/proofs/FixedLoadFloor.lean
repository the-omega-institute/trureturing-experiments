import SameRequest
import LoadBound
import SeedNine
import Batteries.Tactic.OpenPrivate

set_option autoImplicit false

namespace D5.S0.Computability.WordNetwork.Q6After500

open D5.S3.Quantum.Algebra.AffineWalsh.TypedSKSixStateAcceptance (pack)
open D5.S3.Quantum.Algebra.AffineWalsh.BiTagSixStateUniversal (initialConfig)
open private fixedProgram from D5.S3.Quantum.Algebra.AffineWalsh.TypedSKSixStateAcceptance

private theorem sizeFloor (t : Tape) (l : 23314802717628 ≤ t.left.length)
    (r : 37037 ≤ t.right.length) : 23314802754665 ≤ t.size :=
  Nat.add_le_add l r

private theorem headerFloor (a b c : Nat) : 37037 ≤ a + 37037 + b + c := by omega

theorem fixedRequestLoadedSpaceFloor : 23314802754665 ≤ startConfig.tape.size := by
  have fixed :
      23314802754665 ≤ (initialConfig fixedProgram (pack QueryEdges.identityRequest)).tape.size := by
    apply sizeFloor
    · exact Q6.UniversalLoad.initial_left_floor fixedProgram (pack QueryEdges.identityRequest)
        110 NativeCount.ProbeSeedNine.lower_110
    · exact Peak953.absoluteLoad.2.1 ▸ headerFloor _ _ _
  exact Peak953.same_load.symm ▸ fixed

#print axioms fixedRequestLoadedSpaceFloor
end D5.S0.Computability.WordNetwork.Q6After500
