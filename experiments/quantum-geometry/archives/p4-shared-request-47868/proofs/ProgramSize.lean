import PositiveRequest
import D5.S3.Quantum.Algebra.AffineWalsh.TypedSKSixStateAcceptance

set_option autoImplicit false
namespace Roadmap45.Discovery.MeasureSyntax
open Nat.Partrec (Code)

/-- Count constructor occurrences, all edges on the deepest path and the
largest number of binary edges on a path. Do not materialize the code number. -/
def stats : Code → Nat × Nat × Nat
  | .zero | .succ | .left | .right => (1,0,0)
  | .pair a b | .prec a b | .comp a b =>
    let x := stats a
    let y := stats b
    (x.1+y.1+1, max x.2.1 y.2.1+1, max x.2.2 y.2.2+1)
  | .rfind' a =>
    let x := stats a
    (x.1+1,x.2.1+1,x.2.2)

#eval stats positive
end Roadmap45.Discovery.MeasureSyntax
