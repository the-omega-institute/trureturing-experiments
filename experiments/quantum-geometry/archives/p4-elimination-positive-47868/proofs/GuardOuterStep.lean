import GuardAfterCheck

set_option autoImplicit false
set_option exponentiation.threshold 4096
set_option maxRecDepth 8192
set_option maxHeartbeats 300000
namespace Roadmap45.FixedGuardCapacity

open Nat.Partrec (Code)
open D5.S0.Rewriting.P4Radix.LoadCheck (f s)
open GuardBounds (cap physical)
open private Scalar Scalar.code fst snd comp guarded from D5.S0.Rewriting.TypedSKRunCode
open private afterCheck prepared from GuardedWire
open private testClaimFast from ClaimRepair

theorem outer_at (p a : Scalar) (x y z : Nat)
    (ready : (Scalar.code p).evaln cap x = some y)
    (yes : (Scalar.code fst).evaln cap y = some 1)
    (next : (Scalar.code snd).evaln cap y = some z)
    (resume : (Code.prec .zero (.comp (Scalar.code (comp a snd)) .left)).evaln cap (Nat.pair y 1) =
      (Scalar.code (comp a snd)).evaln cap y) :
    (Scalar.code (comp (guarded fst (comp a snd)) p)).evaln cap x =
      (Scalar.code a).evaln cap z :=
  (compose_at (a:=guarded fst (comp a snd)) ready).trans
    ((guarded_at (body:=comp a snd) yes resume).trans (compose_at (a:=a) next))

#print axioms outer_at
end Roadmap45.FixedGuardCapacity
