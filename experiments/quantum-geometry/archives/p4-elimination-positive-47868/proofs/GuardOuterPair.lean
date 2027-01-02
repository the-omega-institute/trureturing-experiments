import GuardOuterStep

set_option autoImplicit false
set_option exponentiation.threshold 4096
set_option maxHeartbeats 200000
set_option maxRecDepth 8192
namespace Roadmap45.FixedGuardCapacity

open Nat.Partrec (Code)
open D5.S0.Rewriting.P4Radix.LoadCheck (Hit f s)
open GuardBounds (cap physical)
open private Scalar Scalar.code fst snd comp guarded from D5.S0.Rewriting.TypedSKRunCode
open private afterCheck prepared from GuardedWire
open private testClaimFast from ClaimRepair

theorem outer_pair (p a : Scalar) (x y z : Nat)
    (ready : (Scalar.code p).evaln cap x = some y)
    (shape : y = Nat.pair 1 z)
    (fit : y < cap)
    (entry : Nat.pair y 1 < cap) (base : Nat.pair y 0 < cap - 1) :
    (Scalar.code (comp (guarded fst (comp a snd)) p)).evaln cap x =
      (Scalar.code a).evaln cap z := by
  have yes : (Scalar.code fst).evaln cap y = some 1 := by
    have take := f fit
    change _ = some y.unpair.1 at take
    rw [shape, Nat.unpair_pair] at take
    rw [shape]
    exact take
  have next : (Scalar.code snd).evaln cap y = some z := by
    have take := s fit
    change _ = some y.unpair.2 at take
    rw [shape, Nat.unpair_pair] at take
    rw [shape]
    exact take
  exact outer_at p a x y z ready yes next
    (GuardBounds.guarded_prec_one y (Scalar.code (comp a snd)) entry base)

theorem carry_wrap_guards :
    Nat.pair checkerCarry 1 < cap ∧ Nat.pair checkerCarry 0 < cap - 1 := by
  obtain ⟨_, _, _, _, entry, base, _, _⟩ := GuardBounds.fixed_guard_inputs
  exact ⟨entry,base⟩

#print axioms outer_pair
#print axioms carry_wrap_guards
end Roadmap45.FixedGuardCapacity
