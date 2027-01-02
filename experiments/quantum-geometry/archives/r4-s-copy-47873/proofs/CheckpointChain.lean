import CheckpointReplay

set_option autoImplicit false

namespace Roadmap45.IdentityCertificate
open D5.S0.Computability
open Complexity (Machine Config)

theorem resume_join (m : Machine) (a b : Nat) (first middle last : Config m)
    (pre : ∀ fuel, Complexity.run m (a+fuel) first = Complexity.run m fuel middle)
    (post : ∀ fuel, Complexity.run m (b+fuel) middle = Complexity.run m fuel last)
    (fuel : Nat) :
    Complexity.run m (a+b+fuel) first = Complexity.run m fuel last := by
  rw [Nat.add_assoc, pre, post]

#print axioms resume_join
end Roadmap45.IdentityCertificate
