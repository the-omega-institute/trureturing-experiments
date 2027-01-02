import NumericJobsV2
import FirstReplay

set_option autoImplicit false

namespace Roadmap45.Discovery
open D5.S0.Rewriting
open TypedSK (Ty)
open TypedSKProofSearch (Entry State Rule project)
open P4WorldIndices (world numberedRule)
open Roadmap45.TermTable (job)
open Roadmap45.NumericJobs (prepare input)
open Nat.Partrec (Code)
open private ruleNumber from BitmapRoundCode
open private introFlag from WorldIndices

/-- Enabled, ranked rules use only a world number, an encoded goal and the
number from the original single-slot rule selector. -/
theorem numbered_job (u : List Ty) (old n : Nat) (b : Ty) (r : Rule)
    (nd : u.Nodup) (closed : ∀ a c, Ty.arr a c ∈ u → a ∈ u)
    (bound : n < 2 ^ u.length) (goal : b ∈ u)
    (chosen : numberedRule u old n b = some r) :
    prepare.eval (input u n b (ruleNumber u (some r))) =
      Part.some (job u ((world u n, b),r)) := by
  cases r with
  | hyp => exact NumericJobs.hypothesis u n b
  | intro =>
    cases b with
    | atom a =>
      simp [numberedRule, introFlag] at chosen
      split at chosen
      · cases chosen
      · obtain ⟨d, _, equal⟩ := Option.map_eq_some_iff.mp chosen
        cases equal
    | arr a b => exact NumericJobs.introduction u n a b nd bound (closed a b goal)
  | elim a =>
    have member : a ∈ u := by
      unfold numberedRule at chosen
      split at chosen
      · cases chosen
      split at chosen
      · cases chosen
      obtain ⟨d, found, equal⟩ := Option.map_eq_some_iff.mp chosen
      cases equal
      exact List.mem_of_find?_eq_some found
    exact NumericJobs.elimination u n a b member

#print axioms numbered_job
end Roadmap45.Discovery
