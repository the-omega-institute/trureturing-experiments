import ActualPaths
import SharedCosts

set_option autoImplicit false
namespace Roadmap45.SharedApplicationP1
open D5.S0.Rewriting
open D5.S0.Computability.WordNetwork
open D5.S3.Quantum.Algebra.AffineWalsh
open Roadmap45.Discovery (positive fullRun originalRead)
open Roadmap45.Discovery.Batch
open Roadmap45.Discovery.PublicProduction
open TypedSKSixStateAcceptance (table initial observation pack unpack)
open TypedSKSixStateEquivalence (firstBudget)
open BiTagSixStateUniversal (initialConfig readValue)
open TypedSKProofWireBounds (request)

theorem fixed_fit : TypedSKGoalCodec.encode Γ A < 2^148 := by
  rw [goal_number, ← widths.1]
  exact Nat.lt_size_self raw

private theorem finish (ctx : List TypedSK.Ty) (ty : TypedSK.Ty)
    (p : TypedSK.Term × TypedSKProofAcceptance.Evidence)
    (x wire packed width bits : Nat)
    (same : TypedSKGoalCodec.encode ctx ty = x)
    (found : TypedSKProofEvidence.extract ctx ty = some p)
    (word : TypedSKProofWire.encode ctx ty p.1 p.2 = wire)
    (bitsEq : wire.size = bits)
    (r : TypedSKSixStateAcceptance.Request)
    (sameRequest : request ctx ty p = r)
    (value : pack r = packed)
    (fit : TypedSKGoalCodec.encode ctx ty < 2^width) :
    ∃ w s v,
      fullRun positive x w s ∧ first ctx ty = w+1 ∧
      readValue s = some wire ∧ originalRead ctx ty s = some packed ∧
      (originalRead ctx ty s).bind unpack = some r ∧
      verifierRun r v ∧ observation v = some (.ok ()) ∧
      receipt ctx ty (w+1 + firstBudget r) (w + (firstBudget r - 1)) (max s.size v.size) ∧
      w+1 + firstBudget r ≤ together width ∧ max s.size v.size ≤ cellLimit width ∧
      bits ≤ outputWidth width := by
  subst r
  obtain ⟨writes,peak,record,budget,space,wide⟩ := receipt_exists width ctx ty fit
  obtain ⟨w,s,trace,read,meter,answer⟩ := record
  rw [found] at answer
  obtain ⟨v,linked,verified,seen,tally,chargeEq,spent,limit⟩ := answer
  have readEq : wireOfExtract ctx ty = wire := by
    rw [wireOfExtract,found]
    exact word
  rw [readEq] at read wide
  have decoded : TypedSKProofWire.decode ctx ty wire = some p := by
    rw [← readEq, decode_extract,found]
  have rawRead : originalRead ctx ty s = some packed := by
    rw [originalRead,read,Option.bind_some,(TypedSKGoalCodec.decode_exact _ _ _).mpr rfl,
      Option.bind_some,decoded,Option.map_some,value]
  rw [chargeEq] at budget
  rw [limit] at space
  rw [bitsEq] at wide
  have profile : fullRun positive x w s := by rw [← same]; exact trace
  refine ⟨w,s,v,profile,first_exact _ _ _ _ trace,read,rawRead,linked,verified,seen,
    ⟨w,s,trace,?_,meter,?_⟩,budget,space,wide⟩
  · rw [readEq]; exact read
  · rw [found]; exact ⟨v,linked,verified,seen,tally,rfl,rfl,rfl⟩

theorem fixed_cost :
    ∃ w s v,
      fullRun positive raw w s ∧ first Γ A = w+1 ∧
      readValue s = some wire ∧ originalRead Γ A s = some packed ∧
      (originalRead Γ A s).bind unpack = some claim ∧
      verifierRun claim v ∧ observation v = some (.ok ()) ∧
      receipt Γ A (w+1 + firstBudget claim) (w + (firstBudget claim - 1)) (max s.size v.size) ∧
      w+1 + firstBudget claim ≤ together 148 ∧ max s.size v.size ≤ cellLimit 148 ∧
      545 ≤ outputWidth 148 :=
  finish Γ A (root,witness) raw wire packed 148 545 goal_number (extraction actual_old_receipt)
    wire_number widths.2.1 claim rfl packed_number fixed_fit

#print axioms fixed_cost
end Roadmap45.SharedApplicationP1
