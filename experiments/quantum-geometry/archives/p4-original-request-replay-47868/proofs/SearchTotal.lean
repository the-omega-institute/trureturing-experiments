import PositiveMachineV3

set_option autoImplicit false
namespace Roadmap45.Discovery
open D5.S0.Rewriting
open D5.S0.Computability.WordNetwork
open D5.S3.Quantum.Algebra.AffineWalsh
open TypedSK (Ty Term)
open TypedSKProofSearch (search)
open TypedSKProofAcceptance (Evidence)
open TypedSKGoalCodec (encode)
open TypedSKSixStateAcceptance (table)
open BiTagSixStateUniversal (initialConfig readValue word_halt_value)
open CircuitTick (circuitRun)
open AxisTapeUniversal (initialLane runLane)
open private physical from PositiveMachineV3

private theorem nonzero (Γ : List Ty) (a : Ty) (t : Term) (e : Evidence) :
    TypedSKProofWire.encode Γ a t e ≠ 0 := by
  have h : encode Γ a ≠ 0 := by
    intro eq
    have decoded := (TypedSKGoalCodec.decode_exact _ _ _).mpr (rfl : encode Γ a = encode Γ a)
    rw [eq, show TypedSKGoalCodec.decode 0 = none by decide] at decoded
    cases decoded
  exact Nat.ne_of_gt ((Nat.pos_of_ne_zero h).trans_le (Nat.left_le_pair _ _))

/-- The positive search is total on valid requests. Zero means absence of
a positive witness. A separate negative certificate is still required. -/
theorem total_search (Γ : List Ty) (a : Ty) :
    ∃ wire writes out, fullRun positive (encode Γ a) writes out ∧
      readValue out = some wire ∧
      (wire = 0 ↔ search Γ a = false) ∧
      (wire ≠ 0 → ∃ t e, TypedSKProofWire.decode Γ a wire = some (t,e) ∧
        TypedSKExecutableAcceptance.accept Γ t a e = .ok ()) ∧
      (∀ k mid, Advances table k (initialConfig positive (encode Γ a)) mid →
        k ≤ writes ∧ mid.tape.size ≤ out.size) := by
  obtain ⟨wire,done,casesWire,checked⟩ :
      ∃ wire, positive.eval (encode Γ a) = Part.some wire ∧
        (wire = 0 ↔ search Γ a = false) ∧
        (wire ≠ 0 → ∃ t e, TypedSKProofWire.decode Γ a wire = some (t,e) ∧
          TypedSKExecutableAcceptance.accept Γ t a e = .ok ()) := by
    cases status : search Γ a with
    | false => exact ⟨0,search_absent Γ a status,by simp,fun h => (h rfl).elim⟩
    | true =>
      obtain ⟨t,e,wire,answer,decode,ok⟩ := search_positive Γ a status
      have h := (TypedSKProofWire.decode_exact Γ a wire t e).mp decode
      have nz : wire ≠ 0 := by rw [h]; exact nonzero Γ a t e
      exact ⟨wire,answer,by simp [nz],fun _ => ⟨t,e,decode,ok⟩⟩
  have value : wire ∈ positive.eval (encode Γ a) := by rw [done]; exact Part.mem_some _
  obtain ⟨fuel,endTape,halt,read⟩ := ((word_halt_value positive (encode Γ a)).2.1 wire).mp value
  obtain ⟨writes,profile,peak⟩ := physical _ _ _ _ halt
  exact ⟨wire,writes,endTape,profile,read,casesWire,checked,peak⟩

/-- The complete terminal result of any run determines the same positive
evidence or the absence of a positive result, for any successful budget. -/
theorem all_stops (Γ : List Ty) (a : Ty) (fuel : Nat) (value : Bool) (out : Tape)
    (halted : run table fuel (initialConfig positive (encode Γ a)) = some (.inr (value,out))) :
    value = true ∧ ∃ wire, readValue out = some wire ∧
      (wire = 0 ↔ search Γ a = false) ∧
      (wire ≠ 0 → ∃ t e, TypedSKProofWire.decode Γ a wire = some (t,e) ∧
        TypedSKExecutableAcceptance.accept Γ t a e = .ok ()) := by
  obtain ⟨wire,writes,tape,profile,read,classified,checked,_⟩ := total_search Γ a
  have same := (profile fuel).1
  rw [halted] at same
  split at same
  · cases same
    exact ⟨rfl,wire,read,classified,checked⟩
  · cases same

#print axioms total_search
#print axioms all_stops
end Roadmap45.Discovery
