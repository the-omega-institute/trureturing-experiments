import SCopyPackedAcceptance

set_option autoImplicit false
namespace Roadmap45.R4SCopy.PairChecked
open D5.S0.Computability.WordNetwork
open D5.S0.Rewriting.TypedSKExecutableAcceptance (checkingTarget normalizingTarget)
open D5.S0.Rewriting.TypedSKSharedLoop (network load)
open D5.S3.Quantum.Algebra.AffineWalsh.TypedSKSixStateAcceptance (unpack)
open Roadmap45.R4SCopy.Request (request initialChecker)
open Roadmap45.R4SCopy.K2Capture (capturedK2 frozenRaw)

theorem copy_source_cost :
    unpack frozenRaw = some request ∧ frozenRaw.size = 1160 ∧
    initialChecker.tape.size = 144 ∧ (load copyWord).tape.size = 151 ∧
    (∃ c, Advances checkingTarget.program 1059361 initialChecker c ∧
      tick checkingTarget.program c = .halt true capturedK2 ∧ c.tape.size = 299 ∧
      ∀ k mid, Advances checkingTarget.program k initialChecker mid →
        k ≤ 1059361 ∧ mid.tape.size ≤ 299) ∧
    (∃ c, Advances network 5931549 (load copyWord) c ∧
      tick network c = .halt true Captured.captured ∧ c.tape.size = 226 ∧
      ∀ k mid, Advances network k (load copyWord) mid →
        k ≤ 5931549 ∧ mid.tape.size ≤ 226) ∧
    request.evidence.checkingFuel + request.evidence.evaluationFuel = 6990912 ∧
    1059361 + 5931549 = 6990910 ∧ max capturedK2.size Captured.captured.size = 299 := by
  have earlyK := checking_profile 1059361
  have finishK := checking_profile 1059362
  rw [ite_eq_left (by decide : 1059361 < 1059362)] at earlyK
  rw [ite_eq_right (Nat.lt_irrefl _)] at finishK
  have earlyL := normalizing_profile 5931549
  have finishL := normalizing_profile 5931550
  rw [ite_eq_left (by decide : 5931549 < 5931550),original_entry] at earlyL
  rw [ite_eq_right (Nat.lt_irrefl _),original_entry] at finishL
  have initialSize : (load copyWord).tape.size = 151 := by decide +kernel
  obtain ⟨k,walkK,stopK,_,endK,_,peakK,_⟩ :=
    Request.checker_cost capturedK2 earlyK finishK K2Capture.k2_contents.2.2.1
  obtain ⟨l,_,walkL,stopL,_,endL,_,peakL,_⟩ :=
    recorded_r4_profile Captured.captured initialSize finishL earlyL Captured.captured_cells.2.2
  refine ⟨exact_original_number.2.1,exact_original_number.1,Request.initial_cells,initialSize,
    ⟨k,walkK,stopK,endK,peakK⟩,⟨l,walkL,stopL,endL,peakL⟩,rfl,rfl,?_⟩
  rw [K2Capture.k2_contents.2.2.1,Captured.captured_cells.2.2]
  rfl

#print axioms copy_source_cost
end Roadmap45.R4SCopy.PairChecked
