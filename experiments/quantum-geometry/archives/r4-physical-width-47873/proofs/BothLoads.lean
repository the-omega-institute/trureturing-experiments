import RepackPhysicalBound

set_option autoImplicit false

namespace Roadmap45.R4RepackPhysical
open D5.S0.Rewriting
open D5.S0.Computability.WordNetwork
open D5.S3.Quantum.Algebra.AffineWalsh
open TypedSK (Ty)
open TypedSKProofEvidence (extract)
open TypedSKGoalCodec (encode decode)
open TypedSKSixStateAcceptance (initial observation pack unpack)
open TypedSKSixStateEquivalence (firstBudget)
open BiTagSixStateUniversal (initialConfig readValue)
open Roadmap45.Discovery (positive fullRun originalRead)
open Roadmap45.Discovery.PublicProduction (wireOfExtract)
open Roadmap45.Discovery.Batch (receipt metered charge cellLimit outputWidth together verifierRun)
open Roadmap45.Discovery.Batch.InitialSizeAudit (romCells common_rom)
open D5.S0.Computability.WordNetwork.Q6After500.Peak953 (fullLoad)
open Roadmap45.ExactRightBounds (right_upper upperSucc)
open private upperSucc_mono from RepackPhysicalBound

private theorem search_load (width : Nat) (Γ : List Ty) (a : Ty)
    (fit : encode Γ a < 2 ^ width) :
    let S := (initialConfig positive (encode Γ a)).tape
    S.left.length = romCells ∧
      S.right.length ≤ upperSucc positive (2 ^ width - 2) ∧
      S.size ≤ romCells + upperSucc positive (2 ^ width - 2) := by
  have pos : 0 < encode Γ a := by
    apply Nat.pos_of_ne_zero
    intro zero
    have valid := (TypedSKGoalCodec.decode_exact (encode Γ a) Γ a).mpr rfl
    rw [zero, show decode 0 = none by decide] at valid
    cases valid
  have predLe : encode Γ a - 1 ≤ 2 ^ width - 2 := by omega
  have left := (fullLoad positive (encode Γ a)).1
  rw [common_rom] at left
  have right := (right_upper positive _ pos).trans (upperSucc_mono positive predLe)
  exact ⟨left, right, by rw [Tape.size, left]; exact Nat.add_le_add_left right _⟩

private theorem initial_le {p : Nat.Partrec.Code} {x scans : Nat} {out : Tape}
    (m : metered p x scans out) : (initialConfig p x).tape.size ≤ out.size := by
  obtain ⟨_,_,counts,_,_,_,_,growth,_⟩ := m
  rw [growth]
  exact (Nat.le_add_right _ _).trans (Nat.le_add_right _ _)

private theorem receipt_loads (Γ : List Ty) (a : Ty) (scans writes peak : Nat)
    (recpt : receipt Γ a scans writes peak) :
    (initialConfig positive (encode Γ a)).tape.size ≤ peak ∧
      match extract Γ a with
      | none => True
      | some payload => (initial (TypedSKProofWireBounds.request Γ a payload)).tape.size ≤ peak := by
  obtain ⟨_,s,_,_,search,branch⟩ := recpt
  cases found : extract Γ a with
  | none =>
    rw [found] at branch
    exact ⟨(initial_le search).trans_eq branch.2.2.2.symm, trivial⟩
  | some payload =>
    rw [found] at branch
    obtain ⟨v,_,_,_,verify,_,_,peakEq⟩ := branch
    rw [peakEq]
    exact ⟨(initial_le search).trans (Nat.le_max_left _ _),
      (initial_le verify).trans (Nat.le_max_right _ _)⟩

/-- One original receipt bounds both complete initial tapes when a proof
is found. A missing proof starts only the original search. -/
theorem both_loads (width : Nat) (Γ : List Ty) (a : Ty)
    (fit : encode Γ a < 2 ^ width) :
    let S := (initialConfig positive (encode Γ a)).tape
    ∃ writes peak w s,
      receipt Γ a (charge Γ a) writes peak ∧
      charge Γ a ≤ together width ∧ peak ≤ cellLimit width ∧
      (wireOfExtract Γ a).size ≤ outputWidth width ∧
      fullRun positive (encode Γ a) w s ∧ readValue s = some (wireOfExtract Γ a) ∧
      S.left.length = romCells ∧
      S.right.length ≤ upperSucc positive (2 ^ width - 2) ∧
      S.size ≤ romCells + upperSucc positive (2 ^ width - 2) ∧
      S.size ≤ peak ∧ S.size ≤ cellLimit width ∧
      match extract Γ a with
      | none => readValue s = some 0 ∧ originalRead Γ a s = none ∧
          charge Γ a = w + 1 ∧ writes = w ∧ peak = s.size
      | some payload =>
        let r := TypedSKProofWireBounds.request Γ a payload
        let V := (initial r).tape
        ∃ n v, originalRead Γ a s = some n ∧ unpack n = some r ∧ n = pack r ∧
          n.size ≤ repackBits width ∧ 0 < n ∧
          V.left.length = romCells ∧
          V.right.length ≤ upperSucc verifierProgram (2 ^ repackBits width - 2) ∧
          V.size ≤ romCells + upperSucc verifierProgram (2 ^ repackBits width - 2) ∧
          V.size ≤ peak ∧ V.size ≤ cellLimit width ∧
          max S.size V.size ≤ cellLimit width ∧
          verifierRun r v ∧ observation v = some (.ok ()) ∧
          charge Γ a = w + 1 + firstBudget r ∧
          writes = w + (firstBudget r - 1) ∧ peak = max s.size v.size := by
  obtain ⟨left,right,total⟩ := search_load width Γ a fit
  cases found : extract Γ a with
  | none =>
    obtain ⟨writes,peak,w,s,recpt,scans,space,wire,trace,read,branch⟩ :=
      Roadmap45.R4ReadoutUnpack.bounded_repack width Γ a fit
    rw [found] at branch
    have bound := (receipt_loads Γ a _ _ _ recpt).1
    exact ⟨writes,peak,w,s,recpt,scans,space,wire,trace,read,left,right,total,
      bound,bound.trans space,branch⟩
  | some payload =>
    obtain ⟨writes,peak,w,s,n,v,recpt,scans,space,wire,trace,read,loaded,parsed,same,
      bits,pos,vLeft,vRight,vTotal,verified,seen,ticks,used,peakEq⟩ :=
      positive_repack_load width Γ a fit payload found
    obtain ⟨bound,verifyBound⟩ := receipt_loads Γ a _ _ _ recpt
    rw [found] at verifyBound
    exact ⟨writes,peak,w,s,recpt,scans,space,wire,trace,read,left,right,total,
      bound,bound.trans space,n,v,loaded,parsed,same,bits,pos,vLeft,vRight,vTotal,
      verifyBound,verifyBound.trans space,(max_le bound verifyBound).trans space,
      verified,seen,ticks,used,peakEq⟩

#print axioms both_loads
end Roadmap45.R4RepackPhysical
