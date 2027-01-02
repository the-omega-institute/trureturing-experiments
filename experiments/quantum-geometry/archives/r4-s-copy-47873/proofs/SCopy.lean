import D5.S0.Computability.WordNetwork.ResourceBounds
import D5.S0.Rewriting.TypedSKExecutableAcceptance

set_option autoImplicit false
set_option maxHeartbeats 400000

namespace Roadmap45.R4SCopy

open D5.S0.Computability.WordNetwork
open D5.S0.Rewriting
open TypedSK (Ty Term identity infer_iff HasType)
open TypedSKCodec (encodeInput decodeInput decodeInput_encodeInput)
open TypedSK.Normalization (advance step?)
open TypedSKSharedLoop (network load)
open TypedSKExecutableAcceptance (normalizingTarget)

def atom0 := Ty.atom 0
def copyContext := [atom0, .arr atom0 (.arr atom0 atom0), .arr atom0 atom0]
def copyArgument := Term.app (identity atom0) (.var 0)
def copyTerm :=
  Term.app (.app (.app (.s atom0 atom0 atom0) (.var 1)) (.var 2)) copyArgument

def copied := Term.app (.app (.var 1) copyArgument) (.app (.var 2) copyArgument)
def normal := Term.app (.app (.var 1) (.var 0)) (.app (.var 2) (.var 0))
def copyWord := encodeInput copyContext copyTerm
def finalWord := encodeInput copyContext normal

theorem source_shape :
    copyWord.length = 144 ∧ (encodeInput copyContext copied).length = 193 ∧
    finalWord.length = 73 ∧ HasType copyContext copyTerm atom0 ∧
    HasType copyContext copied atom0 ∧ HasType copyContext normal atom0 ∧
    step? copyTerm = some copied ∧ advance 5 copyTerm = some normal ∧ step? normal = none := by
  exact ⟨rfl, rfl, rfl, (infer_iff _ _ _).mp rfl, (infer_iff _ _ _).mp rfl,
    (infer_iff _ _ _).mp rfl, rfl, rfl, rfl⟩

theorem valid_load : (load copyWord).Valid 3596 :=
  encode_config_valid TypedSKSharedLoop.compact (by decide) _

theorem original_entry (fuel : Nat) :
    run normalizingTarget.program fuel (normalizingTarget.initial copyWord) =
      run network fuel (load copyWord) := by
  have home := (TypedSKTerminal.terminal_run copyContext copyTerm).1
  unfold TypedSKTerminal.Home at home
  have same : load copyWord = normalizingTarget.initial copyWord := home
  change run network fuel (normalizingTarget.initial copyWord) = _
  rw [same]

theorem result_frame (fuel : Nat) (out : Tape)
    (halt : run network fuel (load copyWord) = some (.inr (true, out))) :
    ∃ t : Complexity.Tape, out = encodeTape t ∧ decodeTape out = some t ∧
      t.output = finalWord ∧ decodeInput t.output = some (copyContext, normal) := by
  have typed := (infer_iff copyContext copyTerm atom0).mp rfl
  obtain ⟨_, u, _, first, t, _, _, _, unique, _, _, _, printed, _, all⟩ :=
    (TypedSKTerminal.terminal_run copyContext copyTerm).2 atom0 typed
  have normalEq : normal = u := unique 5 normal rfl rfl
  have runEq := all fuel
  change run network fuel (load copyWord) = _ at runEq
  rw [halt] at runEq
  split at runEq
  · have same : out = encodeTape t := by
      simpa only [Option.some.injEq, Sum.inr.injEq, Prod.mk.injEq, true_and] using runEq
    subst out
    subst u
    exact ⟨t, rfl, decode_encode_tape t, printed,
      printed ▸ decodeInput_encodeInput copyContext normal⟩
  · cases runEq

private theorem actual_cutoff (out : Tape)
    (last : run network 5931550 (load copyWord) = some (.inr (true, out)))
    (short : run network 5931549 (load copyWord) = none) :
    ∃ c, Advances network 5931549 (load copyWord) c ∧ tick network c = .halt true out ∧
      (∀ fuel, run network fuel (load copyWord) =
        if 5931550 ≤ fuel then some (.inr (true, out)) else none) ∧
      ∀ k mid, Advances network k (load copyWord) mid → k ≤ 5931549 ∧ mid.tape.size ≤ out.size := by
  obtain ⟨writes, c, chain, stop, all, _, peak⟩ :=
    ResourceBounds.halt_cost network 5931550 (load copyWord) valid_load true out last
  have lt : writes < 5931550 := by
    have h := all 5931550
    rw [last] at h
    by_contra notLt
    rw [ite_eq_right notLt] at h
    cases h
  have ge : 5931549 ≤ writes := by
    have h := all 5931549
    rw [short] at h
    by_contra notGe
    rw [ite_eq_left (by omega : writes < 5931549)] at h
    cases h
  have eq : writes = 5931549 := by omega
  subst writes
  refine ⟨c, chain, stop, ?_, peak⟩
  intro fuel
  have bound : 5931549 < fuel ↔ 5931550 ≤ fuel := by omega
  simpa only [bound] using all fuel

/-- Exact recorded L2 resource and typed output view on the original word.
The concrete run and tape size are kept as explicit evidence premises. -/
theorem recorded_r4_profile (out : Tape)
    (initialSize : (load copyWord).tape.size = 151)
    (returned : run network 5931550 (load copyWord) = some (.inr (true, out)))
    (short : run network 5931549 (load copyWord) = none)
    (outSize : out.size = 226) :
    ∃ c t, Advances network 5931549 (load copyWord) c ∧ tick network c = .halt true out ∧
      c.tape = out ∧ c.tape.size = 226 ∧
      (∀ fuel, run normalizingTarget.program fuel (normalizingTarget.initial copyWord) =
        if 5931550 ≤ fuel then some (.inr (true, out)) else none) ∧
      (∀ k mid, Advances network k (load copyWord) mid → k ≤ 5931549 ∧ mid.tape.size ≤ 226) ∧
      out.size ≤ 5931700 ∧ decodeTape out = some t ∧ t.output = finalWord ∧
      decodeInput t.output = some (copyContext, normal) ∧ HasType copyContext normal atom0 := by
  obtain ⟨c, path, stop, all, peak⟩ := actual_cutoff out returned short
  have h := tick_valid network c (advances_valid path valid_load).1
  rw [stop] at h
  obtain ⟨t, _, decoded, output, frame⟩ := result_frame 5931550 out returned
  have bound := (advances_valid path valid_load).2
  change out = c.tape at h
  rw [← h, initialSize, ite_eq_right (by decide : ¬ ((151 : Nat) = 0 ∧ 5931549 ≠ 0))] at bound
  refine ⟨c, t, path, stop, h.symm, h ▸ outSize, ?_, ?_, ?_, decoded, output, frame,
    (infer_iff _ _ _).mp rfl⟩
  · intro fuel
    rw [original_entry]
    exact all fuel
  · intro k mid pre
    simpa only [outSize] using peak k mid pre
  · simpa only [Nat.reduceAdd] using bound

#print axioms source_shape
#print axioms recorded_r4_profile

end Roadmap45.R4SCopy
