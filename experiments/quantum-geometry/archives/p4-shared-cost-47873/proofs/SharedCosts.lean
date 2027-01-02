import OutputWidth
import D5.S0.Computability.WordNetwork.TapeBoundaryAccounting

set_option autoImplicit false
namespace Roadmap45.Discovery.Batch
open D5.S0.Rewriting
open D5.S0.Computability.WordNetwork
open D5.S3.Quantum.Algebra.AffineWalsh
open TypedSK (Ty)
open TypedSKProofEvidence (extract)
open TypedSKGoalCodec (encode)
open TypedSKSixStateAcceptance (table initial pack unpack observation)
open TypedSKSixStateEquivalence (firstBudget)
open TypedSKProofWireBounds (request measures)
open BiTagSixStateUniversal (initialConfig readValue)
open PublicProduction (wireOfExtract)
open TapeBoundaryAccounting (Counts tally tally_account)
open private fixedProgram from D5.S3.Quantum.Algebra.AffineWalsh.TypedSKSixStateAcceptance

def metered (p : Nat.Partrec.Code) (x scans : Nat) (out : Tape) : Prop :=
  ∃ (writes : Nat) (last : Config) (counts : Counts),
    scans = writes + 1 ∧ tally table writes (initialConfig p x) = some (last,counts) ∧
    last.tape = out ∧ tick table last = .halt true out ∧
    out.size = (initialConfig p x).tape.size + counts.leftEdges + counts.implicitWrites ∧
    counts.leftMoves + counts.rightMoves ≤ writes ∧ counts.leftEdges ≤ counts.leftMoves ∧
    ∀ k mid, Advances table k (initialConfig p x) mid → mid.tape.size ≤ out.size

theorem meter (p : Nat.Partrec.Code) (x scans : Nat) (out : Tape)
    (done : run table scans (initialConfig p x) = some (.inr (true,out)))
    (early : ∀ k < scans, run table k (initialConfig p x) = none) :
    metered p x scans out := by
  have valid : (initialConfig p x).Valid 6 := encode_config_valid _ _ _
  obtain ⟨writes,last,path,halt,profile,_,peak⟩ :=
    ResourceBounds.halt_cost table scans _ valid true out done
  have before : writes < scans := by
    by_contra small
    have h := profile scans
    rw [done, ite_eq_right small] at h
    cases h
  have first : scans = writes + 1 := by
    by_contra diff
    have lt : writes + 1 < scans := by omega
    have h := profile (writes+1)
    rw [early _ lt, ite_eq_left (Nat.lt_succ_self _)] at h
    cases h
  have same := tick_valid table last (advances_valid path valid).1
  rw [halt] at same
  obtain ⟨counts,tallied,growth,_,moves,edges⟩ := (tally_account table _ writes last).mp path
  exact ⟨writes,last,counts,first,tallied,same.symm,halt,(congrArg Tape.size same).trans growth,
    moves,edges,fun k mid a => (peak k mid a).2⟩

private theorem search_meter (Γ : List Ty) (a : Ty) (w : Nat) (s : Tape)
    (trace : fullRun positive (encode Γ a) w s) : metered positive (encode Γ a) (w+1) s := by
  have returned := (trace (w+1)).1
  rw [ite_eq_left (Nat.lt_succ_self _)] at returned
  refine meter _ _ _ _ returned ?_
  intro k short
  exact (trace k).1.trans (ite_eq_right (by omega))

def receipt (Γ : List Ty) (a : Ty) (scans writes peak : Nat) : Prop :=
  ∃ w s, fullRun positive (encode Γ a) w s ∧
    readValue s = some (wireOfExtract Γ a) ∧ metered positive (encode Γ a) (w+1) s ∧
    match extract Γ a with
    | none => originalRead Γ a s = none ∧ scans = w+1 ∧ writes = w ∧ peak = s.size
    | some payload =>
      let r := request Γ a payload
      ∃ v, (originalRead Γ a s).bind unpack = some r ∧
        verifierRun r v ∧ observation v = some (.ok ()) ∧
        metered fixedProgram (pack r) (firstBudget r) v ∧
        scans = w + 1 + firstBudget r ∧ writes = w + (firstBudget r - 1) ∧
        peak = max s.size v.size

/-- The two stages use a single tape in sequence. The terminal read
does not write. Zero witnesses neither start a second stage nor carry
a negative certificate. -/
theorem receipt_exists (width : Nat) (Γ : List Ty) (a : Ty)
    (fit : encode Γ a < 2^width) :
    ∃ writes peak, receipt Γ a (charge Γ a) writes peak ∧
      charge Γ a ≤ together width ∧ peak ≤ cellLimit width ∧
      (wireOfExtract Γ a).size ≤ outputWidth width := by
  cases h : TypedSKProofSearch.search Γ a with
  | true =>
    obtain ⟨t,e,w,s,v,trace,linked,stop,seen,time,space⟩ := joint_bounds width Γ a fit h
    let r := request Γ a (t,e)
    have returned := (trace (w+1)).1
    rw [ite_eq_left (Nat.lt_succ_self _)] at returned
    obtain ⟨_,read,entry⟩ := PublicProduction.returned_extract Γ a
      ((TypedSKGoalCodec.decode_exact _ _ _).mpr rfl) (w+1) true s returned
    have out := (output_width_iff width _).mp (Nat.le_refl _) Γ a fit (w+1) s _ returned read
    have cost := charge_exact Γ a w s trace
    rw [linked,Option.map_some,Option.getD_some] at cost
    have profile := verifier_profile r v stop
    have early : ∀ k < firstBudget r, run table k (initial r) = none :=
      fun k short => (profile k).1.trans (ite_eq_right (Nat.not_le_of_gt short))
    refine ⟨w+(firstBudget r-1),max s.size v.size,
      ⟨w,s,trace,read,search_meter _ _ _ _ trace,?_⟩,cost.trans_le time,space,out⟩
    cases he : extract Γ a with
    | none =>
      rw [he,Option.map_none,linked] at entry
      cases entry
    | some payload =>
      rw [he,Option.map_some,linked] at entry
      have same : request Γ a payload = r := Option.some.inj entry.symm
      dsimp only
      rw [same]
      exact ⟨v,linked,profile,seen,meter fixedProgram (pack r) _ _ stop early,cost,rfl,rfl⟩
  | false =>
    obtain ⟨w,s,trace,read,missing,cost,time,space⟩ := absent_cost width Γ a fit h
    have no : extract Γ a = none := by
      cases he : extract Γ a with
      | none => rfl
      | some p =>
        have yes := (TypedSKProofEvidence.extract_iff_search Γ a).mp ⟨p,he⟩
        rw [h] at yes
        cases yes
    have wire : wireOfExtract Γ a = 0 := by rw [wireOfExtract,no]
    refine ⟨w,s.size,⟨w,s,trace,?_,search_meter _ _ _ _ trace,?_⟩,cost.trans_le time,space,?_⟩
    · rw [wire]; exact read
    · rw [no]; exact ⟨missing,cost,rfl,rfl⟩
    · rw [wire]; exact Nat.zero_le _

theorem receipt_exact (Γ : List Ty) (a : Ty) (scans writes peak : Nat)
    (h : receipt Γ a scans writes peak) :
    scans = charge Γ a ∧ scans = writes + (if (extract Γ a).isSome then 2 else 1) := by
  obtain ⟨w,s,trace,_,_,answer⟩ := h
  rw [charge_exact Γ a w s trace]
  cases ex : extract Γ a with
  | none =>
    rw [ex] at answer
    obtain ⟨missing,cost,rfl,_⟩ := answer
    rw [missing,cost]
    exact ⟨rfl,rfl⟩
  | some payload =>
    rw [ex] at answer
    obtain ⟨v,linked,_,_,verifier,cost,counts,_⟩ := answer
    obtain ⟨n,_,_,eq,_⟩ := verifier
    rw [linked,Option.map_some,Option.getD_some,cost,counts]
    refine ⟨rfl,?_⟩
    simp only [Option.isSome_some, ite_true]
    omega

theorem least_scans (width budget : Nat) :
    together width ≤ budget ↔
      ∀ Γ a, encode Γ a < 2^width →
        ∃ scans writes peak, receipt Γ a scans writes peak ∧ scans ≤ budget := by
  rw [together_iff]
  constructor
  · intro bound Γ a fit
    obtain ⟨writes,peak,h,_⟩ := receipt_exists width Γ a fit
    exact ⟨_,writes,peak,h,bound Γ a fit⟩
  · intro bound Γ a fit
    obtain ⟨scans,writes,peak,h,le⟩ := bound Γ a fit
    exact (receipt_exact Γ a scans writes peak h).1 ▸ le


/-- Complete results determine the sequential peak and all read and write
counts. The proof compares entire terminal tapes, not just the verdict. -/
theorem receipt_unique (Γ : List Ty) (a : Ty) {scans writes peak scans' writes' peak' : Nat}
    (first : receipt Γ a scans writes peak) (second : receipt Γ a scans' writes' peak') :
    scans = scans' ∧ writes = writes' ∧ peak = peak' := by
  obtain ⟨w,s,h,_,_,left⟩ := first
  obtain ⟨w',s',h',_,_,right⟩ := second
  obtain ⟨ew,es⟩ := PublicProduction.profile_unique _ _ w w' s s' h h'
  subst w'
  subst s'
  cases hx : extract Γ a with
  | none =>
    rw [hx] at left right
    obtain ⟨_,rfl,rfl,rfl⟩ := left
    obtain ⟨_,rfl,rfl,rfl⟩ := right
    exact ⟨rfl,rfl,rfl⟩
  | some x =>
    rw [hx] at left right
    obtain ⟨v,_,f,_,_,rfl,rfl,rfl⟩ := left
    obtain ⟨v',_,g,_,_,rfl,rfl,rfl⟩ := right
    have ef := (f (firstBudget (request Γ a x))).1
    have eg := (g (firstBudget (request Γ a x))).1
    rw [ite_eq_left (Nat.le_refl _)] at ef eg
    rw [ef] at eg
    cases eg
    exact ⟨rfl,rfl,rfl⟩


open private space from BatchSummary
open private measured_from_run from D5.S3.Quantum.Algebra.AffineWalsh.TypedSKProofWireBounds

private theorem peak_at_width (width : Nat) (Γ : List Ty) (a : Ty) (fit : encode Γ a < 2^width)
    (scans writes peak : Nat) (h : receipt Γ a scans writes peak) :
    space width Γ a = peak := by
  obtain ⟨w,s,trace,_,_,answer⟩ := h
  obtain ⟨k,out,profile,enough,stops⟩ := at_bound width Γ a fit
  obtain ⟨steps,tape⟩ := PublicProduction.profile_unique _ _ w k s out trace profile
  subst out
  change (let m := match run table (searchBudget width) (initialConfig positive (encode Γ a)) with
    | some (.inr (true, t)) =>
      match (originalRead Γ a t).bind unpack with
      | some r => (t.size, measures r)
      | none => (t.size, 0, 0)
    | _ => (0, 0, 0)
    ; max m.1 m.2.2) = peak
  rw [stops]
  dsimp only
  cases he : extract Γ a with
  | none =>
    rw [he] at answer
    obtain ⟨missing,_,_,rfl⟩ := answer
    rw [missing]
    simp
  | some payload =>
    rw [he] at answer
    obtain ⟨v,linked,run,_,_,_,_,rfl⟩ := answer
    rw [linked]
    have first := (run (firstBudget (request Γ a payload))).1
    rw [ite_eq_left (Nat.le_refl _)] at first
    have val := measured_from_run (request Γ a payload) v first
    change max s.size (measures (request Γ a payload)).2 = max s.size v.size
    rw [val]

theorem least_peak (width budget : Nat) :
    cellLimit width ≤ budget ↔
      ∀ Γ a, encode Γ a < 2^width →
        ∃ scans writes peak, receipt Γ a scans writes peak ∧ peak ≤ budget := by
  constructor
  · intro limit Γ a fit
    obtain ⟨writes,peak,proof,_,bound,_⟩ := receipt_exists width Γ a fit
    exact ⟨_,writes,peak,proof,bound.trans limit⟩
  · intro all
    apply (space_iff width budget).mpr
    intro Γ a fit
    obtain ⟨scans,writes,peak,profile,agrees⟩ := all Γ a fit
    exact (peak_at_width width Γ a fit scans writes peak profile).trans_le agrees


#print axioms receipt_exists
#print axioms receipt_exact
#print axioms receipt_unique
#print axioms least_scans
#print axioms least_peak
end Roadmap45.Discovery.Batch
